!! The spin-free one-electron exact two-component (sf-X2C-1e) Hamiltonian
module mqc_czt_x2c
   !! Scalar relativity through the core Hamiltonian, and nowhere else.
   !!
   !! X2C decouples the large and small components of the one-electron Dirac
   !! equation exactly in a finite basis, and keeps the large-component
   !! (electronic) block. The spin-free one-electron variant drops the spin-orbit
   !! part of the Dirac operator and leaves the two-electron interaction
   !! non-relativistic, so the only thing that changes is `h = T + V`: every
   !! method above the core Hamiltonian -- Hartree-Fock, Kohn-Sham, MP2,
   !! coupled cluster, multiconfigurational -- takes the relativistic one
   !! without knowing it.
   !!
   !! The construction follows PySCF's `x2c._x2c1e_get_hcore` step for step,
   !! so that a disagreement is a porting bug rather than a convention:
   !!
   !! 1. Decontract the basis. Per atom and angular momentum, every distinct
   !!    exponent becomes one normalised primitive shell, exponents equal to
   !!    nine decimals counted once, as `Mole.decontract_basis` does. `C`
   !!    expresses each contracted function in those primitives.
   !! 2. In the primitive basis, build S, T, V and W = <p.Vp>, and solve the
   !!    modified Dirac equation
   !!
   !!        [ V   T          ] a = e [ S   0         ] a
   !!        [ T   W/4c^2 - T ]       [ 0   T/(2c^2)  ]
   !!
   !!    keeping the n electronic solutions, e > -c^2.
   !! 3. With `A` their large components and `R = (A^T S A)^(-1/2) A^T S`,
   !!    the decoupled Hamiltonian is `h = R^T diag(e) R`, which never forms
   !!    the X matrix or inverts anything.
   !! 4. Back to the contracted basis: `C^T h C`.
   !!
   !! The speed of light is `1/FINE_STRUCTURE`, CODATA 2018. PySCF's
   !! `lib.param.LIGHT_SPEED` is an older value, 4.4e-9 relatively larger,
   !! which moves HI in STO-3G by 1e-6 hartree; a reference
   !! made with PySCF sets it to this one.
   !!
   !! A point nucleus, as libcint's default nuclear model and PySCF's.
   use pic_types, only: dp
   use pic_blas_interfaces, only: pic_gemm
   use pic_lapack_interfaces, only: pic_syev, pic_getrf, pic_getri
   use pic_logger, only: logger => global_logger
   use pic_io, only: to_char
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_physical_constants, only: FINE_STRUCTURE
   use mqc_czt_integrals, only: czt_molecule_t, shell_dim
   use libcint_fortran, only: libcint_1e_ovlp_sph, libcint_1e_ovlp_cart, &
                              libcint_1e_kin_sph, libcint_1e_kin_cart, &
                              libcint_1e_nuc_sph, libcint_1e_nuc_cart, &
                              libcint_1e_pnucp_sph, libcint_1e_pnucp_cart, &
                              libcint_1e_ipovlp_sph, libcint_1e_ipovlp_cart, &
                              libcint_1e_ipkin_sph, libcint_1e_ipkin_cart, &
                              libcint_1e_iprinv_sph, libcint_1e_iprinv_cart, &
                              libcint_1e_ipprinvp_sph, libcint_1e_ipprinvp_cart, &
                              LIBCINT_PTR_RINV_ORIG, &
                              libcint_gto_norm, LIBCINT_BAS_SLOTS, &
                              LIBCINT_ATOM_OF, LIBCINT_ANG_OF, LIBCINT_NPRIM_OF, &
                              LIBCINT_NCTR_OF, LIBCINT_PTR_EXP, LIBCINT_PTR_COEFF
   implicit none
   private

   public :: apply_sfx2c1e
   public :: sfx2c1e_core_hamiltonian
   public :: sfx2c1e_hcore_gradient

   real(dp), parameter :: EXPONENT_DIGITS = 1.0e9_dp
      !! Exponents equal once multiplied by this and rounded are one primitive,
      !! PySCF's `round(9)`
   real(dp), parameter :: METRIC_THRESHOLD = 1.0e-9_dp
      !! Eigenvalues of the modified metric below this are linear dependencies
      !! in the decontracted basis and are projected out; PySCF's
      !! `LINEAR_DEP_THRESHOLD`
   real(dp), parameter :: RENORM_THRESHOLD = 1.0e-14_dp
      !! Eigenvalues of `A^T S A` below this are dropped from its inverse root,
      !! as PySCF drops them

   real(dp), parameter :: PAIR_EXPONENT_CUTOFF = 60.0_dp
      !! A pair of primitives whose Gaussian product carries `exp(-x)` with x
      !! beyond this is skipped: exp(-60) is 1e-26, which leaves room for the
      !! c^2-sized numbers around it.

   integer, parameter :: OP_OVLP = 1, OP_KIN = 2, OP_NUC = 3, OP_PNUCP = 4
   integer, parameter :: D_IPOVLP = 1, D_IPKIN = 2, D_IPRINV = 3, D_IPPRINVP = 4

contains

   subroutine apply_sfx2c1e(mol, error)
      !! Replace the molecule's core Hamiltonian with the sf-X2C-1e one
      !!
      !! Stored on the molecule, so `core_hamiltonian` returns it to every
      !! caller from here on. Refused on a molecule carrying an effective core
      !! potential: the potential was fitted to replace a relativistic core,
      !! and X2C on top of it would count that core's relativity twice.
      type(czt_molecule_t), intent(inout) :: mol
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: h(:, :), kinetic(:, :)

      if (mol%necpbas > 0) then
         call error%set(ERROR_VALIDATION, "model.relativistic 'sfx2c1e' with an "// &
                        "effective core potential: the potential already stands in "// &
                        "for a relativistic core. Use an all-electron basis, or drop "// &
                        "model.relativistic.")
         return
      end if
      call sfx2c1e_core_hamiltonian(mol, h, error, kinetic)
      if (error%has_error()) return
      call move_alloc(h, mol%relativistic_hcore)
      call move_alloc(kinetic, mol%relativistic_kinetic)
   end subroutine apply_sfx2c1e

   subroutine sfx2c1e_core_hamiltonian(mol, h, error, kinetic)
      !! The sf-X2C-1e core Hamiltonian in the molecule's contracted AO basis
      type(czt_molecule_t), intent(in) :: mol
      real(dp), allocatable, intent(out) :: h(:, :)   !! (nao, nao), hartree
      type(error_t), intent(inout) :: error
      real(dp), allocatable, intent(out), optional :: kinetic(:, :)
         !! (nao, nao), hartree. The kinetic part of `h`; see
         !! `decoupled_hamiltonian`.

      integer, allocatable :: pbas(:, :)
      real(dp), allocatable :: penv(:), contraction(:, :)
      real(dp), allocatable :: s(:, :), t(:, :), v(:, :), w(:, :), hp(:, :), work(:, :)
      real(dp), allocatable :: kp(:, :)
      integer :: pnbas, pnao

      call decontract(mol, pbas, pnbas, penv, pnao, contraction)

      call primitive_matrix(mol, pbas, pnbas, penv, pnao, OP_OVLP, s)
      call primitive_matrix(mol, pbas, pnbas, penv, pnao, OP_KIN, t)
      call primitive_matrix(mol, pbas, pnbas, penv, pnao, OP_NUC, v)
      call primitive_matrix(mol, pbas, pnbas, penv, pnao, OP_PNUCP, w)

      if (present(kinetic)) then
         call decoupled_hamiltonian(s, t, v, w, 1.0_dp/FINE_STRUCTURE, hp, error, kp)
      else
         call decoupled_hamiltonian(s, t, v, w, 1.0_dp/FINE_STRUCTURE, hp, error)
      end if
      if (error%has_error()) return

      ! C^T hp C
      allocate (work(pnao, mol%nao))
      allocate (h(mol%nao, mol%nao))
      call pic_gemm(hp, contraction, work)
      call pic_gemm(contraction, work, h, transa="T")
      ! Symmetric in exact arithmetic; make it so in floating point, since the
      ! SCF diagonalises it as a symmetric matrix.
      h = 0.5_dp*(h + transpose(h))
      if (present(kinetic)) then
         allocate (kinetic(mol%nao, mol%nao))
         call pic_gemm(kp, contraction, work)
         call pic_gemm(contraction, work, kinetic, transa="T")
         kinetic = 0.5_dp*(kinetic + transpose(kinetic))
      end if
   end subroutine sfx2c1e_core_hamiltonian

   subroutine decoupled_hamiltonian(s, t, v, w, c, h, error, kinetic)
      !! The X2C-decoupled electronic Hamiltonian in an uncontracted basis
      !!
      !! The generalised problem is solved through the metric's inverse root,
      !! PySCF's fallback path, which needs only a symmetric eigensolver and
      !! drops linear dependencies the same way. With none, it spans the same
      !! electronic space as PySCF's direct `eigh(h, m)`, and the result does
      !! not depend on how the eigenvectors of a degenerate level are chosen.
      real(dp), intent(in) :: s(:, :), t(:, :), v(:, :), w(:, :)  !! (n, n)
      real(dp), intent(in) :: c   !! The speed of light, atomic units
      real(dp), allocatable, intent(out) :: h(:, :)   !! (n, n)
      type(error_t), intent(inout) :: error
      real(dp), allocatable, intent(out), optional :: kinetic(:, :)
         !! (n, n). The part of `h` that does not come from the nuclear
         !! potential: with `(L, S)` the large and small components of the
         !! electronic solutions, `L^T T S + S^T T L - S^T T S` carried through
         !! the same renormalisation. It is the expectation value of the Dirac
         !! kinetic energy less the rest energy, and `h - kinetic` is that of
         !! the potential, `L^T V L + S^T W S / 4c^2`.

      real(dp), allocatable :: cs(:, :), ts(:, :), tl(:, :), k_modes(:, :), part(:, :)
      real(dp), allocatable :: rt_k(:, :)
      real(dp), allocatable :: big_h(:, :), metric(:, :), d(:), x(:, :), xh(:, :)
      real(dp), allocatable :: tht(:, :), e(:), a(:, :), cl(:, :), e_pos(:)
      real(dp), allocatable :: g(:, :), gval(:), sl(:, :), r(:, :)
      real(dp), allocatable :: u_kept(:, :), u_scaled(:, :), ut_slt(:, :), rt_e(:, :)
      integer :: n, n2, k, m, i, j, info, n_keep

      n = size(s, 1)
      n2 = 2*n

      allocate (big_h(n2, n2), metric(n2, n2))
      big_h = 0.0_dp
      metric = 0.0_dp
      big_h(1:n, 1:n) = v
      big_h(1:n, n + 1:n2) = t
      big_h(n + 1:n2, 1:n) = t
      big_h(n + 1:n2, n + 1:n2) = w*(0.25_dp/c**2) - t
      metric(1:n, 1:n) = s
      metric(n + 1:n2, n + 1:n2) = t*(0.5_dp/c**2)

      ! The metric's inverse root over its non-negligible eigenvalues.
      allocate (d(n2))
      call pic_syev(metric, d, jobz="V", uplo="U", info=info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "sf-X2C-1e: the modified metric could not "// &
                        "be diagonalised")
         return
      end if
      k = count(d > METRIC_THRESHOLD)
      ! A dropped mode is a near linear dependency in the decontracted basis --
      ! a Cartesian d shell's r^2 component repeating an s primitive, say. The
      ! energy is then sensitive at 1e-4 hartree to how it is dropped, and no
      ! two codes agree to better than that, so the run says so.
      if (k < n2) then
         call logger%warning("sf-X2C-1e: "//to_char(n2 - k)//" near linear "// &
                             "dependenc(ies) in the decontracted basis were projected "// &
                             "out; the X2C energy is ill-conditioned to about 1e-4 "// &
                             "hartree. A spherical basis usually avoids it.")
      end if
      allocate (x(n2, k))
      j = 0
      do i = 1, n2
         if (d(i) <= METRIC_THRESHOLD) cycle
         j = j + 1
         x(:, j) = metric(:, i)/sqrt(d(i))
      end do

      ! X^T H X, then its eigenvectors carried back: A = X Y.
      allocate (xh(n2, k), tht(k, k), e(k), a(n2, k))
      call pic_gemm(big_h, x, xh)
      call pic_gemm(x, xh, tht, transa="T")
      tht = 0.5_dp*(tht + transpose(tht))
      call pic_syev(tht, e, jobz="V", uplo="U", info=info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "sf-X2C-1e: the modified Dirac equation "// &
                        "could not be diagonalised")
         return
      end if
      call pic_gemm(x, tht, a)

      ! The electronic solutions, above -c^2; the positronic ones sit near
      ! -2c^2 below them.
      m = count(e > -c**2)
      if (m == 0) then
         call error%set(ERROR_VALIDATION, "sf-X2C-1e: no electronic solutions of the "// &
                        "modified Dirac equation")
         return
      end if
      allocate (cl(n, m), cs(n, m), e_pos(m))
      j = 0
      do i = 1, k
         if (e(i) <= -c**2) cycle
         j = j + 1
         cl(:, j) = a(1:n, i)
         cs(:, j) = a(n + 1:n2, i)
         e_pos(j) = e(i)
      end do

      ! R = (A^T S A)^(-1/2) A^T S, over the non-negligible eigenvalues:
      ! with A^T S A = U g U^T, R = (U g^(-1/2)) (U^T (S A)^T).
      allocate (sl(n, m), g(m, m), gval(m))
      call pic_gemm(s, cl, sl)
      call pic_gemm(cl, sl, g, transa="T")
      g = 0.5_dp*(g + transpose(g))
      call pic_syev(g, gval, jobz="V", uplo="U", info=info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "sf-X2C-1e: the large-component metric "// &
                        "could not be diagonalised")
         return
      end if
      n_keep = count(gval > RENORM_THRESHOLD)
      allocate (u_kept(m, n_keep), u_scaled(m, n_keep), ut_slt(n_keep, n), r(m, n))
      j = 0
      do i = 1, m
         if (gval(i) <= RENORM_THRESHOLD) cycle
         j = j + 1
         u_kept(:, j) = g(:, i)
         u_scaled(:, j) = g(:, i)/sqrt(gval(i))
      end do
      call pic_gemm(u_kept, sl, ut_slt, transa="T", transb="T")
      call pic_gemm(u_scaled, ut_slt, r)

      ! h = R^T diag(e) R
      allocate (rt_e(m, n), h(n, n))
      do j = 1, n
         rt_e(:, j) = e_pos*r(:, j)
      end do
      call pic_gemm(r, rt_e, h, transa="T")
      h = 0.5_dp*(h + transpose(h))

      if (present(kinetic)) then
         ! In the basis of the electronic solutions the Hamiltonian is
         ! diag(e) = L^T V L + S^T W S / 4c^2 + (L^T T S + S^T T L - S^T T S);
         ! the bracket is the kinetic part, and goes through the same R.
         allocate (ts(n, m), tl(n, m), k_modes(m, m), part(m, m))
         call pic_gemm(t, cs, ts)
         call pic_gemm(t, cl, tl)
         call pic_gemm(cl, ts, k_modes, transa="T")
         call pic_gemm(cs, tl, part, transa="T")
         k_modes = k_modes + part
         call pic_gemm(cs, ts, part, transa="T")
         k_modes = k_modes - part
         allocate (rt_k(m, n), kinetic(n, n))
         call pic_gemm(k_modes, r, rt_k)
         call pic_gemm(r, rt_k, kinetic, transa="T")
         kinetic = 0.5_dp*(kinetic + transpose(kinetic))
      end if
   end subroutine decoupled_hamiltonian

   subroutine decontract(mol, pbas, pnbas, penv, pnao, contraction)
      !! One primitive shell per distinct (atom, l, exponent), and the map back
      !!
      !! `pbas` points into `penv`, which is the molecule's `env` with the
      !! primitives' exponents and coefficients appended, so the atom
      !! coordinates and charges are where the molecule put them.
      !! `contraction(p, mu)` is the coefficient of primitive AO p in contracted
      !! AO mu: libcint's coefficient, which already carries the primitive and
      !! the contraction normalisation, divided by the normalisation the
      !! primitive shell carries itself.
      type(czt_molecule_t), intent(in) :: mol
      integer, allocatable, intent(out) :: pbas(:, :)
      integer, intent(out) :: pnbas
      real(dp), allocatable, intent(out) :: penv(:)
      integer, intent(out) :: pnao
      real(dp), allocatable, intent(out) :: contraction(:, :)   !! (pnao, nao)

      integer, allocatable :: p_atom(:), p_ang(:), p_offset(:)
      real(dp), allocatable :: p_exp(:)
      integer :: ish, ip, iprim, ictr, nprim, nctr, ang, atom, q, ncomp, mu0, m, off
      integer :: max_prim
      real(dp) :: alpha, coeff

      ! At most one primitive shell per primitive the molecule has.
      max_prim = 0
      do ish = 1, mol%nbas
         max_prim = max_prim + mol%bas(LIBCINT_NPRIM_OF, ish)
      end do
      allocate (p_atom(max_prim), p_ang(max_prim), p_exp(max_prim))

      pnbas = 0
      do ish = 1, mol%nbas
         atom = mol%bas(LIBCINT_ATOM_OF, ish)
         ang = mol%bas(LIBCINT_ANG_OF, ish)
         nprim = mol%bas(LIBCINT_NPRIM_OF, ish)
         do iprim = 1, nprim
            alpha = mol%env(mol%bas(LIBCINT_PTR_EXP, ish) + iprim)
            if (find_primitive(p_atom, p_ang, p_exp, pnbas, atom, ang, alpha) > 0) cycle
            pnbas = pnbas + 1
            p_atom(pnbas) = atom
            p_ang(pnbas) = ang
            p_exp(pnbas) = alpha
         end do
      end do

      allocate (pbas(LIBCINT_BAS_SLOTS, pnbas))
      allocate (penv(size(mol%env) + 2*pnbas))
      pbas = 0
      penv(1:size(mol%env)) = mol%env
      off = size(mol%env)
      do ip = 1, pnbas
         pbas(LIBCINT_ATOM_OF, ip) = p_atom(ip)
         pbas(LIBCINT_ANG_OF, ip) = p_ang(ip)
         pbas(LIBCINT_NPRIM_OF, ip) = 1
         pbas(LIBCINT_NCTR_OF, ip) = 1
         pbas(LIBCINT_PTR_EXP, ip) = off
         penv(off + 1) = p_exp(ip)
         pbas(LIBCINT_PTR_COEFF, ip) = off + 1
         penv(off + 2) = libcint_gto_norm(p_ang(ip), p_exp(ip))
         off = off + 2
      end do

      allocate (p_offset(pnbas + 1))
      p_offset(1) = 0
      do ip = 1, pnbas
         p_offset(ip + 1) = p_offset(ip) + shell_dim(mol%cartesian, ip - 1, pbas)
      end do
      pnao = p_offset(pnbas + 1)

      allocate (contraction(pnao, mol%nao))
      contraction = 0.0_dp
      do ish = 1, mol%nbas
         atom = mol%bas(LIBCINT_ATOM_OF, ish)
         ang = mol%bas(LIBCINT_ANG_OF, ish)
         nprim = mol%bas(LIBCINT_NPRIM_OF, ish)
         nctr = mol%bas(LIBCINT_NCTR_OF, ish)
         ncomp = shell_dim(mol%cartesian, ish - 1, mol%bas)/nctr
         do iprim = 1, nprim
            alpha = mol%env(mol%bas(LIBCINT_PTR_EXP, ish) + iprim)
            q = find_primitive(p_atom, p_ang, p_exp, pnbas, atom, ang, alpha)
            do ictr = 1, nctr
               coeff = mol%env(mol%bas(LIBCINT_PTR_COEFF, ish) + (ictr - 1)*nprim + iprim) &
                       /libcint_gto_norm(ang, p_exp(q))
               ! libcint lays a general contraction out with the contraction
               ! index outermost.
               mu0 = mol%shell_offset(ish) + (ictr - 1)*ncomp
               do m = 1, ncomp
                  contraction(p_offset(q) + m, mu0 + m) = &
                     contraction(p_offset(q) + m, mu0 + m) + coeff
               end do
            end do
         end do
      end do
   end subroutine decontract

   pure function find_primitive(p_atom, p_ang, p_exp, n, atom, ang, alpha) result(found)
      !! The primitive shell with this atom, l and exponent, or 0 for none yet
      integer, intent(in) :: p_atom(:), p_ang(:)
      real(dp), intent(in) :: p_exp(:)
      integer, intent(in) :: n, atom, ang
      real(dp), intent(in) :: alpha
      integer :: found

      integer :: i

      found = 0
      do i = 1, n
         if (p_atom(i) /= atom .or. p_ang(i) /= ang) cycle
         if (anint(p_exp(i)*EXPONENT_DIGITS) /= anint(alpha*EXPONENT_DIGITS)) cycle
         found = i
         return
      end do
   end function find_primitive

   subroutine primitive_matrix(mol, pbas, pnbas, penv, pnao, which, matrix)
      !! One of S, T, V or W = <p.Vp> over the primitive shells
      !!
      !! All four are symmetric, so the lower triangle of shell pairs runs and
      !! each block lands in both halves, as the molecule's own loop does.
      type(czt_molecule_t), intent(in) :: mol
      integer, intent(in) :: pbas(:, :)
      integer, intent(in) :: pnbas, pnao, which
      real(dp), intent(in) :: penv(:)
      real(dp), allocatable, intent(out) :: matrix(:, :)

      real(dp), allocatable :: buf(:)
      integer, allocatable :: offset(:)
      integer :: ish, jsh, di, dj, i, j, ret, io, jo, max_dim
      integer :: shls(2)

      allocate (offset(pnbas + 1))
      offset(1) = 0
      max_dim = 1
      do ish = 1, pnbas
         di = shell_dim(mol%cartesian, ish - 1, pbas)
         offset(ish + 1) = offset(ish) + di
         max_dim = max(max_dim, di)
      end do

      allocate (matrix(pnao, pnao))
      matrix = 0.0_dp
      !$omp parallel default(none) &
      !$omp    shared(mol, pbas, pnbas, penv, which, matrix, offset, max_dim) &
      !$omp    private(ish, jsh, di, dj, io, jo, i, j, ret, shls, buf)
      allocate (buf(max_dim**2))
      !$omp do schedule(dynamic)
      do ish = 1, pnbas
         di = shell_dim(mol%cartesian, ish - 1, pbas)
         io = offset(ish)
         do jsh = 1, ish
            dj = shell_dim(mol%cartesian, jsh - 1, pbas)
            jo = offset(jsh)
            shls = [ish - 1, jsh - 1]
            ret = primitive_block(mol%cartesian, which, buf, shls, mol%atm, mol%natm, &
                                  pbas, pnbas, penv)
            if (ret == 0) cycle
            do j = 1, dj
               do i = 1, di
                  matrix(io + i, jo + j) = buf(i + (j - 1)*di)
                  matrix(jo + j, io + i) = buf(i + (j - 1)*di)
               end do
            end do
         end do
      end do
      !$omp end do
      deallocate (buf)
      !$omp end parallel
   end subroutine primitive_matrix

   function primitive_block(cartesian, which, buf, shls, atm, natm, bas, nbas, env) result(ret)
      !! One shell-pair block of the requested one-electron operator
      logical, intent(in) :: cartesian
      integer, intent(in) :: which
      real(dp), intent(out) :: buf(:)
      integer, intent(in) :: shls(2)
      integer, intent(in) :: atm(:, :), bas(:, :)
      integer, intent(in) :: natm, nbas
      real(dp), intent(in) :: env(:)
      integer :: ret

      if (cartesian) then
         select case (which)
         case (OP_OVLP)
            ret = libcint_1e_ovlp_cart(buf, shls, atm, natm, bas, nbas, env)
         case (OP_KIN)
            ret = libcint_1e_kin_cart(buf, shls, atm, natm, bas, nbas, env)
         case (OP_NUC)
            ret = libcint_1e_nuc_cart(buf, shls, atm, natm, bas, nbas, env)
         case default
            ret = libcint_1e_pnucp_cart(buf, shls, atm, natm, bas, nbas, env)
         end select
      else
         select case (which)
         case (OP_OVLP)
            ret = libcint_1e_ovlp_sph(buf, shls, atm, natm, bas, nbas, env)
         case (OP_KIN)
            ret = libcint_1e_kin_sph(buf, shls, atm, natm, bas, nbas, env)
         case (OP_NUC)
            ret = libcint_1e_nuc_sph(buf, shls, atm, natm, bas, nbas, env)
         case default
            ret = libcint_1e_pnucp_sph(buf, shls, atm, natm, bas, nbas, env)
         end select
      end if
   end function primitive_block

   subroutine sfx2c1e_hcore_gradient(mol, density, gradient, error)
      !! Add `sum_ij D_ij dh_ij/dR` for the sf-X2C-1e core Hamiltonian
      !!
      !! The whole derivative of the core Hamiltonian, Hellmann-Feynman and
      !! basis-function terms together: a gradient that calls this adds no
      !! `dT` or `dV` of its own. `density` is whichever density the core
      !! Hamiltonian is traced with -- the SCF's total density, or a relaxed
      !! one.
      !!
      !! The derivative of the decoupling is that of PySCF's
      !! `x2c.sfx2c1e_grad.gen_sf_hfw` (Cheng and Gauss, JCP 135, 084114
      !! (2011)), taken in reverse: the density is carried back through the
      !! decoupling once, to the matrices dS, dT, dV and dW are each traced
      !! with, so the cost in matrix products does not depend on the number of
      !! atoms. Refused when the decontracted basis has a linear dependency,
      !! which the energy projects out and whose derivative this does not
      !! carry.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: density(:, :)       !! (nao, nao), symmetric
      real(dp), intent(inout) :: gradient(:, :)   !! (3, natm), hartree/bohr, added to
      type(error_t), intent(inout) :: error

      integer, allocatable :: pbas(:, :), ipiv(:)
      real(dp), allocatable :: penv(:), contraction(:, :)
      real(dp), allocatable :: s(:, :), t(:, :), v(:, :), w(:, :)
      real(dp), allocatable :: h0(:, :), m0(:, :), c0(:, :), e0(:), metric(:, :), d(:)
      real(dp), allocatable :: x(:, :), work(:, :), cl0_inv(:, :), x0(:, :)
      real(dp), allocatable :: t0x0(:, :), s_nesc0(:, :), w_sqrt(:), w_inv(:), v_s(:, :)
      real(dp), allocatable :: s_nesc0_vbas(:, :), wr0_sqrt(:), wr0_inv(:), vr0(:, :)
      real(dp), allocatable :: r0(:, :), c_fw0(:, :), h0_fw_half(:, :), dp_mat(:, :)
      real(dp), allocatable :: c_fw_bar(:, :), r_bar(:, :), x_bar(:, :), tmp(:, :)
      real(dp), allocatable :: s_bar(:, :), s_nesc_bar(:, :), c1_bar(:, :), half(:, :)
      real(dp), allocatable :: h_bar(:, :), m_bar(:, :), scaled(:, :)
      real(dp) :: c
      integer :: pnbas, pnao, n, n2, i, j, info

      c = 1.0_dp/FINE_STRUCTURE
      call decontract(mol, pbas, pnbas, penv, pnao, contraction)
      n = pnao
      n2 = 2*n

      call primitive_matrix(mol, pbas, pnbas, penv, pnao, OP_OVLP, s)
      call primitive_matrix(mol, pbas, pnbas, penv, pnao, OP_KIN, t)
      call primitive_matrix(mol, pbas, pnbas, penv, pnao, OP_NUC, v)
      call primitive_matrix(mol, pbas, pnbas, penv, pnao, OP_PNUCP, w)

      ! ---- every solution of the modified Dirac equation ------------------
      allocate (h0(n2, n2), m0(n2, n2))
      h0 = 0.0_dp
      m0 = 0.0_dp
      h0(1:n, 1:n) = v
      h0(1:n, n + 1:n2) = t
      h0(n + 1:n2, 1:n) = t
      h0(n + 1:n2, n + 1:n2) = w*(0.25_dp/c**2) - t
      m0(1:n, 1:n) = s
      m0(n + 1:n2, n + 1:n2) = t*(0.5_dp/c**2)

      allocate (metric(n2, n2), source=m0)
      allocate (d(n2))
      call pic_syev(metric, d, jobz="V", uplo="U", info=info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "sf-X2C-1e gradient: the modified metric "// &
                        "could not be diagonalised")
         return
      end if
      if (minval(d) <= METRIC_THRESHOLD) then
         call error%set(ERROR_VALIDATION, "sf-X2C-1e gradient: the decontracted basis "// &
                        "is linearly dependent, and the derivative of the projection "// &
                        "the energy makes for it is not built. Use a basis whose "// &
                        "primitives are further apart.")
         return
      end if
      allocate (x(n2, n2), work(n2, n2), c0(n2, n2), e0(n2))
      do i = 1, n2
         x(:, i) = metric(:, i)/sqrt(d(i))
      end do
      call pic_gemm(h0, x, work)
      call pic_gemm(x, work, c0, transa="T")
      c0 = 0.5_dp*(c0 + transpose(c0))
      call pic_syev(c0, e0, jobz="V", uplo="U", info=info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "sf-X2C-1e gradient: the modified Dirac "// &
                        "equation could not be diagonalised")
         return
      end if
      work = c0
      call pic_gemm(x, work, c0)
      if (count(e0 > -c**2) /= n) then
         call error%set(ERROR_VALIDATION, "sf-X2C-1e gradient: the modified Dirac "// &
                        "equation does not split into as many electronic as "// &
                        "positronic solutions")
         return
      end if
      deallocate (x, metric, d)

      ! ---- X = C_S C_L^-1 over the electronic solutions --------------------
      allocate (cl0_inv(n, n), ipiv(n), x0(n, n))
      cl0_inv = c0(1:n, n + 1:n2)
      call pic_getrf(cl0_inv, ipiv, info)
      if (info == 0) call pic_getri(cl0_inv, ipiv, info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "sf-X2C-1e gradient: the large component "// &
                        "of the electronic solutions is singular")
         return
      end if
      call pic_gemm(c0(n + 1:n2, n + 1:n2), cl0_inv, x0)

      ! ---- R and its pieces, as PySCF's `_gen_first_order_quantities` -----
      allocate (t0x0(n, n), s_nesc0(n, n))
      call pic_gemm(t, x0, t0x0)
      t0x0 = t0x0*(0.5_dp/c**2)
      call pic_gemm(x0, t0x0, s_nesc0, transa="T")
      s_nesc0 = s + s_nesc0

      allocate (v_s(n, n), source=s)
      allocate (w_sqrt(n), w_inv(n))
      call pic_syev(v_s, w_sqrt, jobz="V", uplo="U", info=info)
      if (info /= 0 .or. minval(w_sqrt) <= 0.0_dp) then
         call error%set(ERROR_VALIDATION, "sf-X2C-1e gradient: the decontracted "// &
                        "overlap is not positive definite")
         return
      end if
      w_sqrt = sqrt(w_sqrt)
      w_inv = 1.0_dp/w_sqrt
      allocate (s_nesc0_vbas(n, n), vr0(n, n), wr0_sqrt(n), wr0_inv(n))
      call sandwich(v_s, s_nesc0, s_nesc0_vbas)
      do j = 1, n
         vr0(:, j) = w_inv*s_nesc0_vbas(:, j)*w_inv(j)
      end do
      call pic_syev(vr0, wr0_sqrt, jobz="V", uplo="U", info=info)
      if (info /= 0 .or. minval(wr0_sqrt) <= 0.0_dp) then
         call error%set(ERROR_VALIDATION, "sf-X2C-1e gradient: the renormalisation "// &
                        "metric is not positive definite")
         return
      end if
      wr0_sqrt = sqrt(wr0_sqrt)
      wr0_inv = 1.0_dp/wr0_sqrt

      ! R0 = v_s diag(1/w_sqrt) [vr0 diag(1/wr0_sqrt) vr0^T] diag(w_sqrt) v_s^T
      allocate (r0(n, n))
      do j = 1, n
         work(1:n, j) = vr0(:, j)*wr0_inv(j)
      end do
      call pic_gemm(work(1:n, 1:n), vr0, r0, transb="T")
      do j = 1, n
         r0(:, j) = r0(:, j)*w_inv*w_sqrt(j)
      end do
      call back_sandwich(v_s, r0)

      ! c_fw0 = [R0; X0 R0], and H0 c_fw0, which every perturbation reuses.
      allocate (c_fw0(n2, n), h0_fw_half(n2, n))
      c_fw0(1:n, :) = r0
      call pic_gemm(x0, r0, c_fw0(n + 1:n2, :))
      call pic_gemm(h0, c_fw0, h0_fw_half)

      ! The density in the primitive basis: C D C^T.
      allocate (dp_mat(n, n))
      deallocate (work)
      allocate (work(n, mol%nao))
      call pic_gemm(contraction, density, work)
      call pic_gemm(work, contraction, dp_mat, transb="T")

      ! ---- the density carried back through the decoupling ----------------
      !
      ! `y_bar` is the matrix whose trace with the first-order change of `y`
      ! is that change's contribution to the gradient. Each step below is the
      ! transpose of one step of the forward derivative, last one first.
      !
      ! dh = c_fw1^T H0 c_fw0 + transpose + c_fw0^T H1 c_fw0
      allocate (c_fw_bar(n2, n), scaled(n2, n), h_bar(n2, n2), m_bar(n2, n2))
      call pic_gemm(h0_fw_half, dp_mat, c_fw_bar, alpha=2.0_dp)
      call pic_gemm(c_fw0, dp_mat, scaled)
      call pic_gemm(scaled, c_fw0, h_bar, transb="T")

      ! c_fw1 = [R1; X0 R1 + X1 R0]
      allocate (r_bar(n, n), x_bar(n, n), tmp(n, n))
      r_bar = c_fw_bar(1:n, :)
      tmp = c_fw_bar(n + 1:n2, :)
      call pic_gemm(x0, tmp, r_bar, transa="T", beta=1.0_dp)
      call pic_gemm(tmp, r0, x_bar, transb="T")

      allocate (s_bar(n, n), s_nesc_bar(n, n))
      call renormalisation_adjoint(w_sqrt, w_inv, v_s, s_nesc0_vbas, wr0_inv, vr0, r_bar, &
                                   s_bar, s_nesc_bar)

      ! S~1 = S1 + X0^T M1_SS X0 + X1^T (T X0/2c^2) + transpose
      call pic_gemm(t0x0, s_nesc_bar, x_bar, alpha=2.0_dp, beta=1.0_dp)
      m_bar = 0.0_dp
      m_bar(1:n, 1:n) = s_bar + s_nesc_bar
      call pic_gemm(x0, s_nesc_bar, tmp)
      call pic_gemm(tmp, x0, r_bar, transb="T")
      m_bar(n + 1:n2, n + 1:n2) = r_bar

      ! X1 = (C1_S - X0 C1_L) C_L^-1, with C1 = C0 c1. An electronic solution
      ! mixed into another leaves X alone, since C_S = X0 C_L for each of them,
      ! so only the positronic rows of c1 are formed; their gaps to the
      ! electronic solutions are of order 2 c^2 and never close.
      call pic_gemm(x_bar, cl0_inv, tmp, transb="T")
      call pic_gemm(x0, tmp, r_bar, transa="T", alpha=-1.0_dp)
      scaled(1:n, :) = r_bar
      scaled(n + 1:n2, :) = tmp
      allocate (c1_bar(n, n), half(n2, n))
      call pic_gemm(c0(:, 1:n), scaled, c1_bar, transa="T")
      ! c1(i, j) = -(h1mo - s1mo e_j)/(e_i - e_j)
      do j = 1, n
         do i = 1, n
            c1_bar(i, j) = c1_bar(i, j)/(e0(n + j) - e0(i))
         end do
      end do
      call pic_gemm(c0(:, 1:n), c1_bar, half)
      call pic_gemm(half, c0(:, n + 1:n2), h_bar, transb="T", beta=1.0_dp)
      do j = 1, n
         half(:, j) = -half(:, j)*e0(n + j)
      end do
      call pic_gemm(half, c0(:, n + 1:n2), m_bar, transb="T", beta=1.0_dp)

      ! ---- the four integrals' own weights --------------------------------
      ! From H = [V T; T W/4c^2 - T] and M = [S 0; 0 T/2c^2].
      s_bar = symmetrised(m_bar(1:n, 1:n))
      tmp = symmetrised(h_bar(1:n, n + 1:n2) + h_bar(n + 1:n2, 1:n) &
                        - h_bar(n + 1:n2, n + 1:n2) &
                        + m_bar(n + 1:n2, n + 1:n2)*(0.5_dp/c**2))
      x_bar = symmetrised(h_bar(1:n, 1:n))
      r_bar = symmetrised(h_bar(n + 1:n2, n + 1:n2))*(0.25_dp/c**2)
      call contract_derivatives(mol, pbas, pnbas, penv, s_bar, tmp, x_bar, r_bar, gradient)
   end subroutine sfx2c1e_hcore_gradient

   pure function symmetrised(a) result(b)
      !! (a + a^T)/2
      real(dp), intent(in) :: a(:, :)
      real(dp), allocatable :: b(:, :)

      b = 0.5_dp*(a + transpose(a))
   end function symmetrised

   subroutine renormalisation_adjoint(w_sqrt, w_inv, v_s, s_nesc0_vbas, wr0_inv, vr0, &
                                      r_bar, s_bar, s_nesc_bar)
      !! `tr(r_bar^T dR)` as `tr(s_bar^T dS) + tr(s_nesc_bar^T dS~)`
      !!
      !! For R = S^-1/2 (S^-1/2 S~ S^-1/2)^-1/2 S^1/2. The derivative is Cheng
      !! and Gauss, JCP 135, 084114 (2011), Eq. (34), PySCF's `_get_r1`: each
      !! matrix square root through the Sylvester equation it satisfies, solved
      !! in the eigenbasis of the matrix being rooted. This is its transpose.
      !! `s_nesc_bar` comes back symmetric.
      real(dp), intent(in) :: w_sqrt(:), w_inv(:)   !! S's eigenvalues, rooted and inverse-rooted
      real(dp), intent(in) :: v_s(:, :)             !! S's eigenvectors
      real(dp), intent(in) :: s_nesc0_vbas(:, :)    !! S~ in S's eigenbasis
      real(dp), intent(in) :: wr0_inv(:)            !! Inverse roots of the middle matrix
      real(dp), intent(in) :: vr0(:, :)             !! Its eigenvectors
      real(dp), intent(in) :: r_bar(:, :)
      real(dp), intent(out) :: s_bar(:, :), s_nesc_bar(:, :)

      real(dp), allocatable :: rv(:, :), root(:, :), a(:, :), b(:, :)
      real(dp), allocatable :: sqrt_bar(:, :), invsqrt_bar(:, :), mid_bar(:, :)
      integer :: n, i, j

      n = size(r_bar, 1)
      allocate (rv(n, n), root(n, n), a(n, n), b(n, n))
      allocate (sqrt_bar(n, n), invsqrt_bar(n, n), mid_bar(n, n))
      call sandwich(v_s, r_bar, rv)

      ! The middle matrix's inverse root, which both outer factors meet.
      do j = 1, n
         a(:, j) = vr0(:, j)*wr0_inv(j)
      end do
      call pic_gemm(a, vr0, root, transb="T")

      ! R = S^-1/2 root S^1/2: the two outer factors...
      do j = 1, n
         a(:, j) = rv(:, j)*w_sqrt(j)
         b(:, j) = w_inv*rv(:, j)
      end do
      call pic_gemm(a, root, invsqrt_bar)
      call pic_gemm(root, b, sqrt_bar)

      ! ... and the middle one, through its own eigenbasis.
      do j = 1, n
         a(:, j) = w_inv*rv(:, j)*w_sqrt(j)
      end do
      call sandwich(vr0, a, mid_bar)
      do j = 1, n
         do i = 1, n
            mid_bar(i, j) = -mid_bar(i, j)*wr0_inv(i)**2*wr0_inv(j)**2 &
                            /(wr0_inv(i) + wr0_inv(j))
         end do
      end do
      call back_sandwich(vr0, mid_bar)
      mid_bar = symmetrised(mid_bar)

      ! middle = S^-1/2 S~ S^-1/2
      do j = 1, n
         s_nesc_bar(:, j) = w_inv*mid_bar(:, j)*w_inv(j)
         a(:, j) = 2.0_dp*mid_bar(:, j)*w_inv(j)
      end do
      call pic_gemm(a, s_nesc0_vbas, invsqrt_bar, beta=1.0_dp)

      do j = 1, n
         do i = 1, n
            s_bar(i, j) = sqrt_bar(i, j)/(w_sqrt(i) + w_sqrt(j)) &
                          - invsqrt_bar(i, j)*w_inv(i)**2*w_inv(j)**2/(w_inv(i) + w_inv(j))
         end do
      end do
      call back_sandwich(v_s, s_bar)
      call back_sandwich(v_s, s_nesc_bar)
   end subroutine renormalisation_adjoint

   subroutine sandwich(u, a, out)
      !! out = u^T a u
      real(dp), intent(in) :: u(:, :), a(:, :)
      real(dp), intent(out) :: out(:, :)

      real(dp), allocatable :: au(:, :)

      allocate (au(size(a, 1), size(u, 2)))
      call pic_gemm(a, u, au)
      call pic_gemm(u, au, out, transa="T")
   end subroutine sandwich

   subroutine back_sandwich(u, a)
      !! a = u a u^T, in place
      real(dp), intent(in) :: u(:, :)
      real(dp), intent(inout) :: a(:, :)

      real(dp), allocatable :: au(:, :)

      allocate (au(size(a, 1), size(u, 1)))
      call pic_gemm(a, u, au, transb="T")
      call pic_gemm(u, au, a)
   end subroutine back_sandwich

   subroutine contract_derivatives(mol, pbas, pnbas, penv, s_bar, t_bar, v_bar, w_bar, &
                                   gradient)
      !! Add `tr(s_bar dS) + tr(t_bar dT) + tr(v_bar dV) + tr(w_bar dW)`
      !!
      !! One pass over the ordered pairs of primitive shells, nothing stored.
      !! V and W are sums over nuclei, so moving the bra's atom is taken as the
      !! sum of what moving each nucleus does, with the opposite sign: the
      !! per-nucleus integrals give both and the summed ones are never built.
      type(czt_molecule_t), intent(in) :: mol
      integer, intent(in) :: pbas(:, :)
      integer, intent(in) :: pnbas
      real(dp), intent(in) :: penv(:)
      real(dp), intent(in) :: s_bar(:, :), t_bar(:, :), v_bar(:, :), w_bar(:, :)
         !! Symmetric, over the primitive functions
      real(dp), intent(inout) :: gradient(:, :)   !! (3, natm), added to

      real(dp), allocatable :: buf(:), env(:), g_local(:, :)
      integer, allocatable :: offset(:)
      real(dp) :: alpha, beta
      real(dp) :: force(3)
      integer :: ish, jsh, di, dj, io, jo, ia, ja, nucleus, ret, max_dim
      integer :: shls(2)

      allocate (offset(pnbas + 1))
      offset(1) = 0
      max_dim = 1
      do ish = 1, pnbas
         di = shell_dim(mol%cartesian, ish - 1, pbas)
         offset(ish + 1) = offset(ish) + di
         max_dim = max(max_dim, di)
      end do

      ! `env` is private: the operator's origin lives in it.
      !$omp parallel default(none) &
      !$omp    shared(mol, pbas, pnbas, penv, s_bar, t_bar, v_bar, w_bar, gradient, &
      !$omp           offset, max_dim) &
      !$omp    private(ish, jsh, di, dj, io, jo, ia, ja, nucleus, ret, shls, buf, env, &
      !$omp            g_local, alpha, beta, force)
      allocate (buf(3*max_dim**2), env(size(penv)), g_local(3, mol%natm))
      env = penv
      g_local = 0.0_dp
      !$omp do schedule(dynamic)
      do ish = 1, pnbas
         io = offset(ish)
         di = offset(ish + 1) - io
         ia = pbas(LIBCINT_ATOM_OF, ish) + 1
         alpha = penv(pbas(LIBCINT_PTR_EXP, ish) + 1)
         do jsh = 1, pnbas
            jo = offset(jsh)
            dj = offset(jsh + 1) - jo
            ja = pbas(LIBCINT_ATOM_OF, jsh) + 1
            beta = penv(pbas(LIBCINT_PTR_EXP, jsh) + 1)
            if (alpha*beta/(alpha + beta)*sum((mol%coords(:, ia) - mol%coords(:, ja))**2) &
                > PAIR_EXPONENT_CUTOFF) cycle
            shls = [ish - 1, jsh - 1]

            ! Twice throughout, for the ket. Libcint's nabla is on the bra, so
            ! moving the bra's atom is minus it. A pair on one atom moves
            ! rigidly, and its overlap and kinetic integrals do not change.
            if (ia /= ja) then
               ret = deriv_block(mol%cartesian, D_IPOVLP, buf, shls, mol%atm, mol%natm, &
                                 pbas, pnbas, penv)
               if (ret /= 0) g_local(:, ia) = g_local(:, ia) &
                                              - 2.0_dp*traced(buf, s_bar, io, jo, di, dj)
               ret = deriv_block(mol%cartesian, D_IPKIN, buf, shls, mol%atm, mol%natm, &
                                 pbas, pnbas, penv)
               if (ret /= 0) g_local(:, ia) = g_local(:, ia) &
                                              - 2.0_dp*traced(buf, t_bar, io, jo, di, dj)
            end if

            do nucleus = 1, mol%natm
               ! The bra's own nucleus moves with it: the two terms cancel.
               if (nucleus == ia) cycle
               env(LIBCINT_PTR_RINV_ORIG + 1:LIBCINT_PTR_RINV_ORIG + 3) = mol%coords(:, nucleus)
               force = 0.0_dp
               ret = deriv_block(mol%cartesian, D_IPRINV, buf, shls, mol%atm, mol%natm, &
                                 pbas, pnbas, env)
               if (ret /= 0) force = traced(buf, v_bar, io, jo, di, dj)
               ret = deriv_block(mol%cartesian, D_IPPRINVP, buf, shls, mol%atm, mol%natm, &
                                 pbas, pnbas, env)
               if (ret /= 0) force = force + traced(buf, w_bar, io, jo, di, dj)
               force = -2.0_dp*mol%charges(nucleus)*force
               g_local(:, nucleus) = g_local(:, nucleus) + force
               g_local(:, ia) = g_local(:, ia) - force
            end do
         end do
      end do
      !$omp end do
      !$omp critical (x2c_gradient_sum)
      gradient = gradient + g_local
      !$omp end critical (x2c_gradient_sum)
      deallocate (buf, env, g_local)
      !$omp end parallel
   end subroutine contract_derivatives

   pure function traced(buf, weight, io, jo, di, dj) result(value)
      !! A derivative block's three components against its block of `weight`
      real(dp), intent(in) :: buf(:)
      real(dp), intent(in) :: weight(:, :)
      integer, intent(in) :: io, jo, di, dj
      real(dp) :: value(3)

      integer :: comp, i, j

      value = 0.0_dp
      do comp = 1, 3
         do j = 1, dj
            do i = 1, di
               value(comp) = value(comp) &
                             + buf(i + (j - 1)*di + (comp - 1)*di*dj)*weight(io + i, jo + j)
            end do
         end do
      end do
   end function traced

   function deriv_block(cartesian, which, buf, shls, atm, natm, bas, nbas, env) result(ret)
      !! One shell-pair block of the requested derivative integral, 3 components
      logical, intent(in) :: cartesian
      integer, intent(in) :: which
      real(dp), intent(out) :: buf(:)
      integer, intent(in) :: shls(2)
      integer, intent(in) :: atm(:, :), bas(:, :)
      integer, intent(in) :: natm, nbas
      real(dp), intent(in) :: env(:)
      integer :: ret

      if (cartesian) then
         select case (which)
         case (D_IPOVLP)
            ret = libcint_1e_ipovlp_cart(buf, shls, atm, natm, bas, nbas, env)
         case (D_IPKIN)
            ret = libcint_1e_ipkin_cart(buf, shls, atm, natm, bas, nbas, env)
         case (D_IPRINV)
            ret = libcint_1e_iprinv_cart(buf, shls, atm, natm, bas, nbas, env)
         case default
            ret = libcint_1e_ipprinvp_cart(buf, shls, atm, natm, bas, nbas, env)
         end select
      else
         select case (which)
         case (D_IPOVLP)
            ret = libcint_1e_ipovlp_sph(buf, shls, atm, natm, bas, nbas, env)
         case (D_IPKIN)
            ret = libcint_1e_ipkin_sph(buf, shls, atm, natm, bas, nbas, env)
         case (D_IPRINV)
            ret = libcint_1e_iprinv_sph(buf, shls, atm, natm, bas, nbas, env)
         case default
            ret = libcint_1e_ipprinvp_sph(buf, shls, atm, natm, bas, nbas, env)
         end select
      end if
   end function deriv_block

end module mqc_czt_x2c
