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
   use pic_lapack_interfaces, only: pic_syev
   use pic_logger, only: logger => global_logger
   use pic_io, only: to_char
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_physical_constants, only: FINE_STRUCTURE
   use mqc_czt_integrals, only: czt_molecule_t, shell_dim
   use libcint_fortran, only: libcint_1e_ovlp_sph, libcint_1e_ovlp_cart, &
                              libcint_1e_kin_sph, libcint_1e_kin_cart, &
                              libcint_1e_nuc_sph, libcint_1e_nuc_cart, &
                              libcint_1e_pnucp_sph, libcint_1e_pnucp_cart, &
                              libcint_gto_norm, LIBCINT_BAS_SLOTS, &
                              LIBCINT_ATOM_OF, LIBCINT_ANG_OF, LIBCINT_NPRIM_OF, &
                              LIBCINT_NCTR_OF, LIBCINT_PTR_EXP, LIBCINT_PTR_COEFF
   implicit none
   private

   public :: apply_sfx2c1e
   public :: sfx2c1e_core_hamiltonian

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

   integer, parameter :: OP_OVLP = 1, OP_KIN = 2, OP_NUC = 3, OP_PNUCP = 4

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

      real(dp), allocatable :: h(:, :)

      if (mol%necpbas > 0) then
         call error%set(ERROR_VALIDATION, "model.relativistic 'sfx2c1e' with an "// &
                        "effective core potential: the potential already stands in "// &
                        "for a relativistic core. Use an all-electron basis, or drop "// &
                        "model.relativistic.")
         return
      end if
      call sfx2c1e_core_hamiltonian(mol, h, error)
      if (error%has_error()) return
      call move_alloc(h, mol%relativistic_hcore)
   end subroutine apply_sfx2c1e

   subroutine sfx2c1e_core_hamiltonian(mol, h, error)
      !! The sf-X2C-1e core Hamiltonian in the molecule's contracted AO basis
      type(czt_molecule_t), intent(in) :: mol
      real(dp), allocatable, intent(out) :: h(:, :)   !! (nao, nao), hartree
      type(error_t), intent(inout) :: error

      integer, allocatable :: pbas(:, :)
      real(dp), allocatable :: penv(:), contraction(:, :)
      real(dp), allocatable :: s(:, :), t(:, :), v(:, :), w(:, :), hp(:, :), work(:, :)
      integer :: pnbas, pnao

      call decontract(mol, pbas, pnbas, penv, pnao, contraction)

      call primitive_matrix(mol, pbas, pnbas, penv, pnao, OP_OVLP, s)
      call primitive_matrix(mol, pbas, pnbas, penv, pnao, OP_KIN, t)
      call primitive_matrix(mol, pbas, pnbas, penv, pnao, OP_NUC, v)
      call primitive_matrix(mol, pbas, pnbas, penv, pnao, OP_PNUCP, w)

      call decoupled_hamiltonian(s, t, v, w, 1.0_dp/FINE_STRUCTURE, hp, error)
      if (error%has_error()) return

      ! C^T hp C
      allocate (work(pnao, mol%nao))
      allocate (h(mol%nao, mol%nao))
      call pic_gemm(hp, contraction, work)
      call pic_gemm(contraction, work, h, transa="T")
      ! Symmetric in exact arithmetic; make it so in floating point, since the
      ! SCF diagonalises it as a symmetric matrix.
      h = 0.5_dp*(h + transpose(h))
   end subroutine sfx2c1e_core_hamiltonian

   subroutine decoupled_hamiltonian(s, t, v, w, c, h, error)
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
      allocate (cl(n, m), e_pos(m))
      j = 0
      do i = 1, k
         if (e(i) <= -c**2) cycle
         j = j + 1
         cl(:, j) = a(1:n, i)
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

end module mqc_czt_x2c
