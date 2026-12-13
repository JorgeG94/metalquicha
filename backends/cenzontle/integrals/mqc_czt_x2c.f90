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
                              libcint_1e_ipnuc_sph, libcint_1e_ipnuc_cart, &
                              libcint_1e_iprinv_sph, libcint_1e_iprinv_cart, &
                              libcint_1e_ippnucp_sph, libcint_1e_ippnucp_cart, &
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

   real(dp), parameter :: DEGENERATE_THRESHOLD = 1.0e-7_dp
      !! Two solutions of the modified Dirac equation closer than this are one
      !! degenerate level, and the first-order coupling between them is
      !! dropped, as PySCF drops it: any rotation inside the level is a
      !! solution, and the decoupling does not depend on which.

   integer, parameter :: OP_OVLP = 1, OP_KIN = 2, OP_NUC = 3, OP_PNUCP = 4
   integer, parameter :: D_IPOVLP = 1, D_IPKIN = 2, D_IPNUC = 3, D_IPPNUCP = 4, &
                         D_IPRINV = 5, D_IPPRINVP = 6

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

   subroutine sfx2c1e_hcore_gradient(mol, density, gradient, error)
      !! Add `sum_ij D_ij dh_ij/dR` for the sf-X2C-1e core Hamiltonian
      !!
      !! The whole derivative of the core Hamiltonian, Hellmann-Feynman and
      !! basis-function terms together: a gradient that calls this adds no
      !! `dT` or `dV` of its own. `density` is whichever density the core
      !! Hamiltonian is traced with -- the SCF's total density, or a relaxed
      !! one.
      !!
      !! The derivative of the decoupling follows PySCF's
      !! `x2c.sfx2c1e_grad.gen_sf_hfw` (Cheng and Gauss, JCP 135, 084114
      !! (2011)): first-order perturbation theory on every solution of the
      !! modified Dirac equation, for the change in X, and the derivative of
      !! the renormalisation R from Eq. (34) of that paper. Refused when the
      !! decontracted basis has a linear dependency, which the energy projects
      !! out and whose derivative this does not carry.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: density(:, :)       !! (nao, nao), symmetric
      real(dp), intent(inout) :: gradient(:, :)   !! (3, natm), hartree/bohr, added to
      type(error_t), intent(inout) :: error

      ! TODO(mqc): one full perturbation-theory pass per atom and direction,
      ! O(3 natm (2n)^3) in the n primitive functions. Fine for a molecule
      ! with a few heavy atoms; the adjoint (one solve against the density)
      ! would make it O((2n)^3) once.
      integer, allocatable :: pbas(:, :), ao_atom(:), ipiv(:)
      real(dp), allocatable :: penv(:), contraction(:, :), env_at(:)
      real(dp), allocatable :: s(:, :), t(:, :), v(:, :), w(:, :)
      real(dp), allocatable :: s1(:, :, :), t1(:, :, :), v1(:, :, :), w1(:, :, :)
      real(dp), allocatable :: rinv1(:, :, :), prinvp1(:, :, :)
      real(dp), allocatable :: h0(:, :), m0(:, :), c0(:, :), e0(:), metric(:, :), d(:)
      real(dp), allocatable :: x(:, :), work(:, :), cl0_inv(:, :), x0(:, :)
      real(dp), allocatable :: t0x0(:, :), s_nesc0(:, :), w_sqrt(:), w_inv(:), v_s(:, :)
      real(dp), allocatable :: s_nesc0_vbas(:, :), wr0_sqrt(:), wr0_inv(:), vr0(:, :)
      real(dp), allocatable :: r0(:, :), c_fw0(:, :), h0_fw_half(:, :), dp_mat(:, :)
      real(dp), allocatable :: h1(:, :), m1(:, :), h1mo(:, :), s1mo(:, :), c1(:, :)
      real(dp), allocatable :: c0_elec(:, :)  !! The electronic solutions, `c0(:, n+1:2n)`
      real(dp), allocatable :: c1_ao(:, :), tmp(:, :), x1(:, :), s_nesc1(:, :), r1(:, :)
      real(dp), allocatable :: c_fw1(:, :), hfw1(:, :), t1cc(:, :), s1cc(:, :)
      real(dp) :: c, z, gap
      integer :: pnbas, pnao, n, n2, i, j, k, ia, comp, info

      c = 1.0_dp/FINE_STRUCTURE
      call decontract(mol, pbas, pnbas, penv, pnao, contraction)
      n = pnao
      n2 = 2*n

      call primitive_matrix(mol, pbas, pnbas, penv, pnao, OP_OVLP, s)
      call primitive_matrix(mol, pbas, pnbas, penv, pnao, OP_KIN, t)
      call primitive_matrix(mol, pbas, pnbas, penv, pnao, OP_NUC, v)
      call primitive_matrix(mol, pbas, pnbas, penv, pnao, OP_PNUCP, w)
      call primitive_deriv(mol, pbas, pnbas, penv, pnao, D_IPOVLP, s1)
      call primitive_deriv(mol, pbas, pnbas, penv, pnao, D_IPKIN, t1)
      call primitive_deriv(mol, pbas, pnbas, penv, pnao, D_IPNUC, v1)
      call primitive_deriv(mol, pbas, pnbas, penv, pnao, D_IPPNUCP, w1)
      call primitive_ao_atoms(mol, pbas, pnbas, pnao, ao_atom)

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

      ! ---- one perturbation per atom and direction ------------------------
      allocate (h1(n2, n2), m1(n2, n2), h1mo(n2, n), s1mo(n2, n), c1(n2, n))
      c0_elec = c0(:, n + 1:n2)
      allocate (c1_ao(n2, n), tmp(n, n), x1(n, n), s_nesc1(n, n), r1(n, n))
      allocate (c_fw1(n2, n), hfw1(n, n), t1cc(n, n), s1cc(n, n))
      deallocate (work)
      allocate (work(n2, n2))
      allocate (env_at(size(penv)))
      do ia = 1, mol%natm
         ! The nucleus's own term, about its position, scaled by its charge.
         z = mol%charges(ia)
         env_at = penv
         env_at(LIBCINT_PTR_RINV_ORIG + 1:LIBCINT_PTR_RINV_ORIG + 3) = mol%coords(:, ia)
         call primitive_deriv(mol, pbas, pnbas, env_at, pnao, D_IPRINV, rinv1)
         call primitive_deriv(mol, pbas, pnbas, env_at, pnao, D_IPPRINVP, prinvp1)
         rinv1 = -z*rinv1
         prinvp1 = -z*prinvp1
         do i = 1, n
            if (ao_atom(i) /= ia) cycle
            rinv1(i, :, :) = rinv1(i, :, :) - v1(i, :, :)
            prinvp1(i, :, :) = prinvp1(i, :, :) - w1(i, :, :)
         end do

         do comp = 1, 3
            ! d/dR_A of a function on A is minus libcint's nabla on the bra.
            s1cc = 0.0_dp
            t1cc = 0.0_dp
            do i = 1, n
               if (ao_atom(i) /= ia) cycle
               s1cc(i, :) = s1cc(i, :) - s1(i, :, comp)
               s1cc(:, i) = s1cc(:, i) - s1(i, :, comp)
               t1cc(i, :) = t1cc(i, :) - t1(i, :, comp)
               t1cc(:, i) = t1cc(:, i) - t1(i, :, comp)
            end do
            h1 = 0.0_dp
            m1 = 0.0_dp
            h1(1:n, 1:n) = rinv1(:, :, comp) + transpose(rinv1(:, :, comp))
            h1(1:n, n + 1:n2) = t1cc
            h1(n + 1:n2, 1:n) = t1cc
            h1(n + 1:n2, n + 1:n2) = (prinvp1(:, :, comp) + transpose(prinvp1(:, :, comp))) &
                                     *(0.25_dp/c**2) - t1cc
            m1(1:n, 1:n) = s1cc
            m1(n + 1:n2, n + 1:n2) = t1cc*(0.5_dp/c**2)

            ! First-order change of the electronic solutions. Only the
            ! columns of the electronic solutions are read, so only those are
            ! transformed: c0^T (h1 c0_elec), half the work of c0^T h1 c0.
            call half_sandwich(c0, h1, c0_elec, h1mo)
            call half_sandwich(c0, m1, c0_elec, s1mo)
            do j = 1, n
               k = n + j
               do i = 1, n2
                  gap = e0(i) - e0(k)
                  if (abs(gap) < DEGENERATE_THRESHOLD) then
                     c1(i, j) = 0.0_dp
                  else
                     c1(i, j) = -(h1mo(i, j) - s1mo(i, j)*e0(k))/gap
                  end if
               end do
            end do
            call pic_gemm(c0, c1, c1_ao)

            ! X1 = (C_S1 - X0 C_L1) C_L^-1
            tmp = c1_ao(n + 1:n2, :)
            call pic_gemm(x0, c1_ao(1:n, :), tmp, alpha=-1.0_dp, beta=1.0_dp)
            call pic_gemm(tmp, cl0_inv, x1)

            call pic_gemm(x1, t0x0, s_nesc1, transa="T")
            s_nesc1 = s_nesc1 + transpose(s_nesc1)
            call sandwich(x0, m1(n + 1:n2, n + 1:n2), tmp)
            s_nesc1 = s_nesc1 + tmp + m1(1:n, 1:n)

            call renormalisation_derivative(w_sqrt, w_inv, v_s, s_nesc0_vbas, m1(1:n, 1:n), &
                                            s_nesc1, wr0_inv, vr0, r1)

            ! c_fw1 = [R1; X0 R1 + X1 R0]
            c_fw1(1:n, :) = r1
            call pic_gemm(x0, r1, c_fw1(n + 1:n2, :))
            call pic_gemm(x1, r0, c_fw1(n + 1:n2, :), beta=1.0_dp)

            ! hfw1 = c_fw1^T H0 c_fw0 + transpose + c_fw0^T H1 c_fw0
            call pic_gemm(c_fw1, h0_fw_half, hfw1, transa="T")
            hfw1 = hfw1 + transpose(hfw1)
            call pic_gemm(h1, c_fw0, work(:, 1:n))
            call pic_gemm(c_fw0, work(:, 1:n), tmp, transa="T")
            hfw1 = hfw1 + tmp

            gradient(comp, ia) = gradient(comp, ia) + sum(dp_mat*hfw1)
         end do
      end do
   end subroutine sfx2c1e_hcore_gradient

   subroutine renormalisation_derivative(w_sqrt, w_inv, v_s, s_nesc0_vbas, s1, s_nesc1, &
                                         wr0_inv, vr0, r1)
      !! dR for R = S^-1/2 (S^-1/2 S~ S^-1/2)^-1/2 S^1/2, PySCF's `_get_r1`
      !!
      !! Cheng and Gauss, JCP 135, 084114 (2011), Eq. (34): the derivative of
      !! each matrix square root through the Sylvester equation it satisfies,
      !! solved in the eigenbasis of the matrix being rooted.
      real(dp), intent(in) :: w_sqrt(:), w_inv(:)   !! S's eigenvalues, rooted and inverse-rooted
      real(dp), intent(in) :: v_s(:, :)             !! S's eigenvectors
      real(dp), intent(in) :: s_nesc0_vbas(:, :)    !! S~ in S's eigenbasis
      real(dp), intent(in) :: s1(:, :), s_nesc1(:, :)   !! dS and dS~, AO basis
      real(dp), intent(in) :: wr0_inv(:)           !! Inverse roots of the middle matrix
      real(dp), intent(in) :: vr0(:, :)             !! Its eigenvectors
      real(dp), intent(out) :: r1(:, :)

      real(dp), allocatable :: s1v(:, :), sn1v(:, :), s1_sqrt(:, :), s1_invsqrt(:, :)
      real(dp), allocatable :: mid(:, :), a(:, :), b(:, :), vr0_wr0(:, :), vr0_s0(:, :)
      real(dp), allocatable :: vr0_s0_inv(:, :)
      integer :: n, i, j

      n = size(s1, 1)
      allocate (s1v(n, n), sn1v(n, n), s1_sqrt(n, n), s1_invsqrt(n, n), mid(n, n))
      allocate (a(n, n), b(n, n), vr0_wr0(n, n), vr0_s0(n, n), vr0_s0_inv(n, n))
      call sandwich(v_s, s1, s1v)
      call sandwich(v_s, s_nesc1, sn1v)
      do j = 1, n
         do i = 1, n
            s1_sqrt(i, j) = s1v(i, j)/(w_sqrt(i) + w_sqrt(j))
            s1_invsqrt(i, j) = -w_inv(i)**2*s1v(i, j)*w_inv(j)**2/(w_inv(i) + w_inv(j))
         end do
      end do
      call pic_gemm(s1_invsqrt, s_nesc0_vbas, mid)
      do j = 1, n
         mid(:, j) = mid(:, j)*w_inv(j)
      end do
      mid = mid + transpose(mid)
      do j = 1, n
         mid(:, j) = mid(:, j) + w_inv*sn1v(:, j)*w_inv(j)
      end do
      call sandwich(vr0, mid, a)
      do j = 1, n
         do i = 1, n
            mid(i, j) = -a(i, j)/(wr0_inv(i) + wr0_inv(j))*wr0_inv(i)**2*wr0_inv(j)**2
         end do
      end do
      do j = 1, n
         vr0_wr0(:, j) = vr0(:, j)*wr0_inv(j)
         vr0_s0(j, :) = vr0(:, j)
         vr0_s0_inv(j, :) = vr0(:, j)
      end do
      do j = 1, n
         vr0_s0(:, j) = vr0_s0(:, j)*w_sqrt(j)
         vr0_s0_inv(:, j) = vr0_s0_inv(:, j)*w_inv(j)
      end do
      ! R1 = vr0_s0_inv^T mid vr0_s0
      call pic_gemm(vr0_s0_inv, mid, a, transa="T")
      call pic_gemm(a, vr0_s0, r1)
      ! + s1_invsqrt vr0_wr0 vr0_s0
      call pic_gemm(s1_invsqrt, vr0_wr0, a)
      call pic_gemm(a, vr0_s0, r1, beta=1.0_dp)
      ! + vr0_s0_inv^T vr0_wr0^T s1_sqrt
      call pic_gemm(vr0_s0_inv, vr0_wr0, a, transa="T", transb="T")
      call pic_gemm(a, s1_sqrt, r1, beta=1.0_dp)
      call back_sandwich(v_s, r1)
   end subroutine renormalisation_derivative

   subroutine sandwich(u, a, out)
      !! out = u^T a u
      real(dp), intent(in) :: u(:, :), a(:, :)
      real(dp), intent(out) :: out(:, :)

      real(dp), allocatable :: au(:, :)

      allocate (au(size(a, 1), size(u, 2)))
      call pic_gemm(a, u, au)
      call pic_gemm(u, au, out, transa="T")
   end subroutine sandwich

   subroutine half_sandwich(u, a, v, out)
      !! out = u^T a v
      real(dp), intent(in) :: u(:, :), a(:, :), v(:, :)
      real(dp), intent(out) :: out(:, :)

      real(dp), allocatable :: av(:, :)

      allocate (av(size(a, 1), size(v, 2)))
      call pic_gemm(a, v, av)
      call pic_gemm(u, av, out, transa="T")
   end subroutine half_sandwich

   subroutine back_sandwich(u, a)
      !! a = u a u^T, in place
      real(dp), intent(in) :: u(:, :)
      real(dp), intent(inout) :: a(:, :)

      real(dp), allocatable :: au(:, :)

      allocate (au(size(a, 1), size(u, 1)))
      call pic_gemm(a, u, au, transb="T")
      call pic_gemm(u, au, a)
   end subroutine back_sandwich

   subroutine primitive_ao_atoms(mol, pbas, pnbas, pnao, ao_atom)
      !! The atom, 1-based, each primitive function sits on
      type(czt_molecule_t), intent(in) :: mol
      integer, intent(in) :: pbas(:, :)
      integer, intent(in) :: pnbas, pnao
      integer, allocatable, intent(out) :: ao_atom(:)

      integer :: ish, off, di

      allocate (ao_atom(pnao))
      off = 0
      do ish = 1, pnbas
         di = shell_dim(mol%cartesian, ish - 1, pbas)
         ao_atom(off + 1:off + di) = pbas(LIBCINT_ATOM_OF, ish) + 1
         off = off + di
      end do
   end subroutine primitive_ao_atoms

   subroutine primitive_deriv(mol, pbas, pnbas, penv, pnao, which, matrix)
      !! A first-derivative integral over the primitive shells, every pair
      !!
      !! `matrix(i, j, x) = (nabla_x i|O|j)`, nabla on the bra, libcint's sign.
      !! Not symmetric, so every ordered shell pair runs.
      type(czt_molecule_t), intent(in) :: mol
      integer, intent(in) :: pbas(:, :)
      integer, intent(in) :: pnbas, pnao, which
      real(dp), intent(in) :: penv(:)
      real(dp), allocatable, intent(out) :: matrix(:, :, :)

      real(dp), allocatable :: buf(:)
      integer, allocatable :: offset(:)
      integer :: ish, jsh, di, dj, i, j, comp, ret, io, jo, max_dim
      integer :: shls(2)

      allocate (offset(pnbas + 1))
      offset(1) = 0
      max_dim = 1
      do ish = 1, pnbas
         di = shell_dim(mol%cartesian, ish - 1, pbas)
         offset(ish + 1) = offset(ish) + di
         max_dim = max(max_dim, di)
      end do

      allocate (matrix(pnao, pnao, 3))
      matrix = 0.0_dp
      !$omp parallel default(none) &
      !$omp    shared(mol, pbas, pnbas, penv, which, matrix, offset, max_dim) &
      !$omp    private(ish, jsh, di, dj, io, jo, i, j, comp, ret, shls, buf)
      allocate (buf(3*max_dim**2))
      !$omp do schedule(dynamic)
      do ish = 1, pnbas
         di = shell_dim(mol%cartesian, ish - 1, pbas)
         io = offset(ish)
         do jsh = 1, pnbas
            dj = shell_dim(mol%cartesian, jsh - 1, pbas)
            jo = offset(jsh)
            shls = [ish - 1, jsh - 1]
            ret = deriv_block(mol%cartesian, which, buf, shls, mol%atm, mol%natm, &
                              pbas, pnbas, penv)
            if (ret == 0) cycle
            do comp = 1, 3
               do j = 1, dj
                  do i = 1, di
                     matrix(io + i, jo + j, comp) = buf(i + (j - 1)*di + (comp - 1)*di*dj)
                  end do
               end do
            end do
         end do
      end do
      !$omp end do
      deallocate (buf)
      !$omp end parallel
   end subroutine primitive_deriv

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
         case (D_IPNUC)
            ret = libcint_1e_ipnuc_cart(buf, shls, atm, natm, bas, nbas, env)
         case (D_IPPNUCP)
            ret = libcint_1e_ippnucp_cart(buf, shls, atm, natm, bas, nbas, env)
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
         case (D_IPNUC)
            ret = libcint_1e_ipnuc_sph(buf, shls, atm, natm, bas, nbas, env)
         case (D_IPPNUCP)
            ret = libcint_1e_ippnucp_sph(buf, shls, atm, natm, bas, nbas, env)
         case (D_IPRINV)
            ret = libcint_1e_iprinv_sph(buf, shls, atm, natm, bas, nbas, env)
         case default
            ret = libcint_1e_ipprinvp_sph(buf, shls, atm, natm, bas, nbas, env)
         end select
      end if
   end function deriv_block

end module mqc_czt_x2c
