!! Slater-geminal two-electron integrals for the explicitly correlated methods
module mqc_czt_f12_integrals
   !! The fitting integrals of `exp(-zeta r12)` and `exp(-zeta r12)/r12`
   !!
   !! libfint carries both kernels as four-centre integrals only. A
   !! three-centre one is the same call with a fourth function that is one
   !! everywhere: an s shell of zero exponent, whose coefficient cancels the
   !! `1/sqrt(4 pi)` of the spherical harmonic.
   !!
   !! Every kernel here has a positive Fourier transform, so each is an inner
   !! product and obeys its own Schwarz inequality, which is what the screening
   !! uses.
   use pic_types, only: dp
   use pic_blas_interfaces, only: pic_gemm
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_czt_integrals, only: czt_molecule_t, max_block
   use libcint_fortran, only: LIBCINT_BAS_SLOTS, LIBCINT_ATOM_OF, LIBCINT_ANG_OF, &
                              LIBCINT_NPRIM_OF, LIBCINT_NCTR_OF, LIBCINT_PTR_EXP, &
                              LIBCINT_PTR_COEFF
#ifdef MQC_WITH_F12
   use cint_gen_f12, only: int2e_stg_sph, int2e_yp_sph
   use cint_workspace, only: cint_ws
#endif
   implicit none
   private

   public :: f12_integrals_available
   public :: check_f12_basis
   public :: merge_czt_molecules
   public :: f12_three_centre_half
   public :: f12_two_centre
   public :: KERNEL_SLATER, KERNEL_YUKAWA

   integer, parameter :: KERNEL_SLATER = 1   !! `exp(-zeta r12)`
   integer, parameter :: KERNEL_YUKAWA = 2
      !! `exp(-zeta r12)/r12`; a zero exponent makes it the Coulomb kernel

   integer, parameter :: MAX_TOTAL_L = 24
      !! Largest sum of the four angular momenta libfint's tabulated
      !! quadrature covers, thirteen roots. It does not check for itself.
   integer, parameter :: ENV_F12_ZETA = 9    !! 0-based slot the exponent is read from
   real(dp), parameter :: TABLE_MIN = 1.0e-7_dp
   real(dp), parameter :: TABLE_MAX = 1.0e3_dp
      !! What libfint's quadrature is tabulated for, in `geminal_argument`. A
      !! decade beyond either end it returns wrong numbers, and further out it
      !! stops the program.
   real(dp), parameter :: SCREEN = 1.0e-13_dp
      !! Shell triplets bounded by this are not evaluated

   type :: f12_shells_t
      !! Two bases and the unit shell, in the flat tables libfint takes
      integer :: natm = 0
      integer :: nbas = 0
      integer :: unit_shell = 0                  !! 0-based
      integer, allocatable :: atm(:)
      integer, allocatable :: bas(:)
      real(dp), allocatable :: env(:)
      integer, allocatable :: offs(:)
         !! (0:nbas) first function of each shell, 0-based, counted from the
         !! start of the basis it belongs to
      integer, allocatable :: dims(:)            !! (0:nbas-1) functions per shell
   end type f12_shells_t

contains

   pure function f12_integrals_available() result(available)
      !! Whether libfint was built with the geminal integrals
      logical :: available
#ifdef MQC_WITH_F12
      available = .true.
#else
      available = .false.
#endif
   end function f12_integrals_available

   subroutine check_f12_basis(union, n_orbital_shells, aux, zeta, error)
      !! Refuse what the kernels cannot represent
      !!
      !! `union` holds the orbital shells first, `n_orbital_shells` of them. The
      !! integrals are those of `exp(-zeta r12)`, with and without `1/r12`, and
      !! of its square.
      type(czt_molecule_t), intent(in) :: union, aux
      integer, intent(in) :: n_orbital_shells
      real(dp), intent(in) :: zeta               !! 1/Bohr
      type(error_t), intent(inout) :: error

      integer :: l_union, l_orbital, l_aux
      real(dp) :: low_union, high_union, low_orbital, high_orbital, low_aux, high_aux
      real(dp) :: least, most
      character(len=16) :: text, text_most

      if (.not. f12_integrals_available()) then
         call error%set(ERROR_VALIDATION, "this build has no Slater-geminal integrals: "// &
                        "configure with -DMQC_ENABLE_F12=ON to run an F12 method")
         return
      end if
      if (union%cartesian .or. aux%cartesian) then
         call error%set(ERROR_VALIDATION, "the Slater-geminal integrals are spherical "// &
                        "only, and one of the basis sets is Cartesian")
         return
      end if
      l_union = maxval(union%bas(LIBCINT_ANG_OF, :union%nbas))
      l_orbital = maxval(union%bas(LIBCINT_ANG_OF, :n_orbital_shells))
      l_aux = maxval(aux%bas(LIBCINT_ANG_OF, :aux%nbas))
      if (max(2*(l_union + l_orbital), l_union + l_orbital + l_aux, 2*l_aux) > MAX_TOTAL_L) then
         write (text, "(i0)") MAX_TOTAL_L
         call error%set(ERROR_VALIDATION, "the Slater-geminal integrals stop at a total "// &
                        "angular momentum of "//trim(text)//", and these basis sets go beyond it")
         return
      end if

      ! The reduced exponent grows with every exponent in it, so its extremes
      ! are at the extremes of the basis sets. The square of the geminal has
      ! twice the exponent and so sets the upper limit.
      call exponent_range(union, 1, union%nbas, low_union, high_union)
      call exponent_range(union, 1, n_orbital_shells, low_orbital, high_orbital)
      call exponent_range(aux, 1, aux%nbas, low_aux, high_aux)
      least = sqrt(4.0_dp*TABLE_MIN*max(reduced(high_union + high_orbital, high_aux), &
                                        reduced(high_aux, high_aux)))
      most = 0.5_dp*sqrt(4.0_dp*TABLE_MAX*min(reduced(low_union + low_orbital, low_aux), &
                                              reduced(low_aux, low_aux)))
      if (.not. (zeta >= least .and. zeta < most)) then
         write (text, "(f0.4)") least
         write (text_most, "(f0.4)") most
         call error%set(ERROR_VALIDATION, "the geminal exponent "// &
                        "(keywords.correlation.f12_exponent) is outside what the "// &
                        "Slater-geminal integrals are tabulated for: with these basis "// &
                        "sets it must lie between "//trim(text)//" and "//trim(text_most))
      end if
   end subroutine check_f12_basis

   pure subroutine exponent_range(mol, first, last, low, high)
      !! The smallest and largest primitive exponent of a range of shells
      type(czt_molecule_t), intent(in) :: mol
      integer, intent(in) :: first, last         !! 1-based
      real(dp), intent(out) :: low, high

      integer :: ish, at, n

      low = huge(1.0_dp)
      high = 0.0_dp
      do ish = first, last
         at = mol%bas(LIBCINT_PTR_EXP, ish)
         n = mol%bas(LIBCINT_NPRIM_OF, ish)
         low = min(low, minval(mol%env(at + 1:at + n)))
         high = max(high, maxval(mol%env(at + 1:at + n)))
      end do
   end subroutine exponent_range

   pure function reduced(bra, ket) result(rho)
      !! The reduced exponent of two Gaussian distributions
      real(dp), intent(in) :: bra, ket
      real(dp) :: rho

      rho = bra*ket/(bra + ket)
   end function reduced

   pure function geminal_argument(zeta, rho) result(u)
      !! What the quadrature is tabulated against, at reduced exponent `rho`
      real(dp), intent(in) :: zeta, rho
      real(dp) :: u

      u = 0.25_dp*zeta**2/rho
   end function geminal_argument

   subroutine merge_czt_molecules(first, second, merged)
      !! One molecule with the shells of `first`, then those of `second`
      !!
      !! Both must be on the same atoms in the same order. The nuclei are those
      !! of `first`, once.
      type(czt_molecule_t), intent(in) :: first, second
      type(czt_molecule_t), intent(out) :: merged

      integer :: n_env, n1, n2

      n_env = size(first%env)
      n1 = first%nbas
      n2 = second%nbas
      merged%natm = first%natm
      merged%nbas = n1 + n2
      merged%nao = first%nao + second%nao
      merged%cartesian = first%cartesian
      merged%atm = first%atm
      merged%charges = first%charges
      merged%atomic_numbers = first%atomic_numbers
      merged%coords = first%coords
      allocate (merged%bas(size(first%bas, 1), n1 + n2))
      merged%bas(:, :n1) = first%bas(:, :n1)
      merged%bas(:, n1 + 1:) = second%bas(:, :n2)
      merged%bas(LIBCINT_PTR_EXP, n1 + 1:) = second%bas(LIBCINT_PTR_EXP, :n2) + n_env
      merged%bas(LIBCINT_PTR_COEFF, n1 + 1:) = second%bas(LIBCINT_PTR_COEFF, :n2) + n_env
      merged%bas_with_ecp = merged%bas
      merged%env = [first%env, second%env]
      merged%shell_offset = [first%shell_offset(:n1), second%shell_offset(:n2 + 1) + first%nao]
   end subroutine merge_czt_molecules

   subroutine build_shells(orb, aux, zeta, shells)
      !! The flat tables for one pass at one exponent
      type(czt_molecule_t), intent(in) :: orb, aux
      real(dp), intent(in) :: zeta
      type(f12_shells_t), intent(out) :: shells

      integer, allocatable :: bas(:, :)
      real(dp), parameter :: UNIT_COEFFICIENT = sqrt(16.0_dp*atan(1.0_dp))
      integer :: n_env, n_env_all, no, na, ish

      no = orb%nbas
      na = aux%nbas
      n_env = size(orb%env)
      n_env_all = n_env + size(aux%env)
      shells%natm = orb%natm
      shells%nbas = no + na + 1
      shells%unit_shell = no + na
      shells%env = [orb%env, aux%env, 0.0_dp, UNIT_COEFFICIENT]
      shells%env(ENV_F12_ZETA + 1) = zeta
      shells%atm = reshape(orb%atm, [size(orb%atm)])

      allocate (bas(LIBCINT_BAS_SLOTS, shells%nbas), source=0)
      bas(:, :no) = orb%bas(:, :no)
      bas(:, no + 1:no + na) = aux%bas(:, :na)
      bas(LIBCINT_PTR_EXP, no + 1:no + na) = aux%bas(LIBCINT_PTR_EXP, :na) + n_env
      bas(LIBCINT_PTR_COEFF, no + 1:no + na) = aux%bas(LIBCINT_PTR_COEFF, :na) + n_env
      bas(LIBCINT_NPRIM_OF, shells%nbas) = 1
      bas(LIBCINT_NCTR_OF, shells%nbas) = 1
      bas(LIBCINT_PTR_EXP, shells%nbas) = n_env_all
      bas(LIBCINT_PTR_COEFF, shells%nbas) = n_env_all + 1
      shells%bas = reshape(bas, [size(bas)])

      allocate (shells%offs(0:shells%nbas), shells%dims(0:shells%nbas - 1))
      do ish = 0, no - 1
         shells%offs(ish) = orb%shell_offset(ish + 1)
         shells%dims(ish) = orb%shell_offset(ish + 2) - orb%shell_offset(ish + 1)
      end do
      do ish = 0, na - 1
         shells%offs(no + ish) = aux%shell_offset(ish + 1)
         shells%dims(no + ish) = aux%shell_offset(ish + 2) - aux%shell_offset(ish + 1)
      end do
      shells%offs(no + na:) = 0
      shells%dims(no + na) = 1
   end subroutine build_shells

#ifdef MQC_WITH_F12
   subroutine geminal_block(kernel, shells, shls, buf, ws, n)
      !! One shell quartet, `buf(1:n)` with the first index fastest
      integer, intent(in) :: kernel
      type(f12_shells_t), intent(in), target :: shells
      integer, intent(in) :: shls(4)            !! 0-based
      real(dp), intent(inout) :: buf(:)
      contiguous :: buf
      type(cint_ws), intent(inout) :: ws
      integer, intent(out) :: n                 !! Zero when the block vanishes

      integer :: dims(4)
      logical :: has_value

      dims = shells%dims(shls)
      n = product(dims)
      if (kernel == KERNEL_SLATER) then
         has_value = int2e_stg_sph(buf, dims, shls, shells%atm, shells%natm, shells%bas, &
                                   shells%nbas, shells%env, ws)
      else
         has_value = int2e_yp_sph(buf, dims, shls, shells%atm, shells%natm, shells%bas, &
                                  shells%nbas, shells%env, ws)
      end if
      if (.not. has_value) n = 0
   end subroutine geminal_block

   subroutine pair_bounds(orb, kernel, zeta, shells, n_bra, n_ket, bounds)
      !! At least `sqrt(max (mn|k|mn))` for every bra and ket shell of a pass
      !!
      !! A pair of tight orbital shells repels itself at a reduced exponent no
      !! integral with a fitting function reaches, and can leave the table there.
      !! Its bound is then Coulomb's: the transform of `exp(-zeta r)/r` is below
      !! that of `1/r` everywhere, and that of `exp(-zeta r)` below it over
      !! `2 zeta`.
      type(czt_molecule_t), intent(in) :: orb
      integer, intent(in) :: kernel, n_bra, n_ket
      real(dp), intent(in) :: zeta
      type(f12_shells_t), intent(in) :: shells
      real(dp), allocatable, intent(out) :: bounds(:, :)   !! (0:n_bra-1, 0:n_ket-1)

      type(cint_ws), allocatable :: ws
      type(f12_shells_t) :: coulomb
      real(dp), allocatable :: buf(:), low(:), high(:)
      integer :: ish, jsh, n, d, i, widest
      real(dp) :: largest

      allocate (bounds(0:n_bra - 1, 0:n_ket - 1), low(0:n_bra - 1), high(0:n_bra - 1))
      do ish = 0, n_bra - 1
         call exponent_range(orb, ish + 1, ish + 1, low(ish), high(ish))
      end do
      coulomb = shells
      coulomb%env(ENV_F12_ZETA + 1) = 0.0_dp
      widest = maxval(shells%dims)
      !$omp parallel default(none) &
      !$omp    shared(kernel, zeta, shells, coulomb, low, high, n_bra, n_ket, bounds, widest) &
      !$omp    private(ish, jsh, n, d, i, largest, buf, ws)
      allocate (ws)
      allocate (buf(widest**4))
      !$omp do schedule(dynamic)
      do ish = 0, n_bra - 1
         do jsh = 0, n_ket - 1
            if (geminal_argument(zeta, 0.5_dp*(high(ish) + high(jsh))) >= TABLE_MIN .and. &
                geminal_argument(zeta, 0.5_dp*(low(ish) + low(jsh))) < TABLE_MAX) then
               call geminal_block(kernel, shells, [ish, jsh, ish, jsh], buf, ws, n)
            else
               call geminal_block(KERNEL_YUKAWA, coulomb, [ish, jsh, ish, jsh], buf, ws, n)
               if (kernel == KERNEL_SLATER) buf(:n) = buf(:n)/(2.0_dp*zeta)
            end if
            d = shells%dims(ish)*shells%dims(jsh)
            largest = 0.0_dp
            if (n > 0) then
               do i = 1, d
                  largest = max(largest, abs(buf(i + (i - 1)*d)))
               end do
            end if
            bounds(ish, jsh) = sqrt(largest)
         end do
      end do
      !$omp end do
      deallocate (buf, ws)
      !$omp end parallel
   end subroutine pair_bounds
#endif

   subroutine f12_three_centre_half(orb, aux, kernel, zeta, n_bra, n_ket, c_ket, metric, three)
      !! `(mu i|k|P)` with the ket orbital already transformed
      !!
      !! `mu` runs over the first `n_bra` shells of `orb` and `i` over the
      !! columns of `c_ket`, which are expanded in its first `n_ket` shells.
      !! Transformed one auxiliary shell at a time, so the untransformed tensor
      !! is never held.
      type(czt_molecule_t), intent(in) :: orb, aux
      integer, intent(in) :: kernel              !! `KERNEL_*`
      real(dp), intent(in) :: zeta
      integer, intent(in) :: n_bra, n_ket        !! Shells, `n_ket <= n_bra`
      real(dp), intent(in) :: c_ket(:, :)        !! (functions of the ket shells, n_i)
      real(dp), intent(in) :: metric(:, :)
         !! `(P|k|Q)` at the same exponent. Its diagonal is half the screen.
      real(dp), allocatable, intent(out) :: three(:, :, :)
         !! (functions of the bra shells, naux, n_i)
#ifdef MQC_WITH_F12
      type(f12_shells_t) :: shells
      type(cint_ws), allocatable :: ws
      real(dp), allocatable :: buf(:), block(:, :, :), half(:, :), bounds(:, :)
      real(dp) :: aux_bound
      integer :: ish, jsh, ksh, di, dj, dk, io, jo, ko, i, j, k, n, m
      integer :: nf_bra, nf_ket, n_i, widest, widest_aux

      nf_bra = orb%shell_offset(n_bra + 1)
      nf_ket = orb%shell_offset(n_ket + 1)
      n_i = size(c_ket, 2)
      call build_shells(orb, aux, zeta, shells)
      call pair_bounds(orb, kernel, zeta, shells, n_bra, n_ket, bounds)
      allocate (three(nf_bra, aux%nao, n_i))
      widest = max_block(orb)
      widest_aux = max_block(aux)

      !$omp parallel default(none) &
      !$omp    shared(orb, aux, kernel, shells, bounds, metric, c_ket, three, n_bra, n_ket, &
      !$omp           nf_bra, nf_ket, n_i, widest, widest_aux) &
      !$omp    private(ish, jsh, ksh, di, dj, dk, io, jo, ko, i, j, k, n, m, aux_bound, &
      !$omp            buf, block, half, ws)
      allocate (ws)
      allocate (buf(widest**2*widest_aux), block(nf_bra, nf_ket, widest_aux), half(nf_bra, n_i))
      !$omp do schedule(dynamic)
      do ksh = 0, aux%nbas - 1
         dk = shells%dims(orb%nbas + ksh)
         ko = shells%offs(orb%nbas + ksh)
         aux_bound = 0.0_dp
         do k = 1, dk
            aux_bound = max(aux_bound, sqrt(abs(metric(ko + k, ko + k))))
         end do
         block(:, :, :dk) = 0.0_dp
         do jsh = 0, n_ket - 1
            dj = shells%dims(jsh)
            jo = shells%offs(jsh)
            do ish = jsh, n_bra - 1
               if (bounds(ish, jsh)*aux_bound < SCREEN) cycle
               di = shells%dims(ish)
               io = shells%offs(ish)
               call geminal_block(kernel, shells, &
                                  [ish, jsh, orb%nbas + ksh, shells%unit_shell], buf, ws, n)
               if (n == 0) cycle
               m = 0
               do k = 1, dk
                  do j = 1, dj
                     do i = 1, di
                        m = m + 1
                        block(io + i, jo + j, k) = buf(m)
                        if (ish < n_ket) block(jo + j, io + i, k) = buf(m)
                     end do
                  end do
               end do
            end do
         end do
         do k = 1, dk
            call pic_gemm(block(:, :, k), c_ket, half)
            three(:, ko + k, :) = half
         end do
      end do
      !$omp end do
      deallocate (buf, block, half, ws)
      !$omp end parallel
#else
      ! Never reached: `check_f12_basis` refuses a build without the integrals.
      allocate (three(orb%shell_offset(n_bra + 1), size(metric, 1), size(c_ket, 2)), source=0.0_dp)
      if (kernel < 0 .or. zeta < 0.0_dp .or. n_ket < 0 .or. aux%nao < 0) three = 0.0_dp
#endif
   end subroutine f12_three_centre_half

   subroutine f12_two_centre(aux, kernel, zeta, metric)
      !! `(P|k|Q)` over the auxiliary basis
      type(czt_molecule_t), intent(in) :: aux
      integer, intent(in) :: kernel              !! `KERNEL_*`
      real(dp), intent(in) :: zeta
      real(dp), allocatable, intent(out) :: metric(:, :)
#ifdef MQC_WITH_F12
      type(f12_shells_t) :: shells
      type(cint_ws), allocatable :: ws
      real(dp), allocatable :: buf(:)
      type(czt_molecule_t) :: none
      integer :: ish, jsh, di, dj, io, jo, i, j, n, widest

      ! An orbital basis of no shells, on the same atoms.
      none%natm = aux%natm
      none%atm = aux%atm
      allocate (none%bas(size(aux%bas, 1), 0), none%env(0), none%shell_offset(1))
      none%shell_offset = 0
      call build_shells(none, aux, zeta, shells)
      allocate (metric(aux%nao, aux%nao))
      widest = max_block(aux)

      !$omp parallel default(none) shared(aux, kernel, shells, metric, widest) &
      !$omp    private(ish, jsh, di, dj, io, jo, i, j, n, buf, ws)
      allocate (ws)
      allocate (buf(widest**2))
      !$omp do schedule(dynamic)
      do ish = 0, aux%nbas - 1
         di = shells%dims(ish)
         io = shells%offs(ish)
         do jsh = 0, ish
            dj = shells%dims(jsh)
            jo = shells%offs(jsh)
            call geminal_block(kernel, shells, &
                               [ish, shells%unit_shell, jsh, shells%unit_shell], buf, ws, n)
            if (n == 0) buf(:di*dj) = 0.0_dp
            do j = 1, dj
               do i = 1, di
                  metric(io + i, jo + j) = buf(i + (j - 1)*di)
                  metric(jo + j, io + i) = buf(i + (j - 1)*di)
               end do
            end do
         end do
      end do
      !$omp end do
      deallocate (buf, ws)
      !$omp end parallel
#else
      allocate (metric(aux%nao, aux%nao), source=0.0_dp)
      if (kernel < 0 .or. zeta < 0.0_dp) metric = 0.0_dp
#endif
   end subroutine f12_two_centre

end module mqc_czt_f12_integrals
