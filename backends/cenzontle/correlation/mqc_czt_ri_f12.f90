!! The explicitly correlated corrections to closed-shell RI-MP2 and RI-CCSD
module mqc_czt_ri_f12
   !! F12 corrections in ansatz 3C with fixed amplitudes, and the CABS singles
   !!
   !! The first-order pair function gains a term `Q12 f12 |ij>`, where
   !! `f12 = -exp(-zeta r12)/zeta` and `Q12` projects out what the orbital
   !! basis already holds. The amplitudes are the ones the s- and p-wave cusp
   !! conditions fix, 1/2 for a singlet pair and 1/4 for a triplet, so nothing
   !! is solved for: each occupied pair contributes
   !!
   !!     E_ij = 2 t V_ij + t^2 B_ij
   !!
   !! For MP2, V and B include the coupling to the conventional doubles. For
   !! coupled cluster there are two ways. The perturbative (2)_F12-bar is
   !! evaluated once from converged amplitudes: V gains what they turn `|ij>`
   !! into, and nothing feeds back into them. F12a, F12b and (F12*) put the
   !! geminals in the amplitude equations, and what is built here is what
   !! `rcc_f12_t` adds to those.
   !! Kedzuch, Milko and Noga, Int. J. Quantum Chem. 105, 929 (2005); Werner,
   !! Adler and Manby, J. Chem. Phys. 126, 164102 (2007); Ten-no, J. Chem.
   !! Phys. 121, 117 (2004) for the fixed amplitudes. For coupled cluster,
   !! Torheyden and Valeev, Phys. Chem. Chem. Phys. 10, 3410 (2008); the
   !! equations are those of Kumar, Neese and Valeev, J. Chem. Phys. 153,
   !! 094105 (2020), arXiv:2008.03237, without its pair natural orbitals.
   !!
   !! Resolutions of the identity run over the union of the orbital basis and
   !! a complementary one (CABS). Every two-electron integral is density
   !! fitted with the robust formula, so its error is quadratic in the fitting
   !! error; the Coulomb and exchange matrices are not fitted at all.
   !!
   !! Fixed amplitudes need only the `ij,ij` and `ij,ji` elements of the
   !! intermediates, and both come from the one matrix `<ij|f12|PQ>`. So the
   !! work is per pair, and nothing with four indices is stored.
   use pic_types, only: dp
   use pic_blas_interfaces, only: pic_gemm, pic_dgemm_x, pic_trsm
   use pic_lapack_interfaces, only: pic_syevd
   use pic_logger, only: logger => global_logger
   use mqc_timing, only: timing_report_t
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_czt_integrals, only: czt_molecule_t, fit_metric_factor
   use mqc_czt_direct, only: schwarz_bounds, build_fock_direct, direct_stats_t
   use mqc_czt_rcc_f12, only: rcc_f12_t, f12_variant_label, F12_PERTURBATIVE, F12_A, F12_B, F12_STAR
   use mqc_czt_f12_integrals, only: check_f12_basis, merge_czt_molecules, &
                                    f12_three_centre_half, f12_two_centre, &
                                    KERNEL_SLATER, KERNEL_YUKAWA
   implicit none
   private

   public :: run_czt_ri_f12
   public :: f12_result_t
   public :: f12_reference_t

   real(dp), parameter :: CABS_THRESHOLD = 1.0e-8_dp
      !! Eigenvalue of the projected overlap below which a complementary
      !! direction counts as already held by the orbital basis
   real(dp), parameter :: T_SINGLET = 0.5_dp    !! s-wave cusp amplitude
   real(dp), parameter :: T_TRIPLET = 0.25_dp   !! p-wave cusp amplitude
   real(dp), parameter :: DIRECT_AMPLITUDE = 0.5_dp*(T_SINGLET + T_TRIPLET)
   real(dp), parameter :: EXCHANGE_AMPLITUDE = 0.5_dp*(T_SINGLET - T_TRIPLET)
      !! The same two for `ij` and `ji` in place of singlet and triplet pairs

   type :: f12_reference_t
      !! The closed-shell reference the correction is built on
      integer :: n_occ = 0
      integer :: n_frozen = 0                      !! Of those, left uncorrelated
      real(dp), allocatable :: coeff(:, :)         !! (nao, n_mo)
      real(dp), allocatable :: orbital_energies(:)  !! (n_mo), hartree
   end type f12_reference_t

   type :: f12_result_t
      !! What the explicit correlation adds, hartree
      real(dp) :: singlet = 0.0_dp        !! F12 correction from singlet pairs
      real(dp) :: triplet = 0.0_dp        !! F12 correction from triplet pairs
      real(dp) :: correction = 0.0_dp     !! Their sum
      real(dp) :: cabs_singles = 0.0_dp
         !! Second-order basis-set correction to the Hartree-Fock energy, from
         !! single excitations into the complementary space
      integer :: n_cabs = 0               !! Complementary orbitals kept
   end type f12_result_t

   integer, parameter :: LADDER_BLOCK = 16
      !! Virtual orbitals contracted at a time in `add_doubles`, which holds a
      !! scratch array of this many three-index slices per thread

   type :: union_t
      !! The orbital spaces, as ranges of one orthonormal union basis:
      !! occupied, virtual, then complementary
      integer :: n_frozen = 0
      integer :: n_occ = 0                      !! Frozen ones included
      integer :: n_mo = 0                       !! Occupied and virtual
      integer :: n_all = 0
      real(dp), allocatable :: coeff(:, :)      !! (union functions, n_all)
      real(dp), allocatable :: fock(:, :)       !! (n_all, n_all)
      real(dp), allocatable :: exchange(:, :)   !! (n_all, n_all), positive
      real(dp), allocatable :: h_coulomb(:, :)  !! (n_all, n_all), h + J
   end type union_t

   type :: fitted_t
      !! The three-index quantities the pair loop contracts
      real(dp), allocatable :: b(:, :, :)
         !! (n_all, naux, n_act) Coulomb, with half the inverse metric folded in
      real(dp), allocatable :: d(:, :, :)
         !! (n_all, naux, n_act) Coulomb fitting coefficients of `(P i|`
      real(dp), allocatable :: g(:, :, :)
         !! (n_all, naux, n_act) `(P i|f12|A)` less half its fitted part, so
         !! that `d g^T + g d^T` is the robust fit
      ! Elements over active occupied pairs only, (n_act, n_act), as (ii|jj)
      ! and (ij|ij).
      real(dp), allocatable :: fg_direct(:, :), fg_exchange(:, :)  !! f12/r12
      real(dp), allocatable :: f2_direct(:, :), f2_exchange(:, :)  !! f12**2
      real(dp), allocatable :: q_direct(:, :), q_exchange(:, :)
         !! `f12**2` with `h + J` acting on one of the orbitals, summed over
         !! which
      real(dp), allocatable :: d_pair(:, :, :), g_pair(:, :, :)
         !! (naux, n_act, n_act) the two halves of the robust f12/r12
      ! For coupled cluster only.
      real(dp), allocatable :: b_vir(:, :, :)
         !! (n_all, naux, n_vir) as `b`, for the virtual orbitals
      real(dp), allocatable :: b_dressed(:, :, :)
         !! (n_all, naux, n_act) as `b`, for `sum_a t1(i, a) |a>`
      real(dp), allocatable :: d_ov(:, :, :), g_ov(:, :, :)
         !! (naux, n_vir, n_act) the two halves of the robust f12/r12
   end type fitted_t

contains

   subroutine run_czt_ri_f12(mol, cabs, aux, reference, zeta, result, error, t1, t2, dressing)
      !! The F12 correction to a closed-shell energy, and the CABS singles
      !!
      !! To RI-MP2, or to RI-CCSD when its amplitudes are given. Both or
      !! neither, over the orbitals left after the frozen ones.
      !!
      !! With `dressing` it comes before the coupled cluster instead: that is
      !! filled in for its `variant`, and the correction is only the part that
      !! no amplitude enters. `run_czt_rccsd` returns the rest.
      type(czt_molecule_t), intent(in) :: mol
      type(czt_molecule_t), intent(in) :: cabs   !! Complementary basis, same atoms
      type(czt_molecule_t), intent(in) :: aux    !! Fitting basis, same atoms
      type(f12_reference_t), intent(in) :: reference
      real(dp), intent(in) :: zeta               !! Geminal exponent, 1/Bohr
      type(f12_result_t), intent(out) :: result
      type(error_t), intent(inout) :: error
      real(dp), intent(in), optional :: t1(:, :)         !! (n_act, n_vir)
      real(dp), intent(in), optional :: t2(:, :, :, :)   !! (n_act, n_act, n_vir, n_vir)
      type(rcc_f12_t), intent(inout), optional :: dressing

      type(czt_molecule_t) :: both
      type(union_t) :: space
      type(fitted_t) :: fit
      type(timing_report_t) :: clk
      character(len=160) :: line

      space%n_occ = reference%n_occ
      space%n_mo = size(reference%coeff, 2)
      space%n_frozen = reference%n_frozen
      if (space%n_frozen < 0 .or. space%n_frozen >= space%n_occ) then
         call error%set(ERROR_VALIDATION, "F12: the frozen core must leave at "// &
                        "least one occupied orbital to correlate")
         return
      end if
      if (.not. zeta > 0.0_dp) then
         call error%set(ERROR_VALIDATION, "F12: the geminal exponent must be positive")
         return
      end if

      if (present(t1) .neqv. present(t2)) then
         call error%set(ERROR_VALIDATION, "F12: singles and doubles amplitudes go together")
         return
      end if
      if (present(dressing)) then
         if (present(t1) .or. .not. any(dressing%variant == [F12_A, F12_B, F12_STAR])) then
            call error%set(ERROR_VALIDATION, "F12: only F12a, F12b and (F12*) enter the "// &
                           "amplitude equations, and before there are amplitudes")
            return
         end if
      end if

      call merge_czt_molecules(mol, cabs, both)
      call check_f12_basis(both, mol%nbas, aux, zeta, error)
      if (error%has_error()) return

      call clk%start()
      call clk%begin("complementary space")
      call build_union_space(both, mol%nao, reference%coeff, space, error)
      if (error%has_error()) return
      result%n_cabs = space%n_all - space%n_mo
      call clk%lap()

      call clk%begin("Fock matrix (union)")
      call build_union_fock(both, mol%nao, reference%coeff, space, error)
      if (error%has_error()) return
      call clk%lap()

      call clk%begin("CABS singles")
      call cabs_singles(space, reference%orbital_energies, result%cabs_singles, error)
      if (error%has_error()) return
      call clk%lap()

      write (line, "(a,i0,a,i0,a,i0,a,f6.3)") "    F12: ", space%n_mo, " orbitals, ", &
         result%n_cabs, " complementary, ", aux%nao, " fitting functions, exponent ", zeta
      call logger%verbose(trim(line))
      if (present(dressing)) then
         call logger%verbose("    F12: "//f12_variant_label(dressing%variant))
      else if (present(t2)) then
         call logger%verbose("    F12: "//f12_variant_label(F12_PERTURBATIVE))
      end if

      call build_fitted(both, mol%nbas, aux, zeta, space, fit, clk, error, present(dressing), t1)
      if (error%has_error()) return

      call clk%begin("pair intermediates")
      call pair_energies(space, fit, reference%orbital_energies, zeta,.not. present(dressing), &
                         result%singlet, result%triplet, t2)
      result%correction = result%singlet + result%triplet
      call clk%lap()
      if (present(dressing)) then
         call clk%begin("amplitude equations")
         call build_dressing(space, fit, dressing)
         call clk%lap()
      end if
      call clk%finish()
      call clk%report("F12 correction")
      call both%destroy()
   end subroutine run_czt_ri_f12

   subroutine build_union_space(both, n_ao, coeff, space, error)
      !! The orbitals, then an orthonormal basis for what the CABS adds to them
      !!
      !! The complementary functions are projected against the orbitals before
      !! they are orthogonalised, so the orbitals span exactly what the SCF's
      !! basis spans and only the complement loses near-dependent directions.
      type(czt_molecule_t), intent(in) :: both
      integer, intent(in) :: n_ao                !! Leading functions of the orbital basis
      real(dp), intent(in) :: coeff(:, :)
      type(union_t), intent(inout) :: space
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: s(:, :), overlap(:, :), projected(:, :), values(:)
      real(dp), allocatable :: kept(:, :), on_orbitals(:, :), complement(:, :)
      integer :: n_ri, n_kept, first, i, info

      n_ri = both%nao - n_ao
      call both%overlap(s)
      allocate (overlap(space%n_mo, n_ri), values(n_ri))
      call pic_gemm(coeff, s(:n_ao, n_ao + 1:), overlap, transa="T")
      projected = s(n_ao + 1:, n_ao + 1:)
      call pic_gemm(overlap, overlap, projected, transa="T", alpha=-1.0_dp, beta=1.0_dp)
      call pic_syevd(projected, values, jobz="V", uplo="U", info=info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "F12: the complementary overlap would not "// &
                        "diagonalise")
         return
      end if
      n_kept = count(values > CABS_THRESHOLD)
      if (n_kept == 0) then
         call error%set(ERROR_VALIDATION, "F12: the complementary basis adds nothing "// &
                        "to the orbital basis")
         return
      end if

      ! Ascending, so the ones to keep are the last.
      first = n_ri - n_kept
      allocate (kept(n_ri, n_kept), on_orbitals(space%n_mo, n_kept), complement(n_ao, n_kept))
      do i = 1, n_kept
         kept(:, i) = projected(:, first + i)/sqrt(values(first + i))
      end do
      call pic_gemm(overlap, kept, on_orbitals)
      call pic_gemm(coeff, on_orbitals, complement)

      space%n_all = space%n_mo + n_kept
      allocate (space%coeff(both%nao, space%n_all), source=0.0_dp)
      space%coeff(:n_ao, :space%n_mo) = coeff
      space%coeff(:n_ao, space%n_mo + 1:) = -complement
      space%coeff(n_ao + 1:, space%n_mo + 1:) = kept
   end subroutine build_union_space

   subroutine build_union_fock(both, n_ao, coeff, space, error)
      !! F, K and h + J over the union, from the occupied orbitals' density
      type(czt_molecule_t), intent(in) :: both
      integer, intent(in) :: n_ao
      real(dp), intent(in) :: coeff(:, :)
      type(union_t), intent(inout) :: space
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: density(:, :), occupied(:, :), bounds(:, :)
      real(dp), allocatable :: h(:, :), zero(:, :), matrix(:, :), small(:, :)
      type(direct_stats_t) :: stats

      occupied = coeff(:, :space%n_occ)
      allocate (small(n_ao, n_ao), density(both%nao, both%nao))
      call pic_gemm(occupied, occupied, small, transb="T", alpha=2.0_dp)
      density = 0.0_dp
      density(:n_ao, :n_ao) = small
      call schwarz_bounds(both, bounds, error)
      if (error%has_error()) return
      call both%core_hamiltonian(h)

      allocate (matrix(both%nao, both%nao))
      call build_fock_direct(both, h, density, bounds, matrix, stats, error, k_scale=0.0_dp)
      if (error%has_error()) return
      call to_orbitals(matrix, space%coeff, space%h_coulomb)

      ! `F = H + J - K/2` for a density that counts both spins, so with
      ! neither H nor J what comes back is minus the exchange matrix.
      allocate (zero(both%nao, both%nao), source=0.0_dp)
      call build_fock_direct(both, zero, density, bounds, matrix, stats, error, j_scale=0.0_dp)
      if (error%has_error()) return
      matrix = -matrix
      call to_orbitals(matrix, space%coeff, space%exchange)
      space%fock = space%h_coulomb - space%exchange
   end subroutine build_union_fock

   subroutine to_orbitals(matrix, coeff, transformed)
      !! C^T M C, symmetrised
      real(dp), intent(in) :: matrix(:, :), coeff(:, :)
      real(dp), allocatable, intent(out) :: transformed(:, :)

      real(dp), allocatable :: half(:, :)

      allocate (half(size(coeff, 1), size(coeff, 2)), transformed(size(coeff, 2), size(coeff, 2)))
      call pic_gemm(matrix, coeff, half)
      call pic_gemm(coeff, half, transformed, transa="T")
      transformed = 0.5_dp*(transformed + transpose(transformed))
   end subroutine to_orbitals

   subroutine cabs_singles(space, orbital_energies, energy, error)
      !! Second-order singles from every occupied orbital into the virtual and
      !! complementary space together
      !!
      !! Frozen orbitals are included: this corrects the Hartree-Fock energy,
      !! which froze nothing.
      type(union_t), intent(in) :: space
      real(dp), intent(in) :: orbital_energies(:)
      real(dp), intent(out) :: energy
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: vectors(:, :), values(:), coupling(:, :)
      integer :: i, a, n_v, info

      energy = 0.0_dp
      n_v = space%n_all - space%n_occ
      vectors = space%fock(space%n_occ + 1:, space%n_occ + 1:)
      allocate (values(n_v), coupling(space%n_occ, n_v))
      call pic_syevd(vectors, values, jobz="V", uplo="U", info=info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "F12: the complementary Fock matrix would "// &
                        "not diagonalise")
         return
      end if
      call pic_gemm(space%fock(:space%n_occ, space%n_occ + 1:), vectors, coupling)
      do a = 1, n_v
         do i = 1, space%n_occ
            energy = energy + 2.0_dp*coupling(i, a)**2/(orbital_energies(i) - values(a))
         end do
      end do
   end subroutine cabs_singles

   subroutine build_fitted(both, n_orbital_shells, aux, zeta, space, fit, clk, error, iterative, t1)
      !! Every fitted integral the pair loop needs
      type(czt_molecule_t), intent(in) :: both, aux
      integer, intent(in) :: n_orbital_shells
      real(dp), intent(in) :: zeta
      type(union_t), intent(in) :: space
      type(fitted_t), intent(out) :: fit
      type(timing_report_t), intent(inout) :: clk
      type(error_t), intent(inout) :: error
      logical, intent(in) :: iterative
         !! Build what the coupled cluster equations need
      real(dp), intent(in), optional :: t1(:, :)
         !! (n_act, n_vir). Present, the perturbative correction's are built.

      real(dp), allocatable :: metric(:, :), factor(:, :), half(:, :, :)
      real(dp), allocatable :: c_act(:, :), h_act(:, :), c_vir(:, :), dressed(:, :)
      real(dp), allocatable :: direct(:, :), exchange(:, :), coulomb(:, :)
      real(dp), allocatable :: d_pair(:, :, :), d_h(:, :, :), g_pair(:, :, :), g_h(:, :, :)
      real(dp), allocatable :: d_t(:, :, :)
      integer :: n_act, n_aux, n_all, n_ao, n_vir, i
      logical :: cholesky, coupled

      n_act = space%n_occ - space%n_frozen
      n_aux = aux%nao
      n_all = space%n_all
      n_ao = both%shell_offset(n_orbital_shells + 1)
      c_act = space%coeff(:n_ao, space%n_frozen + 1:space%n_occ)
      h_act = space%h_coulomb(:, space%n_frozen + 1:space%n_occ)

      call clk%begin("Coulomb 3-index + fit")
      call f12_two_centre(aux, KERNEL_YUKAWA, 0.0_dp, metric)
      call f12_three_centre_half(both, aux, KERNEL_YUKAWA, 0.0_dp, both%nbas, &
                                 n_orbital_shells, c_act, metric, half)
      coupled = iterative .or. present(t1)
      if (coupled) coulomb = metric
      call fit_metric_factor(metric, factor, cholesky, error)
      if (error%has_error()) return
      call bra_to_orbitals(half, space%coeff, fit%b)
      allocate (fit%d(n_all, n_aux, n_act))
      !$omp parallel do default(none) shared(fit, factor, cholesky, n_act) private(i) schedule(static)
      do i = 1, n_act
         call apply_metric(factor, cholesky, .false., fit%b(:, :, i))
         fit%d(:, :, i) = fit%b(:, :, i)
         call apply_metric(factor, cholesky, .true., fit%d(:, :, i))
      end do
      !$omp end parallel do
      n_vir = space%n_mo - space%n_occ
      if (coupled) then
         c_vir = space%coeff(:n_ao, space%n_occ + 1:space%n_mo)
         call f12_three_centre_half(both, aux, KERNEL_YUKAWA, 0.0_dp, both%nbas, &
                                    n_orbital_shells, c_vir, coulomb, half)
         call bra_to_orbitals(half, space%coeff, fit%b_vir)
         !$omp parallel do default(none) shared(fit, factor, cholesky, n_vir) private(i) schedule(static)
         do i = 1, n_vir
            call apply_metric(factor, cholesky, .false., fit%b_vir(:, :, i))
         end do
         !$omp end parallel do
      end if
      if (present(t1)) then
         dressed = transpose(t1)
         allocate (fit%b_dressed(n_all, n_aux, n_act))
         call pic_dgemm_x("N", "N", n_all*n_aux, n_act, n_vir, 1.0_dp, fit%b_vir, n_all*n_aux, &
                          dressed, n_vir, 0.0_dp, fit%b_dressed, n_all*n_aux)
      end if
      call clk%lap()

      ! The coefficients of the (ij| densities, and of those with h + J acting
      ! on the second orbital.
      call contract_bra(fit%d, h_act, d_h)
      allocate (d_pair(n_aux, n_act, n_act))
      do i = 1, n_act
         d_pair(:, :, i) = transpose(fit%d(space%n_frozen + 1:space%n_occ, :, i))
      end do

      call clk%begin("geminal 3-index")
      call f12_two_centre(aux, KERNEL_SLATER, zeta, metric)
      call f12_three_centre_half(both, aux, KERNEL_SLATER, zeta, both%nbas, &
                                 n_orbital_shells, c_act, metric, half)
      call bra_to_orbitals(half, space%coeff, fit%g)
      !$omp parallel do default(none) shared(fit, metric, zeta, n_act) private(i) schedule(static)
      do i = 1, n_act
         call pic_gemm(fit%d(:, :, i), metric, fit%g(:, :, i), alpha=0.5_dp/zeta, beta=-1.0_dp/zeta)
      end do
      !$omp end parallel do
      call clk%lap()

      ! f12/r12 = -exp(-zeta r12)/(zeta r12)
      call clk%begin("geminal/r12 3-index")
      call f12_two_centre(aux, KERNEL_YUKAWA, zeta, metric)
      call f12_three_centre_half(both, aux, KERNEL_YUKAWA, zeta, n_orbital_shells, &
                                 n_orbital_shells, c_act, metric, half)
      call contract_bra(half, c_act, g_pair)
      call robust(g_pair, d_pair, metric, -1.0_dp/zeta)
      call pair_elements(d_pair, g_pair, fit%fg_direct, fit%fg_exchange)
      if (coupled) then
         call contract_bra(half, c_vir, fit%g_ov)
         allocate (fit%d_ov(n_aux, n_vir, n_act))
         do i = 1, n_act
            fit%d_ov(:, :, i) = transpose(fit%d(space%n_occ + 1:space%n_mo, :, i))
         end do
         call robust(fit%g_ov, fit%d_ov, metric, -1.0_dp/zeta)
      end if
      if (iterative) then
         fit%d_pair = d_pair
         fit%g_pair = g_pair
      end if
      if (present(t1)) then
         ! The singles: one orbital of the pair replaced by its dressed self.
         allocate (g_h(n_aux, n_act, n_act), d_t(n_aux, n_act, n_act))
         do i = 1, n_act
            call pic_gemm(fit%d_ov(:, :, i), dressed, d_t(:, :, i))
            call pic_gemm(fit%g_ov(:, :, i), dressed, g_h(:, :, i))
         end do
         call acted_elements(d_pair, g_pair, d_t, g_h, direct, exchange)
         fit%fg_direct = fit%fg_direct + direct
         fit%fg_exchange = fit%fg_exchange + exchange
      end if
      call clk%lap()

      ! f12**2 = exp(-2 zeta r12)/zeta**2
      call clk%begin("geminal**2 3-index")
      call f12_two_centre(aux, KERNEL_SLATER, 2.0_dp*zeta, metric)
      call f12_three_centre_half(both, aux, KERNEL_SLATER, 2.0_dp*zeta, both%nbas, &
                                 n_orbital_shells, c_act, metric, half)
      call contract_bra(half(:n_ao, :, :), c_act, g_pair)
      call robust(g_pair, d_pair, metric, 1.0_dp/zeta**2)
      call pair_elements(d_pair, g_pair, fit%f2_direct, fit%f2_exchange)
      deallocate (c_act)
      allocate (c_act(both%nao, n_act))
      call pic_gemm(space%coeff, h_act, c_act)
      call contract_bra(half, c_act, g_h)
      call robust(g_h, d_h, metric, 1.0_dp/zeta**2)
      call acted_elements(d_pair, g_pair, d_h, g_h, fit%q_direct, fit%q_exchange)
      call clk%lap()
   end subroutine build_fitted

   subroutine bra_to_orbitals(half, coeff, transformed)
      !! The bra of `(mu i|A)` onto the union orbitals; `half` is released
      real(dp), allocatable, intent(inout) :: half(:, :, :)
      real(dp), intent(in) :: coeff(:, :)
      real(dp), allocatable, intent(out) :: transformed(:, :, :)

      integer :: i

      allocate (transformed(size(coeff, 2), size(half, 2), size(half, 3)))
      !$omp parallel do default(none) shared(half, coeff, transformed) private(i) schedule(static)
      do i = 1, size(half, 3)
         call pic_gemm(coeff, half(:, :, i), transformed(:, :, i), transa="T")
      end do
      !$omp end parallel do
      deallocate (half)
   end subroutine bra_to_orbitals

   subroutine contract_bra(three, vectors, contracted)
      !! `sum_P three(P, A, i) v(P, j)`, as (A, j, i)
      real(dp), intent(in) :: three(:, :, :), vectors(:, :)
      real(dp), allocatable, intent(out) :: contracted(:, :, :)

      integer :: i

      allocate (contracted(size(three, 2), size(vectors, 2), size(three, 3)))
      !$omp parallel do default(none) shared(three, vectors, contracted) private(i) schedule(static)
      do i = 1, size(three, 3)
         call pic_gemm(three(:, :, i), vectors, contracted(:, :, i), transa="T")
      end do
      !$omp end parallel do
   end subroutine contract_bra

   subroutine apply_metric(factor, cholesky, transposed, block)
      !! Multiply the auxiliary index by one half of the inverse metric
      !!
      !! `transposed` false gives the first half and true the second, so the two
      !! in turn are the whole inverse.
      real(dp), intent(in) :: factor(:, :)
      logical, intent(in) :: cholesky, transposed
      real(dp), intent(inout) :: block(:, :)     !! (:, naux)

      real(dp), allocatable :: copy(:, :)

      if (.not. cholesky) then
         copy = block
         call pic_gemm(copy, factor, block)
      else if (transposed) then
         call pic_trsm(factor, block, side="R", uplo="U", transa="T")
      else
         call pic_trsm(factor, block, side="R", uplo="U")
      end if
   end subroutine apply_metric

   subroutine robust(g, d, metric, scale)
      !! `g <- scale (g - 1/2 J d)`, so that `d.g' + g.d'` is the robust fit
      real(dp), intent(inout) :: g(:, :, :)      !! (naux, :, :)
      real(dp), intent(in) :: d(:, :, :), metric(:, :)
      real(dp), intent(in) :: scale

      integer :: i

      do i = 1, size(g, 3)
         call pic_gemm(metric, d(:, :, i), g(:, :, i), alpha=-0.5_dp*scale, beta=scale)
      end do
   end subroutine robust

   subroutine pair_elements(d, g, direct, exchange)
      !! `(ii|jj)` and `(ij|ij)` of a robustly fitted kernel
      real(dp), intent(in) :: d(:, :, :), g(:, :, :)   !! (naux, n_act, n_act)
      real(dp), allocatable, intent(out) :: direct(:, :), exchange(:, :)

      integer :: i, j, n

      n = size(d, 3)
      allocate (direct(n, n), exchange(n, n))
      do j = 1, n
         do i = 1, n
            direct(i, j) = dot_product(d(:, i, i), g(:, j, j)) + dot_product(g(:, i, i), d(:, j, j))
            exchange(i, j) = 2.0_dp*dot_product(d(:, i, j), g(:, i, j))
         end do
      end do
   end subroutine pair_elements

   subroutine acted_elements(d, g, d_h, g_h, direct, exchange)
      !! A kernel with an operator on one orbital, summed over the two it can act on
      !!
      !! `h + J` for `f12**2`, the singles amplitudes for `f12/r12`. With `j'`
      !! for the operator applied to `j`: `(ii'|jj) + (jj'|ii)` and
      !! `(ij'|ij) + (ji'|ij)`.
      real(dp), intent(in) :: d(:, :, :), g(:, :, :)       !! (naux, n_act, n_act)
      real(dp), intent(in) :: d_h(:, :, :), g_h(:, :, :)
         !! (naux, j, i) of the density `i j'`
      real(dp), allocatable, intent(out) :: direct(:, :), exchange(:, :)

      integer :: i, j, n

      n = size(d, 3)
      allocate (direct(n, n), exchange(n, n))
      do j = 1, n
         do i = 1, n
            direct(i, j) = dot_product(d_h(:, i, i), g(:, j, j)) + dot_product(g_h(:, i, i), d(:, j, j)) &
                           + dot_product(d_h(:, j, j), g(:, i, i)) + dot_product(g_h(:, j, j), d(:, i, i))
            exchange(i, j) = dot_product(d_h(:, j, i), g(:, j, i)) + dot_product(g_h(:, j, i), d(:, j, i)) &
                             + dot_product(d_h(:, i, j), g(:, j, i)) + dot_product(g_h(:, i, j), d(:, j, i))
         end do
      end do
   end subroutine acted_elements

   subroutine pair_energies(space, fit, orbital_energies, zeta, first_order, singlet, triplet, t2)
      !! The F12 correction, one occupied pair at a time
      type(union_t), intent(in) :: space
      type(fitted_t), intent(in) :: fit
      real(dp), intent(in) :: orbital_energies(:)
      real(dp), intent(in) :: zeta
      logical, intent(in) :: first_order
         !! Couple to the doubles of MP2 when there are no others. False leaves
         !! the coupling out, for amplitudes that will carry it themselves.
      real(dp), intent(out) :: singlet, triplet
      real(dp), intent(in), optional :: t2(:, :, :, :)
         !! (n_act, n_act, n_vir, n_vir). Present, the correction is that of
         !! coupled cluster.

      real(dp), allocatable :: f(:, :), ft(:, :), r(:, :), y(:, :), z(:, :), c(:, :)
      real(dp), allocatable :: t(:, :), ladder(:, :, :)
      logical :: coupled
      real(dp), allocatable :: w_occ(:, :), w_vir(:, :)
      real(dp) :: v(2), x(2), b(2)
      real(dp) :: pair_energy, sv, sb, inverse
      integer :: n_act, n_all, n_mo, n_occ, n_vir, n_cabs, n_aux
      integer :: i, j, a, bb, ij

      n_act = size(fit%d, 3)
      n_all = space%n_all
      n_mo = space%n_mo
      n_occ = space%n_occ
      n_vir = n_mo - n_occ
      n_cabs = n_all - n_mo
      n_aux = size(fit%d, 2)

      ! The one-particle operators of the terms of B whose spectator is
      ! complementary, and whose spectator is virtual, each with its weight.
      w_occ = -2.0_dp*space%fock(:n_occ, :)
      w_occ(:, :n_occ) = w_occ(:, :n_occ) + space%fock(:n_occ, :n_occ)
      w_vir = -2.0_dp*space%fock(:, :n_mo)
      w_vir(:n_mo, :) = -space%fock(:n_mo, :n_mo)

      coupled = present(t2)
      singlet = 0.0_dp
      triplet = 0.0_dp
      !$omp parallel default(none) &
      !$omp    shared(space, fit, orbital_energies, zeta, w_occ, w_vir, n_act, n_all, n_mo, &
      !$omp           n_occ, n_vir, n_cabs, n_aux, coupled, first_order, t2) &
      !$omp    private(ij, i, j, a, bb, f, ft, r, y, z, c, v, x, b, pair_energy, sv, sb, inverse, t, &
      !$omp            ladder) &
      !$omp    reduction(+:singlet, triplet)
      allocate (f(n_all, n_all), ft(n_all, n_all), r(n_all, n_all), y(n_all, n_all), &
                z(n_all, n_all), c(n_vir, n_vir))
      if (coupled) allocate (ladder(n_all, n_aux, LADDER_BLOCK))
      !$omp do schedule(dynamic)
      do ij = 1, n_act*(n_act + 1)/2
         i = int(0.5_dp*(1.0_dp + sqrt(8.0_dp*real(ij, dp) - 7.0_dp)))
         j = ij - i*(i - 1)/2

         ! f(P,Q) = <ij|f12|PQ> = (iP|f12|jQ)
         call pic_gemm(fit%d(:, :, i), fit%g(:, :, j), f, transb="T")
         call pic_gemm(fit%g(:, :, i), fit%d(:, :, j), f, transb="T", beta=1.0_dp)
         ft = transpose(f)
         ! r(P,Q) = <ij|1/r12|PQ>, over the blocks the projector reaches
         call pic_dgemm_x("N", "T", n_all, n_mo, n_aux, 1.0_dp, fit%b(:, :, i), n_all, &
                          fit%b(:, :, j), n_all, 0.0_dp, r, n_all)
         call pic_dgemm_x("N", "T", n_occ, n_cabs, n_aux, 1.0_dp, fit%b(1, 1, i), n_all, &
                          fit%b(n_mo + 1, 1, j), n_all, 0.0_dp, r(1, n_mo + 1), n_all)
         if (coupled) then
            t = t2(i, j, :, :)
            call add_singles(fit, i, j, n_occ, n_mo, r)
            call add_doubles(fit, t, n_occ, n_mo, r, ladder)
         end if

         ! Element 1 is `ij,ij` and element 2 `ij,ji`, here and below.
         v = [fit%fg_direct(i, j) - projected(f, r, n_occ, n_mo), &
              fit%fg_exchange(i, j) - projected(ft, r, n_occ, n_mo)]
         x = [fit%f2_direct(i, j) - projected(f, f, n_occ, n_mo), &
              fit%f2_exchange(i, j) - projected(ft, f, n_occ, n_mo)]

         ! The double commutator is zeta**2 f12**2.
         b = [zeta**2*fit%f2_direct(i, j) + fit%q_direct(i, j), &
              zeta**2*fit%f2_exchange(i, j) + fit%q_exchange(i, j)]
         call pic_gemm(space%exchange, f, y)
         call pic_gemm(space%exchange, ft, z)
         b = b - spectator(f, ft, y, z, 1, n_all, 1, n_all)
         call pic_dgemm_x("N", "N", n_all, n_occ, n_all, 1.0_dp, space%fock, n_all, f, n_all, &
                          0.0_dp, y, n_all)
         call pic_dgemm_x("N", "N", n_all, n_occ, n_all, 1.0_dp, space%fock, n_all, ft, n_all, &
                          0.0_dp, z, n_all)
         b = b - spectator(f, ft, y, z, 1, n_all, 1, n_occ)
         call pic_dgemm_x("N", "N", n_occ, n_cabs, n_all, 1.0_dp, w_occ, n_occ, f(1, n_mo + 1), &
                          n_all, 0.0_dp, y(1, n_mo + 1), n_all)
         call pic_dgemm_x("N", "N", n_occ, n_cabs, n_all, 1.0_dp, w_occ, n_occ, ft(1, n_mo + 1), &
                          n_all, 0.0_dp, z(1, n_mo + 1), n_all)
         b = b + spectator(f, ft, y, z, 1, n_occ, n_mo + 1, n_all)
         call pic_dgemm_x("N", "N", n_all, n_vir, n_mo, 1.0_dp, w_vir, n_all, f(1, n_occ + 1), &
                          n_all, 0.0_dp, y(1, n_occ + 1), n_all)
         call pic_dgemm_x("N", "N", n_all, n_vir, n_mo, 1.0_dp, w_vir, n_all, ft(1, n_occ + 1), &
                          n_all, 0.0_dp, z(1, n_occ + 1), n_all)
         b = b + spectator(f, ft, y, z, 1, n_all, n_occ + 1, n_mo)

         ! The coupling to the conventional doubles: through the
         ! complementary part of the Fock matrix, on either electron.
         call pic_dgemm_x("T", "N", n_vir, n_vir, n_cabs, 1.0_dp, ft(n_mo + 1, n_occ + 1), n_all, &
                          space%fock(n_mo + 1, n_occ + 1), n_all, 0.0_dp, c, n_vir)
         call pic_dgemm_x("T", "N", n_vir, n_vir, n_cabs, 1.0_dp, space%fock(n_mo + 1, n_occ + 1), &
                          n_all, f(n_mo + 1, n_occ + 1), n_all, 1.0_dp, c, n_vir)
         b = b - (orbital_energies(space%n_frozen + i) + orbital_energies(space%n_frozen + j))*x
         if (coupled) then
            ! `c` gains the doubles' own f12/r12 element, which they multiply
            ! the same way.
            call pic_gemm(fit%d_ov(:, :, i), fit%g_ov(:, :, j), c, transa="T", beta=1.0_dp)
            call pic_gemm(fit%g_ov(:, :, i), fit%d_ov(:, :, j), c, transa="T", beta=1.0_dp)
            do bb = 1, n_vir
               v(1) = v(1) + dot_product(t(:, bb), c(:, bb))
               v(2) = v(2) + dot_product(t(:, bb), c(bb, :))
            end do
         else if (first_order) then
            do bb = 1, n_vir
               do a = 1, n_vir
                  inverse = 1.0_dp/(orbital_energies(n_occ + a) + orbital_energies(n_occ + bb) &
                                    - orbital_energies(space%n_frozen + i) &
                                    - orbital_energies(space%n_frozen + j))
                  v(1) = v(1) - r(n_occ + a, n_occ + bb)*c(a, bb)*inverse
                  v(2) = v(2) - r(n_occ + a, n_occ + bb)*c(bb, a)*inverse
                  b(1) = b(1) - c(a, bb)*c(a, bb)*inverse
                  b(2) = b(2) - c(a, bb)*c(bb, a)*inverse
               end do
            end do
         end if

         sv = v(1) + v(2)
         sb = b(1) + b(2)
         pair_energy = 2.0_dp*T_SINGLET*sv + T_SINGLET**2*sb
         if (i == j) then
            singlet = singlet + 0.5_dp*pair_energy
         else
            singlet = singlet + pair_energy
            sv = v(1) - v(2)
            sb = b(1) - b(2)
            triplet = triplet + 3.0_dp*(2.0_dp*T_TRIPLET*sv + T_TRIPLET**2*sb)
         end if
      end do
      !$omp end do
      deallocate (f, ft, r, y, z, c)
      !$omp end parallel
   end subroutine pair_energies

   subroutine build_dressing(space, fit, dressing)
      !! Everything `rcc_f12_t` holds, for its `variant`
      type(union_t), intent(in) :: space
      type(fitted_t), intent(in) :: fit
      type(rcc_f12_t), intent(inout) :: dressing

      real(dp), allocatable :: b(:, :, :)              !! (n_all, naux, active) Coulomb
      real(dp), allocatable :: one_leg(:, :, :, :)
         !! (n_act, n_vir, n_act, n_cabs), as (i, a, k, x): the geminal amplitude
         !! that takes `ik` to `ax`
      real(dp), allocatable :: f(:, :), w(:, :), c(:, :), scratch(:, :, :)
      logical :: star
      integer :: n_act, n_all, n_aux, n_mo, n_occ, n_vir, n_cabs, n_active
      integer :: i, j, k, l, a, x, ij

      n_act = size(fit%d, 3)
      n_all = space%n_all
      n_aux = size(fit%d, 2)
      n_mo = space%n_mo
      n_occ = space%n_occ
      n_vir = n_mo - n_occ
      n_cabs = n_all - n_mo
      n_active = n_act + n_vir
      star = dressing%variant == F12_STAR

      allocate (b(n_all, n_aux, n_active))
      b(:, :, :n_act) = fit%b
      b(:, :, n_act + 1:) = fit%b_vir
      call dressing%destroy()
      allocate (dressing%coupling(n_act, n_act, n_vir, n_vir), &
                dressing%ladder_vv(n_act, n_act, n_vir, n_vir), &
                dressing%ladder_vo(n_act, n_act, n_vir, n_act), &
                dressing%ladder_oo(n_act, n_act, n_act, n_act))
      if (star) allocate (one_leg(n_act, n_vir, n_act, n_cabs))

      !$omp parallel default(none) &
      !$omp    shared(space, fit, dressing, b, one_leg, star, n_act, n_all, n_aux, n_mo, n_occ, &
      !$omp           n_vir, n_cabs, n_active) &
      !$omp    private(ij, i, j, k, a, x, f, w, c, scratch)
      allocate (f(n_all, n_all), w(n_active, n_active), c(n_vir, n_vir), &
                scratch(n_all, n_aux, LADDER_BLOCK))
      !$omp do schedule(dynamic)
      do ij = 1, n_act*(n_act + 1)/2
         i = int(0.5_dp*(1.0_dp + sqrt(8.0_dp*real(ij, dp) - 7.0_dp)))
         j = ij - i*(i - 1)/2
         call pic_gemm(fit%d(:, :, i), fit%g(:, :, j), f, transb="T")
         call pic_gemm(fit%g(:, :, i), fit%d(:, :, j), f, transb="T", beta=1.0_dp)

         call pair_ladder(space, fit, b, i, j, f, w, scratch)
         w = with_amplitudes(w)
         dressing%ladder_vv(i, j, :, :) = w(n_act + 1:, n_act + 1:)
         dressing%ladder_vv(j, i, :, :) = transpose(w(n_act + 1:, n_act + 1:))
         dressing%ladder_vo(j, i, :, :) = w(n_act + 1:, :n_act)
         dressing%ladder_vo(i, j, :, :) = transpose(w(:n_act, n_act + 1:))
         dressing%ladder_oo(i, j, :, :) = w(:n_act, :n_act)
         dressing%ladder_oo(j, i, :, :) = transpose(w(:n_act, :n_act))

         call pic_dgemm_x("N", "N", n_vir, n_vir, n_cabs, 1.0_dp, f(n_occ + 1, n_mo + 1), n_all, &
                          space%fock(n_mo + 1, n_occ + 1), n_all, 0.0_dp, c, n_vir)
         call pic_dgemm_x("T", "N", n_vir, n_vir, n_cabs, 1.0_dp, space%fock(n_mo + 1, n_occ + 1), &
                          n_all, f(n_mo + 1, n_occ + 1), n_all, 1.0_dp, c, n_vir)
         c = with_amplitudes(c)
         dressing%coupling(i, j, :, :) = c
         dressing%coupling(j, i, :, :) = transpose(c)

         if (.not. star) cycle
         do x = 1, n_cabs
            do a = 1, n_vir
               one_leg(i, a, j, x) = DIRECT_AMPLITUDE*f(n_occ + a, n_mo + x) &
                                     + EXCHANGE_AMPLITUDE*f(n_mo + x, n_occ + a)
               one_leg(j, a, i, x) = DIRECT_AMPLITUDE*f(n_mo + x, n_occ + a) &
                                     + EXCHANGE_AMPLITUDE*f(n_occ + a, n_mo + x)
            end do
         end do
      end do
      !$omp end do
      deallocate (f, w, c, scratch)
      !$omp end parallel

      ! L1.1. `<ak|..|ik>` is `<ka|..|ki>`.
      allocate (dressing%singles(n_act, n_vir), source=0.0_dp)
      do k = 1, n_act
         do a = 1, n_vir
            do i = 1, n_act
               dressing%singles(i, a) = dressing%singles(i, a) &
                                        + 2.0_dp*dressing%ladder_vo(k, i, a, k) &
                                        - dressing%ladder_vo(i, k, a, k)
            end do
         end do
      end do
      dressing%singles_energy = dressing%singles
      if (.not. star) then
         deallocate (dressing%ladder_oo)
         return
      end if

      allocate (dressing%hole(n_act, n_act), source=0.0_dp)
      do l = 1, n_act
         do k = 1, n_act
            do i = 1, n_act
               dressing%hole(i, k) = dressing%hole(i, k) + 2.0_dp*dressing%ladder_oo(i, l, k, l) &
                                     - dressing%ladder_oo(l, i, k, l)
            end do
         end do
      end do
      call add_one_leg(space, b, one_leg, dressing)
   end subroutine build_dressing

   pure function with_amplitudes(pair) result(contracted)
      !! `<pq|ij>` with the fixed geminal amplitudes contracted into `ij`
      real(dp), intent(in) :: pair(:, :)
      real(dp) :: contracted(size(pair, 1), size(pair, 2))

      contracted = DIRECT_AMPLITUDE*pair + EXCHANGE_AMPLITUDE*transpose(pair)
   end function with_amplitudes

   subroutine pair_ladder(space, fit, b, i, j, f, w, scratch)
      !! `<pq|1/r12 Q12 f12|ij>` over the active orbitals, for one pair
      type(union_t), intent(in) :: space
      type(fitted_t), intent(in) :: fit
      real(dp), intent(in) :: b(space%n_all, size(fit%d, 2), space%n_mo - space%n_frozen)
      integer, intent(in) :: i, j
      real(dp), intent(in) :: f(space%n_all, space%n_all)   !! `<ij|f12|PQ>`
      real(dp), intent(out) :: w(:, :)
      real(dp), intent(inout) :: scratch(space%n_all, size(fit%d, 2), LADDER_BLOCK)

      real(dp), allocatable :: d_i(:, :), g_i(:, :), d_j(:, :), g_j(:, :)
      integer :: n_all, n_aux, n_mo, n_occ, n_cabs, n_active, first, width, q, last

      n_all = space%n_all
      n_aux = size(fit%d, 2)
      n_mo = space%n_mo
      n_occ = space%n_occ
      n_cabs = n_all - n_mo
      n_active = size(b, 3)

      d_i = joined(fit%d_pair(:, :, i), fit%d_ov(:, :, i))
      g_i = joined(fit%g_pair(:, :, i), fit%g_ov(:, :, i))
      d_j = joined(fit%d_pair(:, :, j), fit%d_ov(:, :, j))
      g_j = joined(fit%g_pair(:, :, j), fit%g_ov(:, :, j))
      call pic_gemm(d_i, g_j, w, transa="T")
      call pic_gemm(g_i, d_j, w, transa="T", beta=1.0_dp)

      ! Less what the projector removes: `sum f(R, S) (pR|qS)` with both in the
      ! orbital basis, or one occupied and the other complementary.
      do first = 1, n_active, LADDER_BLOCK
         width = min(LADDER_BLOCK, n_active - first + 1)
         last = first + width - 1
         do q = first, last
            call pic_dgemm_x("N", "N", n_mo, n_aux, n_mo, 1.0_dp, f, n_all, b(1, 1, q), n_all, &
                             0.0_dp, scratch(1, 1, q - first + 1), n_all)
            call pic_dgemm_x("N", "N", n_occ, n_aux, n_cabs, 1.0_dp, f(1, n_mo + 1), n_all, &
                             b(n_mo + 1, 1, q), n_all, 1.0_dp, scratch(1, 1, q - first + 1), n_all)
            call pic_dgemm_x("N", "N", n_cabs, n_aux, n_occ, 1.0_dp, f(n_mo + 1, 1), n_all, &
                             b(1, 1, q), n_all, 0.0_dp, scratch(n_mo + 1, 1, q - first + 1), n_all)
         end do
         call pic_dgemm_x("T", "N", n_active, width, n_all*n_aux, -1.0_dp, b, n_all*n_aux, &
                          scratch, n_all*n_aux, 1.0_dp, w(:, first:last), n_active)
      end do
   end subroutine pair_ladder

   pure function joined(left, right) result(both)
      !! Two matrices side by side
      real(dp), intent(in) :: left(:, :), right(:, :)
      real(dp) :: both(size(left, 1), size(left, 2) + size(right, 2))

      both(:, :size(left, 2)) = left
      both(:, size(left, 2) + 1:) = right
   end function joined

   subroutine add_one_leg(space, b, one_leg, dressing)
      !! The terms of (F12*) in which one complementary orbital is contracted
      !!
      !! The ring terms of the doubles, L2.3, and L1.2 and L1.3 of the singles.
      !! They are those of CCSD with `one_leg` for the doubles amplitudes.
      type(union_t), intent(in) :: space
      real(dp), intent(in) :: b(:, :, :)              !! (n_all, naux, active) Coulomb
      real(dp), intent(in) :: one_leg(:, :, :, :)     !! (n_act, n_vir, n_act, n_cabs)
      type(rcc_f12_t), intent(inout) :: dressing

      real(dp), allocatable :: swapped(:, :, :, :), doubled(:, :, :, :)
      real(dp), allocatable :: direct(:, :, :, :), exchange(:, :, :, :), ring(:, :, :, :)
      real(dp), allocatable :: cross(:, :, :, :), left(:, :, :), right(:, :, :)
      real(dp), allocatable :: x_side(:, :, :), other(:, :, :), z(:, :, :), single(:, :)
      integer :: n_act, n_vir, n_cabs, n_mo, n_occ, n_aux, n_ov, n_ox, i, j, k, a, bb, x

      n_act = size(one_leg, 1)
      n_vir = size(one_leg, 2)
      n_cabs = size(one_leg, 4)
      n_mo = space%n_mo
      n_occ = space%n_occ
      n_aux = size(b, 2)
      n_ov = n_act*n_vir
      n_ox = n_act*n_cabs

      allocate (swapped(n_act, n_vir, n_act, n_cabs), doubled(n_act, n_vir, n_act, n_cabs))
      !$omp parallel do default(none) shared(one_leg, swapped, doubled, n_act, n_vir, n_cabs) &
      !$omp    private(i, k, a, x) schedule(static)
      do x = 1, n_cabs
         do k = 1, n_act
            do a = 1, n_vir
               do i = 1, n_act
                  swapped(i, a, k, x) = one_leg(k, a, i, x)
                  doubled(i, a, k, x) = 2.0_dp*one_leg(i, a, k, x) - one_leg(k, a, i, x)
               end do
            end do
         end do
      end do
      !$omp end parallel do

      ! direct = (kx|jb) and exchange = (kj|xb), both as (k, x, j, b).
      allocate (x_side(n_aux, n_act, n_cabs), other(n_aux, n_act, n_vir))
      do x = 1, n_cabs
         do k = 1, n_act
            x_side(:, k, x) = b(n_mo + x, :, k)
         end do
      end do
      do bb = 1, n_vir
         do j = 1, n_act
            other(:, j, bb) = b(n_occ + bb, :, j)
         end do
      end do
      allocate (direct(n_act, n_cabs, n_act, n_vir), exchange(n_act, n_cabs, n_act, n_vir))
      call pic_dgemm_x("T", "N", n_ox, n_ov, n_aux, 1.0_dp, x_side, n_aux, other, n_aux, &
                       0.0_dp, direct, n_ox)
      allocate (left(n_aux, n_act, n_act), right(n_aux, n_cabs, n_vir), &
                cross(n_act, n_act, n_cabs, n_vir))
      do j = 1, n_act
         do k = 1, n_act
            left(:, k, j) = b(space%n_frozen + k, :, j)
         end do
      end do
      do bb = 1, n_vir
         right(:, :, bb) = transpose(b(n_mo + 1:, :, n_act + bb))
      end do
      call pic_dgemm_x("T", "N", n_act*n_act, n_cabs*n_vir, n_aux, 1.0_dp, left, n_aux, right, &
                       n_aux, 0.0_dp, cross, n_act*n_act)
      do bb = 1, n_vir
         do j = 1, n_act
            exchange(:, :, j, bb) = cross(:, j, :, bb)
         end do
      end do
      deallocate (cross, right, other)

      ! ring(i, a, j, b), to be taken with both exchanges of the pair.
      allocate (ring(n_act, n_vir, n_act, n_vir))
      call pic_dgemm_x("N", "N", n_ov, n_ov, n_ox, 1.0_dp, doubled, n_ov, direct, n_ox, &
                       0.0_dp, ring, n_ov)
      call pic_dgemm_x("N", "N", n_ov, n_ov, n_ox, -1.0_dp, one_leg, n_ov, exchange, n_ox, &
                       1.0_dp, ring, n_ov)
      call add_pairs(ring, .false., dressing%coupling)
      call pic_dgemm_x("N", "N", n_ov, n_ov, n_ox, -1.0_dp, swapped, n_ov, exchange, n_ox, &
                       0.0_dp, ring, n_ov)
      call add_pairs(ring, .true., dressing%coupling)
      deallocate (ring, direct, exchange)

      ! L1.2: minus sum (2 r - r')(k, l, a, x) (ki|lx), in the residual and
      ! the energy. L1.3, through the Fock matrix, is in the residual alone.
      allocate (z(n_act, n_vir, n_aux))
      call z_intermediate(doubled, x_side, z)
      allocate (single(n_act, n_vir), source=0.0_dp)
      do a = 1, n_vir
         do i = 1, n_act
            do k = 1, n_act
               single(i, a) = single(i, a) - dot_product(left(:, k, i), z(k, a, :))
            end do
         end do
      end do
      dressing%singles_energy = dressing%singles_energy + single
      do x = 1, n_cabs
         do k = 1, n_act
            single = single + space%fock(space%n_frozen + k, n_mo + x)*doubled(:, :, k, x)
         end do
      end do
      dressing%singles = dressing%singles + single
   end subroutine add_one_leg

   subroutine z_intermediate(doubled, x_side, z)
      !! `sum_lx doubled(k, a, l, x) B(A, l, x)`
      real(dp), intent(in) :: doubled(:, :, :, :), x_side(:, :, :)
      real(dp), intent(out) :: z(:, :, :)        !! (n_act, n_vir, naux)

      integer :: n_ka, n_lx, n_aux

      n_ka = size(z, 1)*size(z, 2)
      n_lx = size(x_side, 2)*size(x_side, 3)
      n_aux = size(z, 3)
      call pic_dgemm_x("N", "T", n_ka, n_aux, n_lx, 1.0_dp, doubled, n_ka, x_side, n_aux, &
                       0.0_dp, z, n_ka)
   end subroutine z_intermediate

   subroutine add_pairs(ring, crossed, doubles)
      !! `doubles(i, j, a, b) += ring(i, a, j, b) + ring(j, b, i, a)`
      real(dp), intent(in) :: ring(:, :, :, :)
      logical, intent(in) :: crossed     !! Take the virtual orbitals the other way round
      real(dp), intent(inout) :: doubles(:, :, :, :)

      integer :: i, j, a, b, n_act, n_vir

      n_act = size(ring, 1)
      n_vir = size(ring, 2)
      !$omp parallel do default(none) shared(ring, crossed, doubles, n_act, n_vir) &
      !$omp    private(i, j, a, b) schedule(static)
      do b = 1, n_vir
         do a = 1, n_vir
            do j = 1, n_act
               do i = 1, n_act
                  if (crossed) then
                     doubles(i, j, a, b) = doubles(i, j, a, b) + ring(i, b, j, a) + ring(j, a, i, b)
                  else
                     doubles(i, j, a, b) = doubles(i, j, a, b) + ring(i, a, j, b) + ring(j, b, i, a)
                  end if
               end do
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine add_pairs

   subroutine add_singles(fit, i, j, n_occ, n_mo, r)
      !! `sum_a t1(j, a) <ia|1/r12|PQ> + t1(i, a) <aj|1/r12|PQ>`, onto `r`
      type(fitted_t), intent(in) :: fit
      integer, intent(in) :: i, j, n_occ, n_mo
      real(dp), intent(inout) :: r(size(fit%b, 1), size(fit%b, 1))
         !! (n_all, n_all), over the blocks the projector reaches

      integer :: n_all, n_aux, n_cabs

      n_all = size(r, 1)
      n_aux = size(fit%b, 2)
      n_cabs = n_all - n_mo
      call pic_dgemm_x("N", "T", n_all, n_mo, n_aux, 1.0_dp, fit%b(:, :, i), n_all, &
                       fit%b_dressed(:, :, j), n_all, 1.0_dp, r, n_all)
      call pic_dgemm_x("N", "T", n_all, n_mo, n_aux, 1.0_dp, fit%b_dressed(:, :, i), n_all, &
                       fit%b(:, :, j), n_all, 1.0_dp, r, n_all)
      call pic_dgemm_x("N", "T", n_occ, n_cabs, n_aux, 1.0_dp, fit%b(1, 1, i), n_all, &
                       fit%b_dressed(n_mo + 1, 1, j), n_all, 1.0_dp, r(1, n_mo + 1), n_all)
      call pic_dgemm_x("N", "T", n_occ, n_cabs, n_aux, 1.0_dp, fit%b_dressed(1, 1, i), n_all, &
                       fit%b(n_mo + 1, 1, j), n_all, 1.0_dp, r(1, n_mo + 1), n_all)
   end subroutine add_singles

   subroutine add_doubles(fit, t, n_occ, n_mo, r, ladder)
      !! `sum_ab t(a, b) <ab|1/r12|PQ>`, onto `r`
      type(fitted_t), intent(in) :: fit
      real(dp), intent(in) :: t(size(fit%b_vir, 3), size(fit%b_vir, 3))   !! (n_vir, n_vir), of one pair
      integer, intent(in) :: n_occ, n_mo
      real(dp), intent(inout) :: r(size(fit%b, 1), size(fit%b, 1))   !! As in `add_singles`
      real(dp), intent(inout) :: ladder(size(fit%b, 1), size(fit%b, 2), LADDER_BLOCK)
         !! (n_all, naux, LADDER_BLOCK) scratch

      integer :: n_all, n_aux, n_vir, first, width

      n_all = size(r, 1)
      n_aux = size(fit%b_vir, 2)
      n_vir = size(t, 1)
      do first = 1, n_vir, LADDER_BLOCK
         width = min(LADDER_BLOCK, n_vir - first + 1)
         call pic_dgemm_x("N", "N", n_all*n_aux, width, n_vir, 1.0_dp, fit%b_vir, n_all*n_aux, &
                          t(1, first), n_vir, 0.0_dp, ladder, n_all*n_aux)
         call pic_dgemm_x("N", "T", n_all, n_mo, n_aux*width, 1.0_dp, ladder, n_all, &
                          fit%b_vir(1, 1, first), n_all, 1.0_dp, r, n_all)
         call pic_dgemm_x("N", "T", n_occ, n_all - n_mo, n_aux*width, 1.0_dp, ladder, n_all, &
                          fit%b_vir(n_mo + 1, 1, first), n_all, 1.0_dp, r(1, n_mo + 1), n_all)
      end do
   end subroutine add_doubles

   pure function projected(left, right, n_occ, n_mo) result(total)
      !! `sum left*right` over what the ansatz projects out: both indices in the
      !! orbital basis, or one occupied and the other complementary
      real(dp), intent(in) :: left(:, :), right(:, :)
      integer, intent(in) :: n_occ, n_mo
      real(dp) :: total

      integer :: q

      total = 0.0_dp
      do q = 1, n_mo
         total = total + dot_product(left(:n_mo, q), right(:n_mo, q))
      end do
      do q = 1, n_occ
         total = total + dot_product(left(n_mo + 1:, q), right(n_mo + 1:, q))
      end do
      do q = n_mo + 1, size(left, 2)
         total = total + dot_product(left(:n_occ, q), right(:n_occ, q))
      end do
   end function projected

   pure function spectator(f, ft, y, z, p1, p2, s1, s2) result(elements)
      !! One term of B, from `y = O f` and `z = O f^T`
      !!
      !! The column is the electron the operator O leaves alone, summed over
      !! `s1:s2`; the row is the other, summed over `p1:p2`. Both electrons'
      !! terms are included.
      real(dp), intent(in) :: f(:, :), ft(:, :), y(:, :), z(:, :)
      integer, intent(in) :: p1, p2, s1, s2
      real(dp) :: elements(2)   !! `ij,ij` and `ij,ji`

      integer :: s

      elements = 0.0_dp
      do s = s1, s2
         elements(1) = elements(1) + dot_product(f(p1:p2, s), y(p1:p2, s)) &
                       + dot_product(ft(p1:p2, s), z(p1:p2, s))
         elements(2) = elements(2) + dot_product(f(p1:p2, s), z(p1:p2, s)) &
                       + dot_product(ft(p1:p2, s), y(p1:p2, s))
      end do
   end function spectator

end module mqc_czt_ri_f12
