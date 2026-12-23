!! Local MP2 with pair natural orbitals, against canonical RI-MP2
!!
!! Every approximation in DLPNO-MP2 has a threshold, and at zero it is not an
!! approximation. So the canonical energy is a reference this code can compute
!! for itself, to rounding, and what is tested is that the local road reaches
!! it: with every threshold at zero, and as each is lowered with the others
!! already there.
!!
!! What this cannot see is an error the exact limit hides, such as a domain
!! chosen by the wrong rule. For those the finite-threshold energies are held
!! against an independent program in `tools/cpu_validation/dlpno_mp2_reference.py`,
!! through the validation decks.
module test_mqc_czt_dlpno_mp2_suite
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use mqc_czt_lmp2, only: local_pair_t, lmp2_controls_t, lmp2_result_t, solve_lmp2
   use mqc_error, only: error_t
   use mqc_local_correlation, only: local_correlation_t
   use mqc_czt_integrals, only: czt_molecule_t, build_czt_molecule
   use mqc_czt_rhf, only: run_czt_rhf, rhf_result_t
   use mqc_czt_mp2, only: run_czt_ri_mp2, mp2_result_t
   use mqc_czt_dlpno_mp2, only: run_czt_dlpno_mp2, dlpno_reference_t, dlpno_detail_t
!$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads
   implicit none
   private
   public :: collect_mqc_czt_dlpno_mp2_tests

   real(dp), parameter :: E_TOL = 1.0e-11_dp
   real(dp), parameter :: D_TOL = 1.0e-9_dp

   real(dp), parameter :: EXACT_TOL = 1.0e-10_dp
      !! The exact limit against canonical RI-MP2. What separates them is the
      !! residual left in the amplitudes, squared, and the screening of
      !! integrals below 1e-12.

   ! Methanol, whose lone pairs, C-O bond and methyl group give the domains
   ! something to choose between. Bohr.
   integer, parameter :: METHANOL_Z(6) = [6, 8, 1, 1, 1, 1]
   character(len=2), parameter :: METHANOL_S(6) = ["C ", "O ", "H ", "H ", "H ", "H "]
   real(dp), parameter :: METHANOL_X(3, 6) = reshape( &
                          [-0.0872_dp, 1.2549_dp, 0.0000_dp, &
                           -0.0872_dp, -1.4338_dp, 0.0000_dp, &
                           -2.0467_dp, 1.8554_dp, 0.0000_dp, &
                           0.8276_dp, 2.0216_dp, 1.6815_dp, &
                           0.8276_dp, 2.0216_dp, -1.6815_dp, &
                           1.6321_dp, -1.9922_dp, 0.0000_dp], [3, 6])

   ! Two waters far enough apart that some pairs between them are weak
   integer, parameter :: DIMER_Z(6) = [8, 1, 1, 8, 1, 1]
   character(len=2), parameter :: DIMER_S(6) = ["O ", "H ", "H ", "O ", "H ", "H "]

   type :: fixture_t
      !! A converged closed-shell reference and its canonical RI-MP2 energy
      type(czt_molecule_t) :: mol, aux
      type(dlpno_reference_t) :: reference
      type(mp2_result_t) :: canonical
   end type fixture_t

contains

   subroutine collect_mqc_czt_dlpno_mp2_tests(testsuite)
      !! Everything this file exports, for the runner
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("exact_limit_is_ri_mp2_frozen_core", test_exact_frozen), &
                  new_unittest("exact_limit_is_ri_mp2_all_electron", test_exact_all_electron), &
                  new_unittest("exact_limit_is_ri_mp2_for_a_dimer", test_exact_dimer), &
                  new_unittest("exact_limit_does_not_depend_on_the_localisation", test_exact_ibo), &
                  new_unittest("pno_threshold_converges_to_the_exact_limit", test_pno), &
                  new_unittest("domain_threshold_converges_to_the_exact_limit", test_domain), &
                  new_unittest("fitting_threshold_converges_to_the_exact_limit", test_fitting), &
                  new_unittest("pair_threshold_converges_to_the_exact_limit", test_pairs), &
                  new_unittest("fock_threshold_converges_to_the_exact_limit", test_fock), &
                  new_unittest("integral_threshold_converges_to_the_exact_limit", test_integrals), &
                  new_unittest("dipole_estimate_replaces_a_distant_pair", test_dipole), &
                  new_unittest("named_accuracies_tighten_in_order", test_accuracy), &
                  new_unittest("one_thread_agrees_with_several", test_threads), &
                  new_unittest("rotating_the_molecule_leaves_the_energy", test_rotation), &
                  new_unittest("reordering_the_atoms_leaves_the_energy", test_order), &
                  new_unittest("unconverged_amplitudes_are_an_error", test_unconverged), &
                  new_unittest("freezing_every_orbital_is_refused", test_all_frozen), &
                  new_unittest("a_pair_out_of_reach_is_solved", test_far_apart), &
                  new_unittest("mixed_angular_forms_are_refused", test_angular_forms), &
                  new_unittest("too_many_amplitudes_are_refused", test_too_many) &
                  ]
   end subroutine collect_mqc_czt_dlpno_mp2_tests

   pure function dimer(separation) result(x)
      !! Two parallel waters, the second moved along z, Bohr
      real(dp), intent(in) :: separation
      real(dp) :: x(3, 6)

      x(:, 1) = [0.0_dp, 0.0_dp, 0.0_dp]
      x(:, 2) = [0.0_dp, -1.4308_dp, 1.1078_dp]
      x(:, 3) = [0.0_dp, 1.4308_dp, 1.1078_dp]
      x(:, 4) = [0.35_dp, 0.21_dp, separation]
      x(:, 5) = [0.35_dp, -1.2208_dp, separation + 1.1078_dp]
      x(:, 6) = [0.35_dp, 1.6408_dp, separation + 1.1078_dp]
   end function dimer

   subroutine prepare(z, symbols, x, n_frozen, n_core, fix, error)
      !! Converge the reference and the canonical energy
      integer, intent(in) :: z(:)
      character(len=2), intent(in) :: symbols(:)
      real(dp), intent(in) :: x(:, :)
      integer, intent(in) :: n_frozen, n_core
      type(fixture_t), intent(out) :: fix
      type(error_type), allocatable, intent(out) :: error

      type(rhf_result_t) :: scf
      type(error_t) :: err

      call build_czt_molecule(z, symbols, x, "cc-pvdz", fix%mol, err)
      call build_czt_molecule(z, symbols, x, "cc-pvdz-rifit", fix%aux, err)
      call run_czt_rhf(fix%mol, sum(z), 200, E_TOL, D_TOL, .false., scf, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      fix%reference%coeff = scf%orbitals
      fix%reference%eps = scf%orbital_energies
      fix%reference%n_occ = sum(z)/2
      fix%reference%n_frozen = n_frozen
      fix%reference%n_core = n_core
      fix%reference%scf_energy = scf%energy
      call run_czt_ri_mp2(fix%mol, fix%aux, scf%orbitals, scf%orbital_energies, sum(z)/2, &
                          scf%energy, fix%canonical, err, n_frozen=n_frozen)
      call check(error,.not. err%has_error(), err%get_message())
   end subroutine prepare

   function exact_settings() result(settings)
      !! Every threshold at zero
      type(local_correlation_t) :: settings
      type(error_t) :: err

      call settings%set_accuracy("exact", err)
   end function exact_settings

   subroutine run(fix, settings, result, error, detail)
      !! The local energy, any failure turned into a failed check
      type(fixture_t), intent(in) :: fix
      type(local_correlation_t), intent(in) :: settings
      type(mp2_result_t), intent(out) :: result
      type(error_type), allocatable, intent(out) :: error
      type(dlpno_detail_t), intent(out), optional :: detail

      type(error_t) :: err

      call run_czt_dlpno_mp2(fix%mol, fix%aux, fix%reference, settings, result, err, detail)
      call check(error,.not. err%has_error(), err%get_message())
   end subroutine run

   subroutine check_exact(fix, settings, error)
      !! Both spin components are the canonical ones
      type(fixture_t), intent(in) :: fix
      type(local_correlation_t), intent(in) :: settings
      type(error_type), allocatable, intent(out) :: error

      type(mp2_result_t) :: local

      call run(fix, settings, local, error)
      if (allocated(error)) return
      call check(error, local%opposite_spin, fix%canonical%opposite_spin, thr=EXACT_TOL)
      if (allocated(error)) return
      call check(error, local%same_spin, fix%canonical%same_spin, thr=EXACT_TOL)
   end subroutine check_exact

   subroutine test_exact_frozen(error)
      !! Methanol with its two core orbitals frozen
      type(error_type), allocatable, intent(out) :: error
      type(fixture_t) :: fix

      call prepare(METHANOL_Z, METHANOL_S, METHANOL_X, 2, 2, fix, error)
      if (allocated(error)) return
      call check_exact(fix, exact_settings(), error)
   end subroutine test_exact_frozen

   subroutine test_exact_all_electron(error)
      !! And with them correlated, localised as a block of their own
      type(error_type), allocatable, intent(out) :: error
      type(fixture_t) :: fix

      call prepare(METHANOL_Z, METHANOL_S, METHANOL_X, 0, 2, fix, error)
      if (allocated(error)) return
      call check_exact(fix, exact_settings(), error)
   end subroutine test_exact_all_electron

   subroutine test_exact_dimer(error)
      !! Two molecules, whose pairs between them go through the same equations
      type(error_type), allocatable, intent(out) :: error
      type(fixture_t) :: fix

      call prepare(DIMER_Z, DIMER_S, dimer(5.5_dp), 2, 2, fix, error)
      if (allocated(error)) return
      call check_exact(fix, exact_settings(), error)
   end subroutine test_exact_dimer

   subroutine test_exact_ibo(error)
      !! Intrinsic bond orbitals reach the same number
      type(error_type), allocatable, intent(out) :: error
      type(fixture_t) :: fix
      type(local_correlation_t) :: settings

      call prepare(METHANOL_Z, METHANOL_S, METHANOL_X, 0, 2, fix, error)
      if (allocated(error)) return
      settings = exact_settings()
      settings%localization = "ibo"
      call check_exact(fix, settings, error)
      if (allocated(error)) return
      fix%reference%n_frozen = 2
      call prepare(METHANOL_Z, METHANOL_S, METHANOL_X, 2, 2, fix, error)
      if (allocated(error)) return
      call check_exact(fix, settings, error)
   end subroutine test_exact_ibo

   subroutine converge(fix, which, values, bounds, error)
      !! Lower one threshold with the others at zero, and watch the error fall
      !!
      !! Each value's error is held under its bound, and the first value has to
      !! leave a visible error: a threshold wired to nothing would pass the rest.
      type(fixture_t), intent(in) :: fix
      character(len=*), intent(in) :: which
      real(dp), intent(in) :: values(:)   !! Descending
      real(dp), intent(in) :: bounds(:)   !! Hartree
      type(error_type), allocatable, intent(out) :: error

      type(local_correlation_t) :: settings
      type(mp2_result_t) :: local
      character(len=128) :: line
      real(dp) :: miss
      integer :: i

      do i = 1, size(values)
         settings = exact_settings()
         select case (which)
         case ("pno")
            settings%pno_threshold = values(i)
         case ("domain")
            settings%domain_threshold = values(i)
         case ("fitting")
            settings%fitting_threshold = values(i)
         case ("pair")
            settings%pair_threshold = values(i)
            settings%pair_overlap_threshold = 1.0_dp
         case ("fock")
            settings%fock_threshold = values(i)
         case ("integral")
            settings%integral_threshold = values(i)
         end select
         call run(fix, settings, local, error)
         if (allocated(error)) return
         miss = abs(local%correlation - fix%canonical%correlation)
         write (line, "(a,a,es9.1,a,es10.2)") which, " threshold", values(i), " misses by", miss
         write (*, "(a)") trim(line)
         call check(error, miss < bounds(i), trim(line))
         if (allocated(error)) return
         if (i == 1) call check(error, miss > EXACT_TOL, trim(line)//", so it does nothing")
         if (allocated(error)) return
      end do
   end subroutine converge

   subroutine test_pno(error)
      !! Natural orbitals dropped by occupation
      type(error_type), allocatable, intent(out) :: error
      type(fixture_t) :: fix

      call prepare(METHANOL_Z, METHANOL_S, METHANOL_X, 2, 2, fix, error)
      if (allocated(error)) return
      call converge(fix, "pno", [1.0e-6_dp, 1.0e-8_dp, 1.0e-10_dp, 1.0e-13_dp], &
                    [1.0e-3_dp, 1.0e-4_dp, 1.0e-6_dp, 1.0e-9_dp], error)
   end subroutine test_pno

   subroutine test_domain(error)
      !! Atoms left out of a pair's virtual space
      type(error_type), allocatable, intent(out) :: error
      type(fixture_t) :: fix

      call prepare(METHANOL_Z, METHANOL_S, METHANOL_X, 2, 2, fix, error)
      if (allocated(error)) return
      call converge(fix, "domain", [1.0e-1_dp, 3.0e-2_dp, 1.0e-6_dp], &
                    [1.0e-2_dp, 1.0e-4_dp, 1.0e-10_dp], error)
   end subroutine test_domain

   subroutine test_fitting(error)
      !! Atoms left out of a pair's fitting set
      type(error_type), allocatable, intent(out) :: error
      type(fixture_t) :: fix

      call prepare(METHANOL_Z, METHANOL_S, METHANOL_X, 2, 2, fix, error)
      if (allocated(error)) return
      call converge(fix, "fitting", [1.0e-1_dp, 1.0e-2_dp, 1.0e-3_dp, 1.0e-7_dp], &
                    [1.0e-2_dp, 1.0e-3_dp, 1.0e-4_dp, 1.0e-10_dp], error)
   end subroutine test_fitting

   subroutine test_pairs(error)
      !! Pairs replaced by their dipole estimate, on energy alone
      type(error_type), allocatable, intent(out) :: error
      type(fixture_t) :: fix

      call prepare(DIMER_Z, DIMER_S, dimer(9.0_dp), 2, 2, fix, error)
      if (allocated(error)) return
      call converge(fix, "pair", [1.0e-4_dp, 2.0e-6_dp, 1.0e-9_dp], &
                    [1.0e-4_dp, 5.0e-6_dp, 1.0e-10_dp], error)
   end subroutine test_pairs

   subroutine test_fock(error)
      !! Couplings between pairs left out
      type(error_type), allocatable, intent(out) :: error
      type(fixture_t) :: fix

      call prepare(METHANOL_Z, METHANOL_S, METHANOL_X, 2, 2, fix, error)
      if (allocated(error)) return
      call converge(fix, "fock", [5.0e-2_dp, 3.0e-2_dp, 1.0e-6_dp], &
                    [1.0e-3_dp, 1.6e-4_dp, 1.0e-10_dp], error)
   end subroutine test_fock

   subroutine test_integrals(error)
      !! Three-centre blocks skipped on their bound
      type(error_type), allocatable, intent(out) :: error
      type(fixture_t) :: fix

      call prepare(DIMER_Z, DIMER_S, dimer(9.0_dp), 2, 2, fix, error)
      if (allocated(error)) return
      call converge(fix, "integral", [1.0e-3_dp, 1.0e-6_dp, 1.0e-10_dp], &
                    [1.0e-3_dp, 1.0e-6_dp, 1.0e-9_dp], error)
   end subroutine test_integrals

   subroutine test_dipole(error)
      !! The estimate is most of what a dropped pair was worth
      type(error_type), allocatable, intent(out) :: error

      type(fixture_t) :: fix
      type(local_correlation_t) :: settings
      type(mp2_result_t) :: local
      type(dlpno_detail_t) :: detail
      real(dp) :: missing

      call prepare(DIMER_Z, DIMER_S, dimer(12.0_dp), 2, 2, fix, error)
      if (allocated(error)) return
      settings = exact_settings()
      settings%pair_overlap_threshold = 1.0e-2_dp
      settings%pair_threshold = 1.0e-3_dp
      call run(fix, settings, local, error, detail)
      if (allocated(error)) return
      call check(error, detail%n_dropped, 16, "every pair between the waters should go")
      if (allocated(error)) return
      ! What the pairs were worth is the canonical energy less the energy
      ! without them, the estimate taken back out.
      missing = fix%canonical%correlation - (local%correlation - detail%dropped_energy)
      write (*, "(a,2es12.4)") "between the waters, exact and dipole ", missing, detail%dropped_energy
      call check(error, abs(detail%dropped_energy - missing) < 0.2_dp*abs(missing), &
                 "the dipole energy is not that of the pairs it stands for")
   end subroutine test_dipole

   subroutine test_accuracy(error)
      !! Loose, normal and tight, all thresholds together
      type(error_type), allocatable, intent(out) :: error

      character(len=6), parameter :: NAMES(3) = ["loose ", "normal", "tight "]
      real(dp), parameter :: BOUNDS(3) = [2.0e-3_dp, 1.0e-3_dp, 3.0e-4_dp]
      type(fixture_t) :: fix
      type(local_correlation_t) :: settings
      type(mp2_result_t) :: local
      type(error_t) :: err
      real(dp) :: miss
      integer :: i

      call prepare(METHANOL_Z, METHANOL_S, METHANOL_X, 2, 2, fix, error)
      if (allocated(error)) return
      do i = 1, 3
         call settings%set_accuracy(trim(NAMES(i)), err)
         call run(fix, settings, local, error)
         if (allocated(error)) return
         miss = abs(local%correlation - fix%canonical%correlation)
         write (*, "(a,es10.2)") NAMES(i)//" misses by", miss
         call check(error, miss < BOUNDS(i), NAMES(i)//" is not as accurate as it should be")
         if (allocated(error)) return
      end do
   end subroutine test_accuracy

   subroutine test_threads(error)
      !! The team size reaches nothing but the order of the work
      type(error_type), allocatable, intent(out) :: error

      type(fixture_t) :: fix
      type(local_correlation_t) :: settings
      type(mp2_result_t) :: one, several
      integer :: keep

      call prepare(METHANOL_Z, METHANOL_S, METHANOL_X, 2, 2, fix, error)
      if (allocated(error)) return
      keep = 1
!$    keep = omp_get_max_threads()
!$    call omp_set_num_threads(1)
      call run(fix, settings, one, error)
!$    call omp_set_num_threads(4)
      if (.not. allocated(error)) call run(fix, settings, several, error)
!$    call omp_set_num_threads(keep)
      if (allocated(error)) return
      call check(error, several%correlation, one%correlation, thr=1.0e-11_dp)
   end subroutine test_threads

   subroutine test_rotation(error)
      !! Default thresholds, with the molecule turned about a skew axis
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: ANGLE = 0.7_dp
      type(fixture_t) :: fix, turned
      type(local_correlation_t) :: settings
      type(mp2_result_t) :: here, there
      real(dp) :: axis(3), r(3, 3), cross(3, 3)
      integer :: i

      axis = [1.0_dp, 2.0_dp, -0.5_dp]
      axis = axis/norm2(axis)
      cross = reshape([0.0_dp, axis(3), -axis(2), -axis(3), 0.0_dp, axis(1), &
                       axis(2), -axis(1), 0.0_dp], [3, 3])
      r = sin(ANGLE)*cross + (1.0_dp - cos(ANGLE))*matmul(cross, cross)
      do i = 1, 3
         r(i, i) = r(i, i) + 1.0_dp
      end do
      call prepare(METHANOL_Z, METHANOL_S, METHANOL_X, 2, 2, fix, error)
      if (allocated(error)) return
      call prepare(METHANOL_Z, METHANOL_S, matmul(r, METHANOL_X), 2, 2, turned, error)
      if (allocated(error)) return
      call run(fix, settings, here, error)
      if (allocated(error)) return
      call run(turned, settings, there, error)
      if (allocated(error)) return
      write (*, "(a,es10.2)") "rotation moves the energy by", there%correlation - here%correlation
      call check(error, there%correlation, here%correlation, thr=1.0e-8_dp)
   end subroutine test_rotation

   subroutine test_order(error)
      !! Default thresholds, with the atoms listed backwards
      type(error_type), allocatable, intent(out) :: error

      type(fixture_t) :: fix, backwards
      type(local_correlation_t) :: settings
      type(mp2_result_t) :: here, there

      call prepare(METHANOL_Z, METHANOL_S, METHANOL_X, 2, 2, fix, error)
      if (allocated(error)) return
      call prepare(METHANOL_Z(6:1:-1), METHANOL_S(6:1:-1), METHANOL_X(:, 6:1:-1), 2, 2, &
                   backwards, error)
      if (allocated(error)) return
      call run(fix, settings, here, error)
      if (allocated(error)) return
      call run(backwards, settings, there, error)
      if (allocated(error)) return
      write (*, "(a,es10.2)") "reordering moves the energy by", there%correlation - here%correlation
      call check(error, there%correlation, here%correlation, thr=1.0e-8_dp)
   end subroutine test_order

   subroutine test_unconverged(error)
      !! An energy is never returned from amplitudes that did not converge
      type(error_type), allocatable, intent(out) :: error

      type(fixture_t) :: fix
      type(local_correlation_t) :: settings
      type(mp2_result_t) :: local
      type(error_t) :: err

      call prepare(DIMER_Z, DIMER_S, dimer(5.5_dp), 2, 2, fix, error)
      if (allocated(error)) return
      settings%max_iter = 2
      call run_czt_dlpno_mp2(fix%mol, fix%aux, fix%reference, settings, local, err)
      call check(error, err%has_error(), "two iterations cannot converge the amplitudes")
      if (allocated(error)) return
      call check(error, index(err%get_message(), "max_iter") > 0, err%get_message())
   end subroutine test_unconverged

   subroutine test_all_frozen(error)
      !! Nothing left to correlate
      type(error_type), allocatable, intent(out) :: error

      type(fixture_t) :: fix
      type(local_correlation_t) :: settings
      type(mp2_result_t) :: local
      type(error_t) :: err

      call prepare(DIMER_Z(1:3), DIMER_S(1:3), reshape(dimer(9.0_dp), [3, 3]), 1, 1, fix, error)
      if (allocated(error)) return
      fix%reference%n_frozen = 5
      call run_czt_dlpno_mp2(fix%mol, fix%aux, fix%reference, settings, local, err)
      call check(error, err%has_error(), "freezing every occupied orbital should be refused")
   end subroutine test_all_frozen

   subroutine test_far_apart(error)
      !! Occupied Fock elements that are zero up to rounding couple both ways or neither
      type(error_type), allocatable, intent(out) :: error

      type(fixture_t) :: fix

      call prepare(DIMER_Z, DIMER_S, dimer(400.0_dp), 2, 2, fix, error)
      if (allocated(error)) return
      call check_exact(fix, exact_settings(), error)
   end subroutine test_far_apart

   subroutine test_angular_forms(error)
      !! A Cartesian orbital basis beside a spherical fitting basis
      type(error_type), allocatable, intent(out) :: error

      type(fixture_t) :: fix
      type(mp2_result_t) :: local
      type(error_t) :: err

      call prepare(DIMER_Z(1:3), DIMER_S(1:3), reshape(dimer(9.0_dp), [3, 3]), 1, 1, fix, error)
      if (allocated(error)) return
      fix%mol%cartesian = .not. fix%aux%cartesian
      call run_czt_dlpno_mp2(fix%mol, fix%aux, fix%reference, exact_settings(), local, err)
      call check(error, err%has_error(), "the two forms cannot be fitted together")
      if (allocated(error)) return
      call check(error, index(err%get_message(), "auxiliary basis") > 0, err%get_message())
   end subroutine test_angular_forms

   subroutine test_too_many(error)
      !! More amplitudes than a default integer counts, refused before they are touched
      type(error_type), allocatable, intent(out) :: error

      type(local_pair_t) :: pairs(1)
      type(lmp2_controls_t) :: controls
      type(lmp2_result_t) :: solved
      type(error_t) :: err
      real(dp) :: nothing(1, 1)

      nothing = 0.0_dp
      pairs(1)%i = 1
      pairs(1)%j = 1
      pairs(1)%n_virtual = 50000
      call solve_lmp2(pairs, nothing, nothing, controls, solved, err)
      call check(error, err%has_error(), "2.5e9 amplitudes should be refused")
      if (allocated(error)) return
      call check(error, index(err%get_message(), "pno_threshold") > 0, err%get_message())
   end subroutine test_too_many

end module test_mqc_czt_dlpno_mp2_suite

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_czt_dlpno_mp2_suite, only: collect_mqc_czt_dlpno_mp2_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)

   stat = 0
   testsuites = [new_testsuite("mqc_czt_dlpno_mp2", collect_mqc_czt_dlpno_mp2_tests)]
   do is = 1, size(testsuites)
      write (error_unit, "('#', 1x, a)") "Testing: ", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do
   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if
end program tester
