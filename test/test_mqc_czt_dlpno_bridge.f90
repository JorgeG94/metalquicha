!! DLPNO-MP2 as a deck reaches it, through the bridge
module test_mqc_czt_dlpno_bridge
   !! `test_mqc_czt_dlpno_mp2` holds the routine to canonical RI-MP2. Which
   !! reference it is handed, with which fitting set, whether a double hybrid
   !! takes it, and what is refused are decided in `run_czt_hf`.
   !!
   !! Every energy here is compared at the exact limit, where the local route
   !! and the canonical one are the same number whatever the reference was.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use mqc_czt_bridge, only: run_czt_hf, xc_backend_available
   use mqc_cuest_iface, only: cuest_scf_settings_t
   use mqc_physical_fragment, only: physical_fragment_t
   use mqc_result_types, only: calculation_result_t
   use mqc_error, only: error_t
   use omp_lib, only: omp_set_num_threads, omp_get_max_threads
   implicit none
   private

   public :: collect_mqc_czt_dlpno_bridge_tests

   real(dp), parameter :: WATER_BOHR(3, 3) = reshape( &
                          [0.05_dp, 0.02_dp, -0.03_dp, &
                           0.0_dp, -1.4308_dp, 1.1078_dp, &
                           0.04_dp, 1.4308_dp, 1.1078_dp], [3, 3])
   real(dp), parameter :: AGREES = 1.0e-10_dp
      !! Hartree, local at the exact limit against canonical
   real(dp), parameter :: DIFFERS = 1.0e-7_dp
      !! Hartree, the least two different fitting sets can be apart

contains

   subroutine collect_mqc_czt_dlpno_bridge_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("exact_reference", test_exact_reference), &
                  new_unittest("fitted_reference_with_its_own_set", test_fitted_reference), &
                  new_unittest("chain_of_spheres_reference", test_cosx_reference), &
                  new_unittest("spin_scaled_energy", test_spin_scaled), &
                  new_unittest("double_hybrid", test_double_hybrid), &
                  new_unittest("double_hybrid_on_chain_of_spheres", test_double_hybrid_cosx), &
                  new_unittest("what_it_cannot_do_is_refused_by_name", test_refusals), &
                  new_unittest("fitting_sets_that_cannot_be_mixed_are_refused", test_basis_refusals), &
                  new_unittest("either_fitting_set_gives_one_gradient", test_double_hybrid_gradient) &
                  ]
   end subroutine collect_mqc_czt_dlpno_bridge_tests

   subroutine water(fragment)
      type(physical_fragment_t), intent(out) :: fragment

      fragment%n_atoms = 3
      fragment%charge = 0
      fragment%multiplicity = 1
      fragment%nelec = 10
      fragment%n_caps = 0
      allocate (fragment%element_numbers(3), fragment%coordinates(3, 3))
      fragment%element_numbers = [8, 1, 1]
      fragment%coordinates = WATER_BOHR
   end subroutine water

   subroutine ri_mp2(settings)
      !! An `ri-mp2` deck in 6-31G, converged tightly
      type(cuest_scf_settings_t), intent(out) :: settings

      settings%basis_set = "6-31g"
      settings%run_mp2 = .true.
      settings%corr_density_fitting = .true.
      settings%aux_basis_set = "cc-pvdz-rifit"
      settings%aux_basis_named = .true.
      settings%energy_tol = 1.0e-12_dp
      settings%density_tol = 1.0e-10_dp
      settings%max_iter = 200
   end subroutine ri_mp2

   subroutine b2plyp(settings)
      !! The same for a double hybrid
      type(cuest_scf_settings_t), intent(out) :: settings

      call ri_mp2(settings)
      settings%run_mp2 = .false.
      settings%functional = "b2plyp"
      settings%grid_level = 1
      settings%freeze_core = .false.
   end subroutine b2plyp

   subroutine two_routes(settings, energy, error)
      !! Run canonically and at the exact local limit, and hold them together
      type(cuest_scf_settings_t), intent(in) :: settings
      real(dp), intent(out) :: energy   !! Hartree, the canonical total
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: local
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: canonical, exact
      type(error_t) :: err
      integer :: threads

      energy = 0.0_dp
      call water(fragment)
      local = settings
      local%local%enabled = .true.
      call local%local%set_accuracy("exact", err)
      local%local%convergence = 1.0e-10_dp
      ! One thread: two converged references are compared to 1e-10, and a sum
      ! taken in another order moves the last iteration.
      threads = omp_get_max_threads()
      call omp_set_num_threads(1)
      call run_czt_hf(settings, fragment, canonical)
      call run_czt_hf(local, fragment, exact)
      call omp_set_num_threads(threads)

      call check(error,.not. canonical%has_error, canonical%error%get_message())
      if (allocated(error)) return
      call check(error,.not. exact%has_error, exact%error%get_message())
      if (allocated(error)) return
      energy = canonical%energy%total()
      call check(error, exact%energy%total(), energy, thr=AGREES)
      if (allocated(error)) return
      call check(error, abs(energy - canonical%energy%scf) > 1.0e-3_dp, &
                 "there is no second-order energy to compare")
   end subroutine two_routes

   subroutine test_exact_reference(error)
      !! Exact Hartree-Fock, one fitting set
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      real(dp) :: energy

      call ri_mp2(settings)
      call two_routes(settings, energy, error)
   end subroutine test_exact_reference

   subroutine test_fitted_reference(error)
      !! A JKFIT set for the reference and a RIFIT set for the correlation
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      real(dp) :: separate, shared

      call ri_mp2(settings)
      settings%density_fitting = .true.
      settings%aux_basis_set = "def2-universal-jkfit"
      call two_routes(settings, shared, error)
      if (allocated(error)) return
      settings%corr_aux_basis_set = "cc-pvdz-rifit"
      call two_routes(settings, separate, error)
      if (allocated(error)) return
      call check(error, abs(separate - shared) > DIFFERS, &
                 "the correlation's own fitting set changed nothing")
   end subroutine test_fitted_reference

   subroutine test_cosx_reference(error)
      !! RIJCOSX under fitted MP2, canonical and local
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      real(dp) :: energy

      call ri_mp2(settings)
      settings%density_fitting = .true.
      settings%cosx = .true.
      settings%aux_basis_set = "def2-universal-jkfit"
      settings%corr_aux_basis_set = "cc-pvdz-rifit"
      call two_routes(settings, energy, error)
   end subroutine test_cosx_reference

   subroutine test_spin_scaled(error)
      !! The two spin components are right one by one, not only in their sum
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      real(dp) :: plain, scaled

      call ri_mp2(settings)
      call two_routes(settings, plain, error)
      if (allocated(error)) return
      settings%scs_ss = 1.0_dp/3.0_dp
      settings%scs_os = 1.2_dp
      call two_routes(settings, scaled, error)
      if (allocated(error)) return
      call check(error, abs(scaled - plain) > DIFFERS, "the scaling changed nothing")
   end subroutine test_spin_scaled

   subroutine test_double_hybrid(error)
      !! B2PLYP's second-order term, every orbital correlated
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      real(dp) :: energy

      if (.not. xc_backend_available()) return
      call b2plyp(settings)
      call two_routes(settings, energy, error)
   end subroutine test_double_hybrid

   subroutine test_double_hybrid_cosx(error)
      !! The same over a chain-of-spheres reference, with two fitting sets
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      real(dp) :: energy

      if (.not. xc_backend_available()) return
      call b2plyp(settings)
      settings%density_fitting = .true.
      settings%cosx = .true.
      settings%aux_basis_set = "def2-universal-jkfit"
      settings%corr_aux_basis_set = "cc-pvdz-rifit"
      call two_routes(settings, energy, error)
   end subroutine test_double_hybrid_cosx

   subroutine refused(settings, says, error, gradient, multiplicity)
      !! The run is turned away, and the message holds `says`
      type(cuest_scf_settings_t), intent(in) :: settings
      character(len=*), intent(in) :: says
      type(error_type), allocatable, intent(out) :: error
      logical, intent(in), optional :: gradient
      integer, intent(in), optional :: multiplicity

      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result
      logical :: want_gradient

      want_gradient = .false.
      if (present(gradient)) want_gradient = gradient
      call water(fragment)
      if (present(multiplicity)) fragment%multiplicity = multiplicity
      call run_czt_hf(settings, fragment, result, want_gradient=want_gradient)
      call check(error, result%has_error, "not refused: "//says)
      if (allocated(error)) return
      call check(error, index(result%error%get_message(), says) > 0, &
                 "the refusal does not name "//says//": "//result%error%get_message())
   end subroutine refused

   subroutine test_refusals(error)
      !! Each is turned away before anything is computed
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: base, settings

      call ri_mp2(base)
      base%local%enabled = .true.

      call refused(base, "gradient", error, gradient=.true.)
      if (allocated(error)) return
      call refused(base, "closed-shell", error, multiplicity=3)
      if (allocated(error)) return
      settings = base
      settings%pcm%enabled = .true.
      settings%pcm%correlation = "pte"
      call refused(settings, "keywords.pcm", error)
      if (allocated(error)) return
      settings = base
      settings%ecp_set = "def2-ecp"
      call refused(settings, "effective core potential", error)
      if (allocated(error)) return
      settings = base
      settings%natural_orbitals = .true.
      call refused(settings, "natural_orbitals", error)
      if (allocated(error)) return
      settings = base
      settings%fukui_population = "mulliken"
      call refused(settings, "properties.fukui", error)
      if (allocated(error)) return

      if (.not. xc_backend_available()) return
      settings = base
      settings%run_mp2 = .false.
      settings%functional = "pbe"
      call refused(settings, "no second-order term", error)
      if (allocated(error)) return
      ! A default auxiliary basis is not one the deck asked for.
      call b2plyp(settings)
      settings%aux_basis_named = .false.
      settings%local%enabled = .true.
      call refused(settings, "no unfitted form", error)
   end subroutine test_refusals

   subroutine test_basis_refusals(error)
      !! Two fitting sets, where the equations are written for one
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings

      call ri_mp2(settings)
      settings%density_fitting = .true.
      settings%aux_basis_set = "def2-universal-jkfit"
      settings%corr_aux_basis_set = "cc-pvdz-rifit"
      call refused(settings, "keywords.correlation.aux_basis", error, gradient=.true.)
      if (allocated(error)) return

      settings%corr_density_fitting = .false.
      settings%cosx = .true.
      call refused(settings, "conventional MP2", error)
      if (allocated(error)) return

      call ri_mp2(settings)
      settings%density_fitting = .true.
      settings%cosx = .true.
      settings%pcm%enabled = .true.
      settings%pcm%correlation = "ptd"
      call refused(settings, "ptd", error)
   end subroutine test_basis_refusals

   subroutine test_double_hybrid_gradient(error)
      !! The gradient fits the perturbative term exactly when the energy does
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: shared, own
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: from_shared, from_own
      integer :: threads

      if (.not. xc_backend_available()) return
      call water(fragment)
      call b2plyp(shared)
      own = shared
      own%aux_basis_named = .false.
      own%corr_aux_basis_set = shared%aux_basis_set
      threads = omp_get_max_threads()
      call omp_set_num_threads(1)
      call run_czt_hf(shared, fragment, from_shared, want_gradient=.true.)
      call run_czt_hf(own, fragment, from_own, want_gradient=.true.)
      call omp_set_num_threads(threads)
      call check(error,.not. from_shared%has_error, from_shared%error%get_message())
      if (allocated(error)) return
      call check(error,.not. from_own%has_error, from_own%error%get_message())
      if (allocated(error)) return
      call check(error, from_own%energy%total(), from_shared%energy%total(), thr=AGREES)
      if (allocated(error)) return
      call check(error, maxval(abs(from_own%gradient - from_shared%gradient)) < AGREES, &
                 "naming the set under correlation changed the gradient")
   end subroutine test_double_hybrid_gradient

end module test_mqc_czt_dlpno_bridge

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_czt_dlpno_bridge, only: collect_mqc_czt_dlpno_bridge_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_czt_dlpno_bridge", collect_mqc_czt_dlpno_bridge_tests)]
   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do
   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if
end program tester
