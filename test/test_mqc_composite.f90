module test_mqc_composite
   !! The composite recipe: its formulas, and what a deck may ask of it
   !!
   !! No calculation runs here. The extrapolations are checked against energies
   !! made up from a known limit, which is the whole of what they promise; the
   !! terms themselves are checked against PySCF by the validation suite.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use mqc_composite_types, only: composite_settings_t, composite_energies_t, &
                                  cardinal_number, fitting_set, &
                                  extrapolate_hartree_fock, extrapolate_correlation
   use mqc_error, only: error_t
   use pic_types, only: dp
   implicit none
   private
   public :: collect_mqc_composite_tests

   real(dp), parameter :: TIGHT = 1.0e-12_dp

contains

   subroutine collect_mqc_composite_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("cardinal_numbers", test_cardinal_numbers), &
                  new_unittest("fitting_sets", test_fitting_sets), &
                  new_unittest("hartree_fock_limit", test_hartree_fock_limit), &
                  new_unittest("correlation_limit", test_correlation_limit), &
                  new_unittest("terms_add_up", test_terms_add_up), &
                  new_unittest("defaults_are_valid", test_defaults), &
                  new_unittest("basis_pairs_refused", test_pairs_refused), &
                  new_unittest("numbers_refused", test_numbers_refused) &
                  ]
   end subroutine collect_mqc_composite_tests

   subroutine test_cardinal_numbers(error)
      !! X of a cc-pVXZ name, however it is spelled, and zero for the rest
      type(error_type), allocatable, intent(out) :: error

      call expect("cc-pvdz", 2)
      call expect("cc-pVTZ", 3)
      call expect("aug-cc-pvqz", 4)
      call expect("aug-cc-pV5Z", 5)
      call expect("cc-pv6z", 6)
      ! Families the formulas were not fitted to.
      call expect("cc-pwcvtz", 0)
      call expect("def2-tzvp", 0)
      call expect("6-31g", 0)
      call expect("cc-pvtz-rifit", 0)
      call expect("", 0)

   contains

      subroutine expect(name, x)
         character(len=*), intent(in) :: name
         integer, intent(in) :: x

         if (allocated(error)) return
         call check(error, cardinal_number(name), x, "cardinal number of '"//name//"'")
      end subroutine expect

   end subroutine test_cardinal_numbers

   subroutine test_fitting_sets(error)
      type(error_type), allocatable, intent(out) :: error

      call check(error, fitting_set("aug-cc-pVQZ"), "aug-cc-pvqz-rifit")
      if (allocated(error)) return
      ! A padded name, which is how the settings hold it.
      call check(error, fitting_set("cc-pvtz         "), "cc-pvtz-rifit")
   end subroutine test_fitting_sets

   subroutine test_hartree_fock_limit(error)
      !! Energies that follow the assumed law give back its limit
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: LIMIT = -76.0674_dp, A = 5.3_dp
      real(dp) :: e(2:5)
      integer :: l

      do l = 2, 5
         e(l) = LIMIT + A*real(l + 1, dp)*exp(-9.0_dp*sqrt(real(l, dp)))
      end do
      do l = 2, 4
         call check(error, extrapolate_hartree_fock(l, e(l), l + 1, e(l + 1)), LIMIT, thr=TIGHT)
         if (allocated(error)) return
      end do
   end subroutine test_hartree_fock_limit

   subroutine test_correlation_limit(error)
      !! The same for the inverse cube, and the triple/quadruple pair by hand
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: LIMIT = -0.3_dp, A = 0.7_dp
      integer :: l

      do l = 2, 4
         call check(error, extrapolate_correlation(l, LIMIT + A/real(l, dp)**3, &
                                                   l + 1, LIMIT + A/real(l + 1, dp)**3), &
                    LIMIT, thr=TIGHT)
         if (allocated(error)) return
      end do
      ! (64*(-0.29) - 27*(-0.27))/37
      call check(error, extrapolate_correlation(3, -0.27_dp, 4, -0.29_dp), &
                 -11.27_dp/37.0_dp, thr=TIGHT)
   end subroutine test_correlation_limit

   subroutine test_terms_add_up(error)
      !! Four terms with the core, three without it
      type(error_type), allocatable, intent(out) :: error
      type(composite_energies_t) :: e
      real(dp) :: without

      e%hf = [-76.05_dp, -76.06_dp]
      e%mp2 = [-0.27_dp, -0.29_dp]
      e%ccsd_t_small = -0.275_dp
      e%mp2_small = -0.261_dp
      call e%extrapolate(3, 4)
      call check(error, e%delta_cc(), -0.014_dp, thr=TIGHT)
      if (allocated(error)) return

      ! Set, but not flagged as computed: it has to stay out of the sum.
      e%mp2_all = -0.35_dp
      e%mp2_valence = -0.30_dp
      without = e%total()
      call check(error, without, e%hf_cbs + e%mp2_cbs - 0.014_dp, thr=TIGHT)
      if (allocated(error)) return

      e%has_core_valence = .true.
      call check(error, e%total() - without, -0.05_dp, thr=TIGHT)
   end subroutine test_terms_add_up

   subroutine test_defaults(error)
      !! An empty block is a recipe that can run
      type(error_type), allocatable, intent(out) :: error
      type(composite_settings_t) :: settings
      type(error_t) :: refusal

      call settings%validate(refusal)
      call check(error,.not. refusal%has_error(), refusal%get_message())
   end subroutine test_defaults

   subroutine test_pairs_refused(error)
      !! Pairs the extrapolation formulas say nothing about
      type(error_type), allocatable, intent(out) :: error

      call expect("cc-pvdz", "cc-pvtz", .false.)
      call expect("cc-pvtz", "cc-pvqz", .false.)
      call expect("cc-pvqz", "cc-pvtz", .true.)      ! larger first
      call expect("cc-pvtz", "cc-pvtz", .true.)      ! the same twice
      call expect("cc-pvdz", "cc-pvqz", .true.)      ! not consecutive
      call expect("cc-pvtz", "aug-cc-pvqz", .true.)  ! two families
      call expect("def2-tzvp", "def2-qzvp", .true.)  ! not correlation consistent

   contains

      subroutine expect(small, large, refused)
         character(len=*), intent(in) :: small, large
         logical, intent(in) :: refused
         type(composite_settings_t) :: settings
         type(error_t) :: refusal

         if (allocated(error)) return
         settings%cbs_basis(1) = small
         settings%cbs_basis(2) = large
         call settings%validate(refusal)
         call check(error, refusal%has_error() .eqv. refused, small//" with "//large)
      end subroutine expect

   end subroutine test_pairs_refused

   subroutine test_numbers_refused(error)
      type(error_type), allocatable, intent(out) :: error
      type(composite_settings_t) :: settings
      type(error_t) :: refusal

      settings%frequency_scale = 0.0_dp
      call settings%validate(refusal)
      call check(error, refusal%has_error(), "a zero frequency scale")
      if (allocated(error)) return

      settings%frequency_scale = 1.0_dp
      settings%symmetry_number = 0
      call refusal%clear()
      call settings%validate(refusal)
      call check(error, refusal%has_error(), "a zero symmetry number")
   end subroutine test_numbers_refused

end module test_mqc_composite

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_composite, only: collect_mqc_composite_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0

   testsuites = [ &
                new_testsuite("mqc_composite", collect_mqc_composite_tests) &
                ]

   do is = 1, size(testsuites)
      write (*, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if

end program tester
