!! The search for the lowest curvature of a Hessian that costs much to apply
module test_mqc_lowest_curvature
   !! On matrices small enough to write down: what the search says of itself when
   !! it is stopped, that a sign rests on turns both ways wherever one way is not
   !! enough, and which steps an optimisation goes by.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use mqc_error, only: error_t
   use mqc_lowest_curvature, only: curvature_t, lowering_t, turned_hessian_t, softest_by_turns, &
                                   softest_curvature
   implicit none
   private

   public :: collect_mqc_lowest_curvature_tests

   type, extends(turned_hessian_t) :: written_hessian_t
      !! A Hessian that is there, and what turns one way would make of it
      real(dp), allocatable :: whole(:, :), by_one_way(:, :)
      logical :: fails = .false.   !! Its gradients are not to be had
      integer :: single = 0, double = 0   !! Products one way and both ways
   contains
      procedure :: apply => written_apply
   end type written_hessian_t

contains

   subroutine collect_mqc_lowest_curvature_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("a_search_given_up_is_not_settled", test_given_up), &
                  new_unittest("a_sign_rests_on_both_ways", test_both_ways), &
                  new_unittest("a_search_given_up_one_way_is_made_again", test_given_up_one_way), &
                  new_unittest("long_steps_are_not_remembered", test_long_steps), &
                  new_unittest("a_refused_step_drops_what_was_remembered", test_refused_step) &
                  ]
   end subroutine collect_mqc_lowest_curvature_tests

   subroutine written_apply(this, x, hx, error)
      class(written_hessian_t), intent(inout) :: this
      real(dp), intent(in) :: x(:)
      real(dp), intent(out) :: hx(:)
      type(error_t), intent(inout) :: error

      hx = 0.0_dp
      if (error%has_error()) return
      this%unsolved = this%unsolved .or. this%fails
      if (this%one_way) then
         this%single = this%single + 1
         hx = matmul(this%by_one_way, x)
      else
         this%double = this%double + 1
         hx = matmul(this%whole, x)
      end if
   end subroutine written_apply

   subroutine with_two_soft_modes(n, one_way, both_ways, hessian, near)
      !! A Hessian of ones and twos, with two modes that are soft
      !!
      !! `near`, the Hessian at hand, has them stiffer and nothing between them.
      integer, intent(in) :: n
      real(dp), intent(in) :: one_way(2), both_ways(2)   !! Their curvatures
      type(written_hessian_t), intent(out) :: hessian
      real(dp), allocatable, intent(out) :: near(:, :)

      integer :: k

      allocate (near(n, n), source=0.0_dp)
      do k = 1, n
         near(k, k) = 1.0_dp + real(k, dp)/real(n, dp)
      end do
      hessian%whole = near
      hessian%by_one_way = near
      do k = 1, 2
         near(k, k) = 0.1_dp*real(k, dp)
         hessian%whole(k, k) = both_ways(k)
         hessian%by_one_way(k, k) = one_way(k)
      end do
   end subroutine with_two_soft_modes

   subroutine test_given_up(error)
      !! Stopped at three products the search has a bound and says so; let go on,
      !! it has the lowest
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: N = 60
      type(written_hessian_t) :: hessian
      type(curvature_t) :: found
      type(error_t) :: err
      real(dp), allocatable :: near(:, :)

      call with_two_soft_modes(N, [0.03_dp, 0.05_dp], [0.03_dp, 0.05_dp], hessian, near)
      call softest_curvature(hessian, near, found, err, most_products=3)
      call check(error,.not. err%has_error() .and. found%products == 3, "three products were allowed")
      if (allocated(error)) return
      call check(error,.not. found%settled, "a search given up was called settled")
      if (allocated(error)) return
      call check(error, found%lowest > 0.03_dp, "what it had should be a bound from above")
      if (allocated(error)) return

      call softest_curvature(hessian, near, found, err)
      call check(error, found%settled, "the search should end")
      if (allocated(error)) return
      call check(error, found%lowest, 0.03_dp, thr=1.0e-4_dp, more="the lowest curvature")
   end subroutine test_given_up

   subroutine test_both_ways(error)
      !! Turns one way are trusted where both values are well above zero, and
      !! nowhere else
      !!
      !! 1. Well above: one product both ways and no second search.
      !! 2. Near zero: another mode goes down, which one way does not show.
      !! 3. One way finds the first mode going down and stops there. It goes up,
      !!    and it is the second that goes down.
      !! 4. As 1, from gradients that are not the energy's: not known.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: N = 40, CASES = 4
      real(dp), parameter :: ONE_WAY(2, CASES) = reshape( &
                             [0.050_dp, 0.080_dp, 0.005_dp, 0.020_dp, &
                              -0.002_dp, 0.030_dp, 0.050_dp, 0.080_dp], [2, CASES])
      real(dp), parameter :: BOTH(2, CASES) = reshape( &
                             [0.049_dp, 0.079_dp, 0.006_dp, -0.003_dp, &
                              0.020_dp, -0.004_dp, 0.049_dp, 0.079_dp], [2, CASES])
      real(dp), parameter :: LOWEST(CASES) = [0.049_dp, -0.003_dp, -0.004_dp, 0.049_dp]
      type(written_hessian_t) :: hessian
      type(curvature_t) :: found
      type(error_t) :: err
      real(dp), allocatable :: near(:, :)
      character(len=1) :: number
      logical :: known
      integer :: k

      do k = 1, CASES
         write (number, "(i0)") k
         call with_two_soft_modes(N, ONE_WAY(:, k), BOTH(:, k), hessian, near)
         hessian%fails = k == 4
         call softest_by_turns(hessian, near, found, known, err)
         call check(error,.not. err%has_error(), err%get_message())
         if (allocated(error)) return
         ! A search ends early on a mode going down, within a tenth.
         call check(error, found%lowest, LOWEST(k), thr=0.1_dp*abs(LOWEST(k)), &
                    more="the lowest of case "//number)
         if (allocated(error)) return
         call check(error, known .neqv. hessian%fails, "whether case "//number//" is known")
         if (allocated(error)) return
         call check(error, (hessian%double == 1) .eqv. (k == 1 .or. k == 4), &
                    "products both ways of case "//number)
         if (allocated(error)) return
         call check(error, hessian%single > 1 .and. .not. hessian%one_way, &
                    "the first search is by turns one way")
         if (allocated(error)) return
      end do
   end subroutine test_both_ways

   subroutine test_given_up_one_way(error)
      !! A search that turns one way did not end is made again both ways
      !!
      !! What it stopped with is well above zero by either way of turning, so
      !! nothing but its not being settled asks for the second search. One way
      !! the curvatures are spread over many orders and lie close together at the
      !! bottom, which the Hessian at hand has nothing of; both ways they are
      !! those of the Hessian at hand but for the two soft ones.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: N = 200
      type(written_hessian_t) :: hessian
      type(curvature_t) :: found
      type(error_t) :: err
      real(dp), allocatable :: near(:, :)
      logical :: known
      integer :: k

      call with_two_soft_modes(N, [0.05_dp, 0.08_dp], [0.05_dp, 0.08_dp], hessian, near)
      do k = 1, N
         hessian%by_one_way(k, k) = 0.05_dp + 100.0_dp*(real(k - 1, dp)/real(N, dp))**4
      end do

      hessian%one_way = .true.
      call softest_curvature(hessian, near, found, err)
      call check(error,.not. err%has_error() .and. .not. found%settled, &
                 "turns one way should not be enough to end the search")
      if (allocated(error)) return
      call check(error, found%lowest > 0.02_dp .and. &
                 dot_product(found%mode, matmul(hessian%whole, found%mode)) > 0.02_dp, &
                 "what it stopped with should be well above zero either way")
      if (allocated(error)) return

      hessian%one_way = .false.
      call softest_by_turns(hessian, near, found, known, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, hessian%double > 1, "the search should be made again both ways")
      if (allocated(error)) return
      call check(error, known, "the search made again ends, and its sign is known")
      if (allocated(error)) return
      call check(error, found%lowest, 0.05_dp, thr=1.0e-4_dp, more="the lowest curvature")
   end subroutine test_given_up_one_way

   subroutine test_long_steps(error)
      !! A short step lowers the Hessian at hand along itself to what it showed,
      !! and one of 0.03 radian or more says nothing
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: STEP(3) = [0.02_dp, 0.0_dp, 0.0_dp]
      real(dp), parameter :: LONGEST(2) = [0.03_dp, 0.02_dp]
      type(lowering_t) :: lowering
      type(error_t) :: err
      real(dp) :: hessian(3, 3)
      integer :: k

      do k = 1, 2
         hessian = reshape([0.5_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.6_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                            0.7_dp], [3, 3])
         call lowering%remember(STEP, 0.3_dp*STEP, LONGEST(k))
         call check(error, lowering%n, k - 1, "steps that are remembered")
         if (allocated(error)) return
         call lowering%lower(hessian, err)
         call check(error,.not. err%has_error(), err%get_message())
         if (allocated(error)) return
         call check(error, hessian(1, 1), merge(0.5_dp, 0.2_dp, k == 1), thr=1.0e-12_dp, &
                    more="the curvature along the step")
         if (allocated(error)) return
      end do
      call check(error, hessian(2, 2) + hessian(3, 3), 1.3_dp, thr=1.0e-12_dp, &
                 more="the curvatures across it")
   end subroutine test_long_steps

   subroutine test_refused_step(error)
      !! The step after a refused one is on the Hessian at hand, and so is
      !! whatever comes later
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: STEP(2) = [0.02_dp, 0.0_dp], SLOPE(2) = [-0.01_dp, 0.0_dp]
      type(lowering_t) :: lowering
      type(error_t) :: err
      real(dp), allocatable :: anew(:)
      real(dp) :: hessian(2, 2), lowered(2, 2), lowest, predicted

      hessian = reshape([0.5_dp, 0.0_dp, 0.0_dp, 0.6_dp], [2, 2])
      call lowering%remember(STEP, 0.3_dp*STEP, 0.02_dp)
      call lowering%step_anew(hessian, SLOPE, 0.0_dp, anew, lowest, predicted, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, anew(1), 0.02_dp, thr=1.0e-12_dp, more="the step on the Hessian at hand")
      if (allocated(error)) return
      lowered = hessian
      call lowering%lower(lowered, err)
      call check(error, maxval(abs(lowered - hessian)), 0.0_dp, thr=0.0_dp, &
                 more="what was said before the refused step is still gone by")
   end subroutine test_refused_step

end module test_mqc_lowest_curvature

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_lowest_curvature, only: collect_mqc_lowest_curvature_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)

   stat = 0
   testsuites = [new_testsuite("mqc_lowest_curvature", collect_mqc_lowest_curvature_tests)]
   do is = 1, size(testsuites)
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do
   if (stat > 0) error stop 1
end program tester
