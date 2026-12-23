!! The conversions of a rigid fragment's gradient
module test_mqc_rigid_gradient
   !! Two pieces of rigid-body algebra whose mistakes are quiet: a wrong sign in
   !! the change of reference point, or a spreading over atoms that keeps the
   !! force and loses the torque, both leave numbers of the right size. So each
   !! is checked against the definition, a function differenced under a real
   !! rotation, and not against the formula restated.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use mqc_math_utils, only: cross_product
   use mqc_rigid_gradient, only: shift_rotational_gradient, spread_over_atoms
   implicit none
   private

   public :: collect_mqc_rigid_gradient_tests

   real(dp), parameter :: ATOMS(3, 4) = reshape([0.1_dp, -0.4_dp, 0.3_dp, &
                                                 1.9_dp, 0.2_dp, -0.7_dp, &
                                                 -0.6_dp, 1.5_dp, 0.8_dp, &
                                                 0.4_dp, -1.1_dp, 2.2_dp], [3, 4])
   real(dp), parameter :: FORCE(3) = [0.31_dp, -0.72_dp, 0.18_dp]
   real(dp), parameter :: MOMENT(3) = [-0.25_dp, 0.44_dp, 0.93_dp]
   real(dp), parameter :: ORIGIN(3) = [0.7_dp, 0.9_dp, -1.3_dp]

contains

   subroutine collect_mqc_rigid_gradient_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("change_of_reference_point", test_shift), &
                  new_unittest("spreading_keeps_force_and_torque", test_spread), &
                  new_unittest("spreading_without_an_orientation", test_degenerate) &
                  ]
   end subroutine collect_mqc_rigid_gradient_tests

   pure function potential(points) result(e)
      !! Some smooth function of a set of points, not invariant to anything
      real(dp), intent(in) :: points(:, :)
      real(dp) :: e

      integer :: i

      e = 0.0_dp
      do i = 1, size(points, 2)
         e = e + sin(points(1, i) + 0.3_dp*i) + 0.2_dp*points(2, i)**2*points(3, i)
      end do
   end function potential

   pure function turned(points, axis, angle, about) result(out)
      !! Points turned right-handedly about a unit coordinate axis through `about`
      real(dp), intent(in) :: points(:, :), angle, about(3)
      integer, intent(in) :: axis
      real(dp) :: out(3, size(points, 2))

      real(dp) :: unit(3), arm(3)
      integer :: i

      unit = 0.0_dp
      unit(axis) = 1.0_dp
      do i = 1, size(points, 2)
         arm = points(:, i) - about
         ! Rodrigues, written with vectors.
         out(:, i) = about + arm*cos(angle) + cross_product(unit, arm)*sin(angle) &
                     + unit*dot_product(unit, arm)*(1.0_dp - cos(angle))
      end do
   end function turned

   subroutine test_shift(error)
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: H = 1.0e-4_dp
      real(dp) :: g(3), about_zero(3), about_origin(3), moved(3), probe(3, 4)
      integer :: k

      do k = 1, 3
         probe = ATOMS
         probe(k, :) = probe(k, :) + H
         g(k) = potential(probe)
         probe(k, :) = probe(k, :) - 2.0_dp*H
         g(k) = (g(k) - potential(probe))/(2.0_dp*H)
         about_zero(k) = (potential(turned(ATOMS, k, H, [0.0_dp, 0.0_dp, 0.0_dp])) &
                          - potential(turned(ATOMS, k, -H, [0.0_dp, 0.0_dp, 0.0_dp])))/(2.0_dp*H)
         about_origin(k) = (potential(turned(ATOMS, k, H, ORIGIN)) &
                            - potential(turned(ATOMS, k, -H, ORIGIN)))/(2.0_dp*H)
      end do
      moved = shift_rotational_gradient(about_zero, g, [0.0_dp, 0.0_dp, 0.0_dp], ORIGIN)
      do k = 1, 3
         call check(error, moved(k), about_origin(k), thr=1.0e-6_dp, &
                    message="the shifted rotational gradient is not the one differenced there")
         if (allocated(error)) return
      end do
   end subroutine test_shift

   subroutine test_spread(error)
      type(error_type), allocatable, intent(out) :: error

      real(dp) :: g(3, 4), total(3), torque(3)
      integer :: i

      g = spread_over_atoms(ATOMS, FORCE, MOMENT, ORIGIN)
      total = 0.0_dp
      torque = 0.0_dp
      do i = 1, 4
         total = total + g(:, i)
         torque = torque + cross_product(ATOMS(:, i) - ORIGIN, g(:, i))
      end do
      call check(error, maxval(abs(total - FORCE)), 0.0_dp, thr=1.0e-13_dp, &
                 message="the spread gradient does not sum to the fragment's")
      if (allocated(error)) return
      call check(error, maxval(abs(torque - MOMENT)), 0.0_dp, thr=1.0e-13_dp, &
                 message="the spread gradient does not carry the fragment's moment")
   end subroutine test_spread

   subroutine test_degenerate(error)
      !! One atom, and atoms on a line: the force survives, and nothing divides by zero
      type(error_type), allocatable, intent(out) :: error

      real(dp) :: one(3, 1), line(3, 3), on_line(3, 3)

      one = spread_over_atoms(ATOMS(:, 1:1), FORCE, MOMENT, ORIGIN)
      call check(error, maxval(abs(one(:, 1) - FORCE)), 0.0_dp, thr=1.0e-14_dp, &
                 message="a single atom should carry the whole translational gradient")
      if (allocated(error)) return
      line = reshape([0.0_dp, 0.0_dp, 0.0_dp, 0.3_dp, 0.6_dp, -0.9_dp, &
                      1.0_dp, 2.0_dp, -3.0_dp], [3, 3])
      on_line = spread_over_atoms(line, FORCE, MOMENT, ORIGIN)
      call check(error, maxval(abs(sum(on_line, dim=2) - FORCE)), 0.0_dp, thr=1.0e-13_dp, &
                 message="collinear atoms should still carry the translational gradient")
   end subroutine test_degenerate

end module test_mqc_rigid_gradient

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_rigid_gradient, only: collect_mqc_rigid_gradient_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_rigid_gradient", collect_mqc_rigid_gradient_tests)]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if
end program tester
