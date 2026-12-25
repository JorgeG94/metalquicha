!! Tests for eigenvectors settled by a rule
module test_mqc_settled_vectors
   !! What comes out has to be the same whatever sign or mixture of a
   !! degenerate set went in, and still be eigenvectors of the same span.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use mqc_settled_vectors, only: settle_vectors
   implicit none
   private

   public :: collect_mqc_settled_vectors

   integer, parameter :: N = 6
   real(dp), parameter :: VALUES(N) = [-1.0_dp, 0.5_dp, 0.5_dp + 1.0e-13_dp, 2.0_dp, &
                                       2.0_dp + 1.0e-13_dp, 2.0_dp + 2.0e-13_dp]
      !! One alone, a pair and three

contains

   subroutine collect_mqc_settled_vectors(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("signs_and_mixtures_do_not_matter", test_unique), &
                  new_unittest("rounding_moves_them_by_rounding", test_steady), &
                  new_unittest("a_zero_block_is_left_alone", test_zero_block) &
                  ]
   end subroutine collect_mqc_settled_vectors

   subroutine test_unique(error)
      !! Turned about in every degenerate set, the same vectors come back, and
      !! they are orthonormal vectors of the span that went in
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: first(N, N), second(N, N), start(N, N), unit(N, N)
      integer :: i

      start = reflection()
      first = start
      call settle_vectors(first, VALUES, 1.0e-9_dp)
      second = start
      second(:, 1) = -second(:, 1)
      call turn(second(:, 2:3), 0.7_dp)
      second(:, 3) = -second(:, 3)
      call turn(second(:, 4:5), 1.9_dp)
      call turn(second(:, 5:6), -0.4_dp)
      call settle_vectors(second, VALUES, 1.0e-9_dp)
      call check(error, maxval(abs(first - second)) < 1.0e-12_dp, &
                 "the vectors that come out depend on those that went in")
      if (allocated(error)) return

      unit = 0.0_dp
      do i = 1, N
         unit(i, i) = 1.0_dp
      end do
      call check(error, maxval(abs(matmul(transpose(first), first) - unit)) < 1.0e-12_dp, &
                 "they should stay orthonormal")
      if (allocated(error)) return
      call check(error, maxval(abs(projector(first(:, 2:3)) - projector(start(:, 2:3)))) &
                 < 1.0e-12_dp, "and span what the pair spanned")
      if (allocated(error)) return
      call check(error, maxval(abs(projector(first(:, 4:6)) - projector(start(:, 4:6)))) &
                 < 1.0e-12_dp, "and what the three did")
   end subroutine test_unique

   subroutine test_steady(error)
      !! A change of 1e-13 in what goes in is no more than some 1e-11 in what
      !! comes out: no sign and no mixture turns on it
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: first(N, N), second(N, N)
      integer :: i, j

      first = reflection()
      do j = 1, N
         do i = 1, N
            second(i, j) = first(i, j) + 1.0e-13_dp*sin(real(7*i + 3*j, dp))
         end do
      end do
      call settle_vectors(first, VALUES, 1.0e-9_dp)
      call settle_vectors(second, VALUES, 1.0e-9_dp)
      call check(error, maxval(abs(first - second)) < 1.0e-11_dp, &
                 "rounding of the input was amplified")
   end subroutine test_steady

   subroutine test_zero_block(error)
      !! Vectors that are all zero have nothing to choose by
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: nothing(N, 2)

      nothing = 0.0_dp
      call settle_vectors(nothing, [1.0_dp, 1.0_dp], 1.0e-9_dp)
      call check(error, maxval(abs(nothing)) <= 0.0_dp, "zeros should stay zeros")
   end subroutine test_zero_block

   pure function reflection() result(q)
      !! An orthogonal matrix without a zero in it
      real(dp) :: q(N, N)

      real(dp) :: v(N)
      integer :: i, j

      v = [(cos(real(i, dp)), i=1, N)]
      v = v/norm2(v)
      do j = 1, N
         do i = 1, N
            q(i, j) = merge(1.0_dp, 0.0_dp, i == j) - 2.0_dp*v(i)*v(j)
         end do
      end do
   end function reflection

   pure function projector(set) result(p)
      real(dp), intent(in) :: set(:, :)
      real(dp) :: p(size(set, 1), size(set, 1))

      p = matmul(set, transpose(set))
   end function projector

   subroutine turn(pair, angle)
      !! Two vectors rotated into one another
      real(dp), intent(inout) :: pair(:, :)
      real(dp), intent(in) :: angle

      real(dp) :: first(size(pair, 1))

      first = pair(:, 1)
      pair(:, 1) = cos(angle)*first + sin(angle)*pair(:, 2)
      pair(:, 2) = cos(angle)*pair(:, 2) - sin(angle)*first
   end subroutine turn

end module test_mqc_settled_vectors

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_settled_vectors, only: collect_mqc_settled_vectors
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_settled_vectors", collect_mqc_settled_vectors)]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if
end program tester
