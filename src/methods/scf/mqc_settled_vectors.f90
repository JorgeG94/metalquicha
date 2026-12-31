!! Eigenvectors that do not depend on how the arithmetic was rounded
module mqc_settled_vectors
   !! A sign for every eigenvector and a basis for every degenerate set of them,
   !! chosen by a rule and not by the diagonaliser.
   !!
   !! An eigenvector is defined up to its sign, and those of one eigenvalue up
   !! to a rotation among themselves.
   ! What a diagonaliser returns there is decided by the last bits of the
   ! matrix, so by the order a threaded sum was added up in. Nothing linear in
   ! them minds. A search that adds one to another direction, or follows one of
   ! two that are equally good, ends somewhere else.
   use pic_types, only: dp
   implicit none
   private

   public :: settle_vectors
   public :: generic_direction

   integer, parameter :: SPARE = 8
      !! Directions tried beyond the size of a set
   real(dp), parameter :: LEAST_PART = 1.0e-3_dp
      !! Of a direction that a set has to hold for it to choose a vector: well
      !! above what rounding leaves of a part that is zero

contains

   subroutine settle_vectors(vectors, values, tolerance)
      !! Turn each degenerate set of vectors into the one basis of its span that
      !! a list of fixed directions gives, and a single vector to the sign
      !!
      !! The first vector of a set is what the set holds of the first direction,
      !! the second what is left of the second, and so on. It changes with the
      !! span and not with the vectors that came in.
      real(dp), intent(inout) :: vectors(:, :)
         !! One in each column. A set has to be orthonormal in some metric, which
         !! it stays; which one does not matter.
      real(dp), intent(in) :: values(:)      !! Ascending, one for each column
      real(dp), intent(in) :: tolerance
         !! Two neighbouring values no further apart than this are one

      integer :: first, last, n

      n = size(values)
      first = 1
      do while (first <= n)
         last = first
         do while (last < n)
            if (values(last + 1) - values(last) > tolerance) exit
            last = last + 1
         end do
         call settle_set(vectors(:, first:last))
         first = last + 1
      end do
   end subroutine settle_vectors

   subroutine settle_set(set)
      !! One degenerate set
      real(dp), intent(inout) :: set(:, :)

      real(dp) :: turn(size(set, 2), size(set, 2)), part(size(set, 2))
      real(dp) :: length
      integer :: k, m, found, pass

      m = size(set, 2)
      turn = 0.0_dp
      found = 0
      do k = 1, m + SPARE
         if (found == m) exit
         part = matmul(generic_direction(size(set, 1), k), set)
         length = norm2(part)
         if (length <= 0.0_dp) cycle
         do pass = 1, 2
            part = part - matmul(turn(:, 1:found), matmul(part, turn(:, 1:found)))
         end do
         ! Little left is little of the direction and much of the rounding.
         if (norm2(part) <= LEAST_PART*max(length, 1.0_dp/sqrt(real(size(set, 1), dp)))) cycle
         found = found + 1
         turn(:, found) = part/norm2(part)
      end do
      if (found == m) set = matmul(set, turn)
   end subroutine settle_set

   pure function generic_direction(n, which) result(direction)
      !! A normalised vector with a part in every symmetry, another for each
      !! `which`
      integer, intent(in) :: n, which
      real(dp) :: direction(n)

      integer :: l

      do l = 1, n
         direction(l) = sin((real(which, dp) + 1.7_dp)*1.234_dp*real(l, dp) &
                            + real(which*which, dp)) &
                        + 0.3_dp*cos((2.1_dp + real(which, dp))*real(l, dp))
      end do
      direction = direction/norm2(direction)
   end function generic_direction

end module mqc_settled_vectors
