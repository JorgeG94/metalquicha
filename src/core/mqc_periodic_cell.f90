!! The box a periodic system repeats in
module mqc_periodic_cell
   !! Lattice vectors, and which copy of a point is nearest to another.
   use pic_types, only: dp
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_physical_constants, only: PI
   implicit none
   private

   public :: periodic_cell_t

   real(dp), parameter :: SMALLEST_VOLUME = 1.0e-3_dp
      !! Bohr^3. Vectors spanning less than this lie in a plane.

   type :: periodic_cell_t
      !! Three lattice vectors, or no cell at all
      logical :: active = .false.          !! False for a system with no boundaries
      real(dp) :: vectors(3, 3) = 0.0_dp   !! One lattice vector per column, Bohr
      real(dp) :: inverse(3, 3) = 0.0_dp   !! Takes a Cartesian vector to fractions of the columns
   contains
      procedure :: set => cell_set
      procedure :: set_from_numbers => cell_set_from_numbers
      procedure :: scale => cell_scale
      procedure :: volume => cell_volume
      procedure :: smallest_width => cell_smallest_width
      procedure :: nearest_image => cell_nearest_image
      procedure :: shift => cell_shift
   end type periodic_cell_t

contains

   subroutine cell_set(this, vectors, error)
      !! Take three lattice vectors, refusing three that enclose nothing
      class(periodic_cell_t), intent(inout) :: this
      real(dp), intent(in) :: vectors(3, 3)   !! One per column, Bohr
      type(error_t), intent(inout) :: error

      real(dp) :: determinant

      determinant = dot_product(vectors(:, 1), cross(vectors(:, 2), vectors(:, 3)))
      if (.not. abs(determinant) > SMALLEST_VOLUME) then
         call error%set(ERROR_VALIDATION, "the cell has no volume: its three vectors lie in "// &
                        "one plane")
         return
      end if

      this%active = .true.
      this%vectors = vectors
      this%inverse(1, :) = cross(vectors(:, 2), vectors(:, 3))/determinant
      this%inverse(2, :) = cross(vectors(:, 3), vectors(:, 1))/determinant
      this%inverse(3, :) = cross(vectors(:, 1), vectors(:, 2))/determinant
   end subroutine cell_set

   subroutine cell_set_from_numbers(this, values, to_bohr, error)
      !! The cell a deck describes
      !!
      !! Three numbers are the edges of a rectangular box. Six are the edges and
      !! the angles alpha, beta and gamma in degrees, with the first vector along
      !! x and the second in the xy plane. Nine are the three vectors, one after
      !! the other.
      class(periodic_cell_t), intent(inout) :: this
      real(dp), intent(in) :: values(:)
      real(dp), intent(in) :: to_bohr   !! What a length is multiplied by
      type(error_t), intent(inout) :: error

      real(dp) :: vectors(3, 3), cosine(3)
      real(dp) :: sine_gamma, height

      vectors = 0.0_dp
      select case (size(values))
      case (3, 6)
         if (any(values <= 0.0_dp)) then
            call error%set(ERROR_VALIDATION, "every edge and angle of the cell has to be positive")
            return
         end if
         cosine = 0.0_dp
         if (size(values) == 6) then
            if (any(values(4:6) >= 180.0_dp)) then
               call error%set(ERROR_VALIDATION, "the cell's angles are in degrees and below 180")
               return
            end if
            cosine = cos(values(4:6)*PI/180.0_dp)
            ! The cosine of a right angle comes out as 6e-17, which would leave a
            ! rectangular box not quite rectangular.
            where (abs(cosine) < 1.0e-14_dp) cosine = 0.0_dp
         end if
         sine_gamma = sqrt(1.0_dp - cosine(3)**2)
         vectors(1, 1) = values(1)
         vectors(1:2, 2) = values(2)*[cosine(3), sine_gamma]
         vectors(1, 3) = cosine(2)
         vectors(2, 3) = (cosine(1) - cosine(2)*cosine(3))/sine_gamma
         height = 1.0_dp - vectors(1, 3)**2 - vectors(2, 3)**2
         if (height <= 0.0_dp) then
            call error%set(ERROR_VALIDATION, "no cell has these three angles")
            return
         end if
         vectors(3, 3) = sqrt(height)
         vectors(:, 3) = values(3)*vectors(:, 3)
      case (9)
         vectors = reshape(values, [3, 3])
      case default
         call error%set(ERROR_VALIDATION, "a cell is 3 numbers (edges), 6 (edges and angles) "// &
                        "or 9 (three vectors)")
         return
      end select

      call this%set(vectors*to_bohr, error)
   end subroutine cell_set_from_numbers

   pure subroutine cell_scale(this, factor)
      !! Stretch every vector by one factor, the angles kept
      class(periodic_cell_t), intent(inout) :: this
      real(dp), intent(in) :: factor

      this%vectors = this%vectors*factor
      this%inverse = this%inverse/factor
   end subroutine cell_scale

   pure function cell_volume(this) result(volume)
      !! Bohr^3
      class(periodic_cell_t), intent(in) :: this
      real(dp) :: volume

      volume = abs(dot_product(this%vectors(:, 1), cross(this%vectors(:, 2), this%vectors(:, 3))))
   end function cell_volume

   pure function cell_smallest_width(this) result(width)
      !! Shortest distance between two opposite faces, Bohr
      class(periodic_cell_t), intent(in) :: this
      real(dp) :: width

      integer :: k

      width = huge(1.0_dp)
      do k = 1, 3
         width = min(width, 1.0_dp/norm2(this%inverse(k, :)))
      end do
   end function cell_smallest_width

   pure function cell_nearest_image(this, separation) result(image)
      !! The lattice translation that makes a separation shortest
      !!
      !! `separation + shift(image)` is the nearest copy. Exact when that copy is
      !! within half the smallest width, where there is only one; further out, in
      !! a skewed cell, another copy may be nearer than the one returned.
      class(periodic_cell_t), intent(in) :: this
      real(dp), intent(in) :: separation(3)   !! Bohr
      integer :: image(3)

      image = -nint(matmul(this%inverse, separation))
   end function cell_nearest_image

   pure function cell_shift(this, image) result(shift)
      !! The Cartesian vector of a lattice translation, Bohr
      class(periodic_cell_t), intent(in) :: this
      integer, intent(in) :: image(3)
      real(dp) :: shift(3)

      shift = matmul(this%vectors, real(image, dp))
   end function cell_shift

   pure function cross(a, b) result(c)
      real(dp), intent(in) :: a(3), b(3)
      real(dp) :: c(3)

      c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
   end function cross

end module mqc_periodic_cell
