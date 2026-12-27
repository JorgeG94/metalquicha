!! A Hessian that costs much to apply, beside one that is at hand and lies above it
module mqc_lowest_curvature
   !! The first is the orbital Hessian of an energy whose CI is solved again for
   !! every rotation, and the second the one at a fixed CI vector.
   !! `softest_curvature` is a Davidson search for the first one's lowest
   !! eigenvector. `lowering_t` makes the second more like the first out of what
   !! the steps of an optimisation have shown of it.
   use pic_types, only: dp
   use pic_blas_interfaces, only: pic_gemm, pic_gemv
   use pic_io, only: to_char
   use pic_lapack_interfaces, only: pic_syev, pic_syevd
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_orbital_rotation, only: rotation_hessian_t, level_shifted_step, SADDLE_CURVATURE
   use mqc_settled_vectors, only: generic_direction
   implicit none
   private

   public :: curvature_t
   public :: lowering_t
   public :: turned_hessian_t
   public :: softest_curvature
   public :: softest_by_turns

   integer, parameter :: GIVEN_UP_AT = 80
      !! Products with the Hessian before the search is given up
   integer, parameter :: PROBES = 2
      !! Generic directions the mode found is held against before it is believed
   real(dp), parameter :: STILL_TO_FALL = 2.0e-6_dp
      !! What the eigenvalue may still fall by, in hartree per radian squared
   real(dp), parameter :: SHARE_TO_FALL(3) = [1.0e-3_dp, 0.05_dp, 0.05_dp]
      !! The same as a share of the eigenvalue, where that is more, for the
      !! lowest and for those above it
   ! At 0.02 and for the lowest alone it stopped on modes of the molecule's
   ! symmetry: 0.0972 for 0.0676 in CF2, 0.0544 for 0.0473 in water. A mode of
   ! another symmetry is in the residual, and small there to begin with.
   real(dp), parameter :: BEYOND_DOUBT = 0.1_dp
      !! The same where the eigenvalue is negative, which more of the search
      !! only makes more so
   real(dp), parameter :: LEAST_DIVISOR = 1.0e-3_dp
      !! Smallest curvature of the Hessian at hand a residual is divided by
   real(dp), parameter :: ALREADY_SPANNED = 1.0e-8_dp
      !! Length left of a direction that is rounding

   type :: curvature_t
      !! What the search found
      real(dp) :: lowest = 0.0_dp
         !! The lowest curvature if `settled`, a bound from above otherwise. Its
         !! sign is what the search is for: beside another mode that lies close,
         !! a positive one can be some per cent too high.
      real(dp), allocatable :: mode(:)   !! (n_param), normalised
      logical :: settled = .false.
         !! Whether nothing lower was in sight when the search ended, or `lowest`
         !! is below `SADDLE_CURVATURE` for certain
      integer :: products = 0            !! With the Hessian
   contains
      procedure :: destroy => curvature_destroy
   end type curvature_t

   type, abstract, extends(rotation_hessian_t) :: turned_hessian_t
      !! A Hessian whose products are differences of the gradient at orbitals
      !! turned a little
      logical :: one_way = .false.
         !! Turn them one way and not the other: half the cost, and wrong by half
         !! the turn times the third derivative
      logical :: unsolved = .false.
         !! A gradient that was asked for is not the energy's
   end type turned_hessian_t

   real(dp), parameter :: CLEARLY_UP = 0.01_dp
      !! A lowest curvature that turns one way are enough to be sure of the sign
      !! of. What they miss is some thousandths.

   integer, parameter :: REMEMBERED = 12
      !! Steps a `lowering_t` goes by
   real(dp), parameter :: SHORT_STEP = 0.03_dp
      !! Largest element of a step, in radians, that says what the Hessian is
      !! where it was taken from.
   ! Longer ones have more of the third order in them than of what the CI
   ! vector's response is.
   real(dp), parameter :: SAID_ALREADY = 1.0e-3_dp
      !! Eigenvalue of what the steps say of one another, over the largest, under
      !! which a combination of them says nothing

   type :: lowering_t
      !! By how much one Hessian is under another, from steps that were taken
      !!
      !! With `W` the difference, positive, and `S` the steps, it is taken for
      !! `W S (S^T W S)^-1 S^T W`: right along the steps, and nowhere more than `W`.
      !! So what is left is above the lower Hessian and under the other.
      integer :: n = 0
      real(dp), allocatable :: steps(:, :)   !! (n_param, REMEMBERED), normalised
      real(dp), allocatable :: less(:, :)    !! `W` times each
   contains
      procedure :: remember => lowering_remember
      procedure :: lower => lowering_lower
      procedure :: step_anew => lowering_step_anew
      procedure :: destroy => lowering_destroy
   end type lowering_t

contains

   subroutine curvature_destroy(this)
      !! Give back the mode; nothing is `settled` after it
      class(curvature_t), intent(inout) :: this

      if (allocated(this%mode)) deallocate (this%mode)
      this%settled = .false.
   end subroutine curvature_destroy

   subroutine lowering_destroy(this)
      !! Give back the steps remembered
      class(lowering_t), intent(inout) :: this

      if (allocated(this%steps)) deallocate (this%steps)
      if (allocated(this%less)) deallocate (this%less)
      this%n = 0
   end subroutine lowering_destroy

   subroutine lowering_remember(this, step, less, longest)
      !! One more step, in place of the oldest where there are enough, unless it
      !! was too long to say anything
      class(lowering_t), intent(inout) :: this
      real(dp), intent(in) :: step(:)   !! (n_param)
      real(dp), intent(in) :: less(:)
         !! (n_param), what the Hessian at hand makes of it less what the gradient
         !! did change by
      real(dp), intent(in) :: longest   !! Largest element of the rotation, radians

      real(dp) :: length

      length = norm2(step)
      if (length <= tiny(1.0_dp) .or. longest >= SHORT_STEP) return
      if (.not. allocated(this%steps)) then
         allocate (this%steps(size(step), REMEMBERED), this%less(size(step), REMEMBERED))
         this%n = 0
      end if
      if (this%n == REMEMBERED) then
         this%steps(:, :REMEMBERED - 1) = this%steps(:, 2:)
         this%less(:, :REMEMBERED - 1) = this%less(:, 2:)
         this%n = REMEMBERED - 1
      end if
      this%n = this%n + 1
      this%steps(:, this%n) = step/length
      this%less(:, this%n) = less/length
   end subroutine lowering_remember

   subroutine lowering_lower(this, hessian, error)
      !! Take it off a Hessian
      class(lowering_t), intent(in) :: this
      real(dp), intent(inout) :: hessian(:, :)   !! (n_param, n_param)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: between(:, :), values(:), along(:, :)
      integer :: info, k, first

      if (error%has_error() .or. this%n == 0) return
      between = matmul(transpose(this%steps(:, :this%n)), this%less(:, :this%n))
      between = 0.5_dp*(between + transpose(between))
      allocate (values(this%n))
      call pic_syev(between, values, jobz="V", uplo="U", info=info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "what the steps say of the orbital Hessian could "// &
                        "not be diagonalized (info = "//to_char(info)//")")
         return
      end if
      if (values(this%n) <= 0.0_dp) return
      first = findloc(values > SAID_ALREADY*values(this%n), .true., dim=1)
      along = matmul(this%less(:, :this%n), between(:, first:))
      do k = 1, size(along, 2)
         along(:, k) = along(:, k)/sqrt(values(first + k - 1))
      end do
      call pic_gemm(along, along, hessian, transb="T", alpha=-1.0_dp, beta=1.0_dp)
   end subroutine lowering_lower

   subroutine lowering_step_anew(this, hessian, gradient, escape, step, lowest, predicted, error)
      !! The step on the Hessian at hand alone, once one on the lowered was refused
      !!
      !! What the steps had said is forgotten.
      ! Kept, it would have the next step refused as well, or shape it again
      ! after this one.
      class(lowering_t), intent(inout) :: this
      real(dp), intent(in) :: hessian(:, :)   !! (n_param, n_param), not lowered
      real(dp), intent(in) :: gradient(:)     !! (n_param)
      real(dp), intent(in) :: escape
      real(dp), allocatable, intent(out) :: step(:)
      real(dp), intent(out) :: lowest, predicted   !! These four as `level_shifted_step`
      type(error_t), intent(inout) :: error

      this%n = 0
      call level_shifted_step(hessian, gradient, escape, step, lowest, predicted, error)
   end subroutine lowering_step_anew

   subroutine softest_by_turns(hessian, near, found, known, error)
      !! `softest_curvature` where turning the orbitals one way is half the cost
      !!
      !! One way first, and the mode found both ways. That settles it unless one
      !! of the two values is close to zero or on the other side of it.
      ! The search one way ends early on a mode that it finds going down, and
      ! has not seen the others then.
      class(turned_hessian_t), intent(inout) :: hessian
      real(dp), intent(in) :: near(:, :)       !! As `softest_curvature`
      type(curvature_t), intent(out) :: found
      logical, intent(out) :: known
         !! Whether the sign of `found%lowest` can be relied on
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: image(:)
      real(dp) :: one_way

      known = .false.
      if (error%has_error()) return
      hessian%unsolved = .false.
      hessian%one_way = .true.
      call softest_curvature(hessian, near, found, error)
      hessian%one_way = .false.
      if (error%has_error()) return
      one_way = found%lowest
      allocate (image(size(found%mode)))
      call hessian%apply(found%mode, image, error)
      if (error%has_error()) return
      found%lowest = dot_product(found%mode, image)
      if (.not. found%settled .or. (min(one_way, found%lowest) < CLEARLY_UP .and. &
                                    found%lowest >= SADDLE_CURVATURE)) then
         call softest_curvature(hessian, near, found, error)
      end if
      known = found%settled .and. .not. hessian%unsolved
   end subroutine softest_by_turns

   subroutine softest_curvature(hessian, near, found, error, most_products)
      !! The lowest eigenvalue of `hessian` and its vector
      class(rotation_hessian_t), intent(inout) :: hessian
         !! Its products need not be symmetric: what they are not is averaged away
      real(dp), intent(in) :: near(:, :)
         !! (n_param, n_param), symmetric, the Hessian at hand
      type(curvature_t), intent(out) :: found
      type(error_t), intent(inout) :: error
      integer, intent(in), optional :: most_products   !! `GIVEN_UP_AT` if absent

      real(dp), allocatable :: modes(:, :), values(:), basis(:, :), image(:, :)
      real(dp), allocatable :: small(:, :), ritz(:), residual(:), direction(:), along(:)
      real(dp) :: to_fall, length
      logical :: converged
      integer :: n_param, most, n, probes_left, generic, pass, j, k, info

      if (error%has_error()) return
      n_param = size(near, 1)
      allocate (found%mode(n_param), source=0.0_dp)
      if (n_param == 0) then
         found%settled = .true.
         return
      end if
      most = GIVEN_UP_AT
      if (present(most_products)) most = most_products
      most = min(most, n_param)

      allocate (values(n_param), along(n_param), direction(n_param))
      modes = near
      call pic_syevd(modes, values, jobz="V", uplo="U", info=info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "the orbital Hessian could not be diagonalized "// &
                        "(info = "//to_char(info)//")")
         return
      end if
      allocate (basis(n_param, most), image(n_param, most))

      ! A generic direction has a part in every symmetry, and dividing it by the
      ! Hessian at hand leaves mostly what is soft.
      generic = 1
      probes_left = PROBES
      residual = generic_direction(n_param, generic)
      found%lowest = 0.0_dp
      n = 0
      do
         call pic_gemv(modes, residual, along, trans_a="T")
         along = along/max(values - min(found%lowest, 0.0_dp), LEAST_DIVISOR)
         call pic_gemv(modes, along, direction)
         direction = direction/max(norm2(direction), tiny(1.0_dp))
         do pass = 1, 2
            do j = 1, n
               direction = direction - dot_product(basis(:, j), direction)*basis(:, j)
            end do
         end do
         length = norm2(direction)
         if (length < ALREADY_SPANNED) then
            found%settled = .true.
            exit
         end if
         n = n + 1
         basis(:, n) = direction/length
         call hessian%apply(basis(:, n), image(:, n), error)
         found%products = found%products + 1
         if (error%has_error()) return

         small = matmul(transpose(basis(:, :n)), image(:, :n))
         small = 0.5_dp*(small + transpose(small))
         if (allocated(ritz)) deallocate (ritz)
         allocate (ritz(n))
         call pic_syev(small, ritz, jobz="V", uplo="U", info=info)
         if (info /= 0) then
            call error%set(ERROR_VALIDATION, "the softest rotation could not be found (info = "// &
                           to_char(info)//")")
            return
         end if
         found%lowest = ritz(1)
         found%mode = matmul(basis(:, :n), small(:, 1))
         if (n == n_param) then
            found%settled = .true.
            exit
         end if

         ! What each has to fall yet is taken to second order by the Hessian at
         ! hand. The search goes on with the lowest that has too much.
         converged = .true.
         do k = 1, min(n, size(SHARE_TO_FALL))
            direction = matmul(basis(:, :n), small(:, k))
            residual = matmul(image(:, :n), small(:, k)) - ritz(k)*direction
            call pic_gemv(modes, residual, along, trans_a="T")
            to_fall = sum(along**2/max(values - ritz(k), LEAST_DIVISOR))
            if (k == 1 .and. n > 1 .and. ritz(1) < SADDLE_CURVATURE .and. &
                to_fall < BEYOND_DOUBT*abs(ritz(1))) then
               found%settled = .true.
               return
            end if
            converged = to_fall <= max(STILL_TO_FALL, SHARE_TO_FALL(k)*abs(ritz(k)))
            if (.not. converged) exit
         end do
         if (converged) then
            if (probes_left == 0) then
               found%settled = .true.
               exit
            end if
            probes_left = probes_left - 1
            generic = generic + 1
            residual = generic_direction(n_param, generic)
         end if
         if (n == most) exit
      end do
   end subroutine softest_curvature

end module mqc_lowest_curvature
