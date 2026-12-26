!! Molecules that move without changing shape
module mqc_md_rigid
   !! The coordinates and velocities of the atoms are all the state there is:
   !! where a body is, which way it is turned, and how fast it does both are read
   !! from them at each call. Nothing has to go in a restart file, and a body
   !! cannot come apart, since its atoms are put back in their places every step.
   !!
   !! The free motion is the symmetric splitting of A. Dullweber, B. Leimkuhler
   !! and R. McLachlan, J. Chem. Phys. 107, 5840 (1997): turns about the
   !! principal axes one at a time, which is symplectic and reversible and keeps
   !! the angular momentum exactly. Atomic units.
   use pic_types, only: dp
   use pic_io, only: to_char
   use pic_lapack_interfaces, only: pic_syev
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_math_utils, only: cross_product
   implicit none
   private

   public :: rigid_bodies_t

   real(dp), parameter :: COLLINEAR = 1.0e-8_dp
      !! Smallest principal moment over the largest, below which a body is a line

   type :: rigid_bodies_t
      !! The shapes and masses of the bodies a system is made of
      integer :: n = 0                          !! Bodies. Zero: the atoms are free
      integer, allocatable :: first(:)
         !! (n + 1) where each body starts in `atoms`; the last is one past the end
      integer, allocatable :: atoms(:)          !! Atom indices, 1-based, body by body
      real(dp), allocatable :: atom_mass(:)     !! In the order of `atoms`
      real(dp), allocatable :: mass(:)          !! (n)
      real(dp), allocatable :: arms(:, :)
         !! (3, size(atoms)) from the centre of mass, along the principal axes, Bohr
      real(dp), allocatable :: moments(:, :)
         !! (3, n) principal moments of inertia; zero for a single atom
      integer, allocatable :: corners(:, :)
         !! (3, n) positions in `atoms` of three atoms that fix the orientation;
         !! zero for a single atom
   contains
      procedure :: set => bodies_set
      procedure :: destroy => bodies_destroy
      procedure :: degrees_of_freedom => bodies_degrees_of_freedom
      procedure :: project => bodies_project
      procedure :: drift => bodies_drift
      procedure, private :: locate => bodies_locate
      procedure, private :: move_atoms => bodies_move_atoms
   end type rigid_bodies_t

contains

   subroutine bodies_set(this, sizes, members, masses, coordinates, error)
      !! Take the shapes the bodies have at `coordinates`
      !!
      !! Refuses an atom in no body or in two, and a body of two atoms or of
      !! atoms on one line, whose turn about its own axis the atoms do not show.
      class(rigid_bodies_t), intent(inout) :: this
      integer, intent(in) :: sizes(:)           !! Atoms in each body
      integer, intent(in) :: members(:, :)      !! (max size, n) atom indices, 0-based
      real(dp), intent(in) :: masses(:)         !! (n_atoms)
      real(dp), intent(in) :: coordinates(:, :)  !! (3, n_atoms), Bohr
      type(error_t), intent(inout) :: error

      integer :: uses(size(masses))
      integer :: b, i, n, at

      call this%destroy()
      n = size(sizes)
      uses = 0
      do b = 1, n
         do i = 1, sizes(b)
            at = members(i, b) + 1
            if (at >= 1 .and. at <= size(masses)) uses(at) = uses(at) + 1
         end do
      end do
      if (any(uses /= 1) .or. sum(sizes) /= size(masses)) then
         call error%set(ERROR_VALIDATION, "dynamics of rigid fragments needs every atom in "// &
                        "exactly one fragment.")
         return
      end if

      allocate (this%first(n + 1), this%atoms(size(masses)), this%atom_mass(size(masses)))
      allocate (this%mass(n), this%arms(3, size(masses)), this%moments(3, n), this%corners(3, n))
      this%first(1) = 1
      do b = 1, n
         this%first(b + 1) = this%first(b) + sizes(b)
         this%atoms(this%first(b):this%first(b + 1) - 1) = members(1:sizes(b), b) + 1
      end do
      this%atom_mass = masses(this%atoms)

      do b = 1, n
         associate (from => this%first(b), to => this%first(b + 1) - 1)
            call find_shape(coordinates(:, this%atoms(from:to)), this%atom_mass(from:to), &
                            this%mass(b), this%arms(:, from:to), this%moments(:, b), &
                            this%corners(:, b), error)
            if (error%has_error()) then
               call error%set(ERROR_VALIDATION, "fragment "//to_char(b)//" cannot move as a "// &
                              "rigid body: "//error%get_message())
               return
            end if
            if (sizes(b) > 1) this%corners(:, b) = this%corners(:, b) + from - 1
         end associate
      end do
      this%n = n
   end subroutine bodies_set

   pure subroutine bodies_destroy(this)
      !! Leave the atoms free, and release the arrays
      class(rigid_bodies_t), intent(inout) :: this

      this%n = 0
      if (allocated(this%first)) deallocate (this%first)
      if (allocated(this%atoms)) deallocate (this%atoms)
      if (allocated(this%atom_mass)) deallocate (this%atom_mass)
      if (allocated(this%mass)) deallocate (this%mass)
      if (allocated(this%arms)) deallocate (this%arms)
      if (allocated(this%moments)) deallocate (this%moments)
      if (allocated(this%corners)) deallocate (this%corners)
   end subroutine bodies_destroy

   subroutine find_shape(points, masses, mass, arms, moments, corners, error)
      !! One body's arms along its principal axes, and what they weigh
      real(dp), intent(in) :: points(:, :)      !! (3, n_atoms), Bohr
      real(dp), intent(in) :: masses(:)
      real(dp), intent(out) :: mass
      real(dp), intent(out) :: arms(:, :)
      real(dp), intent(out) :: moments(3)
      integer, intent(out) :: corners(3)        !! Into `points`
      type(error_t), intent(inout) :: error

      real(dp) :: centre(3), axes(3, 3), inertia(3, 3)
      integer :: i, k, info

      mass = sum(masses)
      centre = matmul(points, masses)/mass
      arms = 0.0_dp
      moments = 0.0_dp
      corners = 0
      if (size(masses) == 1) return

      inertia = 0.0_dp
      do i = 1, size(masses)
         associate (arm => points(:, i) - centre)
            do k = 1, 3
               inertia(:, k) = inertia(:, k) - masses(i)*arm*arm(k)
               inertia(k, k) = inertia(k, k) + masses(i)*dot_product(arm, arm)
            end do
         end associate
      end do
      axes = inertia
      call pic_syev(axes, moments, "V", "U", info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "its moments of inertia could not be found.")
         return
      end if
      if (moments(1) <= COLLINEAR*moments(3)) then
         call error%set(ERROR_VALIDATION, "its atoms lie on one line.")
         return
      end if
      axes(:, 3) = cross_product(axes(:, 1), axes(:, 2))
      do i = 1, size(masses)
         arms(:, i) = matmul(points(:, i) - centre, axes)
      end do
      corners = choose_corners(arms)
   end subroutine find_shape

   pure function choose_corners(points) result(corners)
      !! The first atom, the one farthest from it, and the one farthest from
      !! the line through both
      real(dp), intent(in) :: points(:, :)
      integer :: corners(3)

      real(dp) :: line(3)
      real(dp) :: reach, best
      integer :: i

      corners = 1
      best = -1.0_dp
      do i = 2, size(points, 2)
         reach = norm2(points(:, i) - points(:, 1))
         if (reach > best) then
            best = reach
            corners(2) = i
         end if
      end do
      line = points(:, corners(2)) - points(:, 1)
      best = -1.0_dp
      do i = 2, size(points, 2)
         reach = norm2(cross_product(line, points(:, i) - points(:, 1)))
         if (reach > best) then
            best = reach
            corners(3) = i
         end if
      end do
   end function choose_corners

   pure function bodies_degrees_of_freedom(this) result(ndof)
      !! Six a body, three for a single atom. The centre of mass is counted.
      class(rigid_bodies_t), intent(in) :: this
      integer :: ndof

      ndof = 3*this%n + 3*count(this%corners(1, :) > 0)
   end function bodies_degrees_of_freedom

   pure subroutine bodies_project(this, coordinates, velocities)
      !! The nearest velocities that deform no body
      !!
      !! Nearest weighted by mass, so each body keeps its momentum and its
      !! angular momentum: a change made atom by atom from a force acts as that
      !! force and its torque, and one drawn thermally stays thermal.
      class(rigid_bodies_t), intent(in) :: this
      real(dp), intent(in) :: coordinates(:, :)       !! (3, n_atoms)
      real(dp), intent(inout) :: velocities(:, :)     !! (3, n_atoms)

      real(dp) :: centre(3), velocity(3), axes(3, 3), momentum(3)
      integer :: b

      do b = 1, this%n
         if (this%corners(1, b) == 0) cycle
         call this%locate(b, coordinates, velocities, centre, velocity, axes, momentum)
         call this%move_atoms(b, velocity, axes, momentum, velocities)
      end do
   end subroutine bodies_project

   pure subroutine bodies_drift(this, coordinates, velocities, dt)
      !! Free motion over `dt`: straight on, and turning
      class(rigid_bodies_t), intent(in) :: this
      real(dp), intent(inout) :: coordinates(:, :)    !! (3, n_atoms)
      real(dp), intent(inout) :: velocities(:, :)     !! (3, n_atoms)
      real(dp), intent(in) :: dt

      real(dp) :: centre(3), velocity(3), axes(3, 3), momentum(3)
      integer :: b, i

      do b = 1, this%n
         if (this%corners(1, b) == 0) then
            associate (atom => this%atoms(this%first(b)))
               coordinates(:, atom) = coordinates(:, atom) + dt*velocities(:, atom)
            end associate
            cycle
         end if
         call this%locate(b, coordinates, velocities, centre, velocity, axes, momentum)
         centre = centre + dt*velocity
         associate (moments => this%moments(:, b))
            call turn(1, 0.5_dp*dt, moments, axes, momentum)
            call turn(2, 0.5_dp*dt, moments, axes, momentum)
            call turn(3, dt, moments, axes, momentum)
            call turn(2, 0.5_dp*dt, moments, axes, momentum)
            call turn(1, 0.5_dp*dt, moments, axes, momentum)
         end associate
         do i = this%first(b), this%first(b + 1) - 1
            coordinates(:, this%atoms(i)) = centre + matmul(axes, this%arms(:, i))
         end do
         call this%move_atoms(b, velocity, axes, momentum, velocities)
      end do
   end subroutine bodies_drift

   pure subroutine turn(k, dt, moments, axes, momentum)
      !! Turn a body about its axis `k` alone, at the rate that axis has
      integer, intent(in) :: k
      real(dp), intent(in) :: dt
      real(dp), intent(in) :: moments(3)
      real(dp), intent(inout) :: axes(3, 3)     !! The principal axes, one per column
      real(dp), intent(inout) :: momentum(3)    !! Angular, along those axes

      real(dp) :: angle, c, s, along
      real(dp) :: held(3)
      integer :: i, j

      i = modulo(k, 3) + 1
      j = modulo(k + 1, 3) + 1
      angle = dt*momentum(k)/moments(k)
      c = cos(angle)
      s = sin(angle)
      held = axes(:, i)
      axes(:, i) = c*held + s*axes(:, j)
      axes(:, j) = c*axes(:, j) - s*held
      ! The momentum stays where it is in space.
      along = momentum(i)
      momentum(i) = c*along + s*momentum(j)
      momentum(j) = c*momentum(j) - s*along
   end subroutine turn

   pure subroutine bodies_locate(this, b, coordinates, velocities, centre, velocity, axes, momentum)
      !! Where a body of several atoms is and how it moves, from its atoms
      class(rigid_bodies_t), intent(in) :: this
      integer, intent(in) :: b
      real(dp), intent(in) :: coordinates(:, :), velocities(:, :)
      real(dp), intent(out) :: centre(3), velocity(3)   !! Of the centre of mass
      real(dp), intent(out) :: axes(3, 3)               !! Principal axes, one per column
      real(dp), intent(out) :: momentum(3)              !! Angular, along those axes

      integer :: i

      associate (corners => this%corners(:, b))
         axes = matmul(frame_of(coordinates(:, this%atoms(corners(1))), &
                                coordinates(:, this%atoms(corners(2))), &
                                coordinates(:, this%atoms(corners(3)))), &
                       transpose(frame_of(this%arms(:, corners(1)), this%arms(:, corners(2)), &
                                          this%arms(:, corners(3)))))
      end associate
      centre = 0.0_dp
      velocity = 0.0_dp
      momentum = 0.0_dp
      do i = this%first(b), this%first(b + 1) - 1
         centre = centre + this%atom_mass(i)*coordinates(:, this%atoms(i))
         velocity = velocity + this%atom_mass(i)*velocities(:, this%atoms(i))
         ! The arms are measured from the centre of mass, so its own velocity
         ! adds nothing to this.
         momentum = momentum + this%atom_mass(i) &
                    *cross_product(this%arms(:, i), matmul(velocities(:, this%atoms(i)), axes))
      end do
      centre = centre/this%mass(b)
      velocity = velocity/this%mass(b)
   end subroutine bodies_locate

   pure subroutine bodies_move_atoms(this, b, velocity, axes, momentum, velocities)
      !! The atoms' velocities, from the body's
      class(rigid_bodies_t), intent(in) :: this
      integer, intent(in) :: b
      real(dp), intent(in) :: velocity(3), axes(3, 3), momentum(3)
      real(dp), intent(inout) :: velocities(:, :)

      real(dp) :: rate(3)
      integer :: i

      rate = momentum/this%moments(:, b)
      do i = this%first(b), this%first(b + 1) - 1
         velocities(:, this%atoms(i)) = velocity + matmul(axes, cross_product(rate, this%arms(:, i)))
      end do
   end subroutine bodies_move_atoms

   pure function frame_of(origin, ahead, aside) result(frame)
      !! Right-handed axes three atoms define, one per column
      real(dp), intent(in) :: origin(3), ahead(3), aside(3)
      real(dp) :: frame(3, 3)

      frame(:, 1) = ahead - origin
      frame(:, 1) = frame(:, 1)/norm2(frame(:, 1))
      frame(:, 3) = cross_product(frame(:, 1), aside - origin)
      frame(:, 3) = frame(:, 3)/norm2(frame(:, 3))
      frame(:, 2) = cross_product(frame(:, 3), frame(:, 1))
   end function frame_of

end module mqc_md_rigid
