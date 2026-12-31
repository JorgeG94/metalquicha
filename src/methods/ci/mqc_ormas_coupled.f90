!! Orbital rotations and a restricted CI vector, changed together
module mqc_ormas_coupled
   !! The trust-region Newton step and the lowest curvature of an energy whose
   !! CI is solved again after every rotation, without solving a CI response
   !! for every rotation tried.
   !!
   !! Minimising over the orbitals and the CI vector as one set of variables, to
   !! second order, is Lengsfield's, J. Chem. Phys. 73, 382 (1980), and Werner
   !! and Meyer's, J. Chem. Phys. 73, 2342 (1980). That the products with the
   !! coupling can be made from transition densities and one-index transformed
   !! integrals is in Siegbahn, Almlof, Heiberg and Roos, J. Chem. Phys. 74, 2384
   !! (1981), and in Werner and Knowles, J. Chem. Phys. 82, 5053 (1985). The
   !! implementation is this repository's own.
   ! To second order in a rotation `k` and a change `x` of the CI vector,
   !
   !     E(k, x) = E + g.k + k.A k / 2 + 2 x.W k + x.(H - E) x
   !
   ! with `A` the orbital Hessian at a fixed vector and `W k = (V_k - <V_k>) c`,
   ! `V_k` the Hamiltonian differentiated along `k`. Minimised over all of `x`
   ! it is the energy the CI is solved again for, whose Hessian is
   ! `S = A - 2 W^T (H - E)^-1 W`. Here `x` is confined to a few vectors `X` and
   ! the minimum over it taken exactly there:
   !
   !     S_X = A - 2 (W^T X) (X^T (H - E) X)^-1 (X^T W)
   !
   ! over every rotation at once. `W^T x` is the orbital gradient of one
   ! transition density. The step, or the softest mode, `k` of `S_X` leaves a
   ! residual `r = W k + (H - E) x` in the CI equations alone, and `r` over the
   ! diagonal of `H - E` is the next vector of `X`. A round costs two
   ! Hamiltonian products and one density build.
   !
   ! `S_X` is above `S` for any `X`, so its lowest eigenvalue is an upper bound
   ! on the lowest curvature, and a negative one is a way down whatever `X` lacks.
   use pic_types, only: dp, int64
   use pic_blas_interfaces, only: pic_gemm, pic_gemv
   use pic_lapack_interfaces, only: pic_syevd
   use pic_io, only: to_char
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_ormas_memory, only: coupled_room
   use mqc_davidson, only: tall_combine, tall_dot, tall_fill, &
                           tall_largest, tall_normalize, &
                           tall_overlap, tall_remove, tall_rotate, tall_store
   use mqc_ormas_product, only: average_exchange
   use mqc_ormas_response, only: ormas_response_t
   use mqc_orbital_rotation, only: rotation_hessian_t, SADDLE_CURVATURE
   use mqc_settled_vectors, only: settle_vectors, generic_direction
   implicit none
   private

   public :: rotating_orbitals_t
   public :: coupled_step_t
   public :: coupled_newton_step
   public :: coupled_softest_mode

   integer, parameter :: MAX_ROUNDS = 300
      !! Rounds of one step, or of one search for the softest mode
   real(dp), parameter :: DIAGONAL_FLOOR = 1.0e-2_dp
      !! Smallest `<D|H|D> - E` a residual is divided by, in hartree
   real(dp), parameter :: ALREADY_SPANNED = 1.0e-10_dp
      !! Length left of a direction, over its own, that is rounding

   real(dp), parameter :: DEPENDENT = 1.0e-9_dp
      !! Eigenvalue of `H - E` over the basis, scaled to a diagonal of ones,
      !! that says a combination of its vectors is nothing

   real(dp), parameter :: SUSPICIOUS = 1.0e-3_dp
      !! Hartree. An eigenvalue of `H - E` over `X` this low is a state next to
      !! the one responding, and perhaps degenerate with it
   real(dp), parameter :: BELOW = -1.0e-6_dp
      !! Hartree. And one lower than this is a state below it
   real(dp), parameter :: PARTNER_COUPLING = 1.0e-5_dp
      !! Hartree per radian, as in `mqc_ormas_response`

   real(dp), parameter :: LEAST_CURVATURE = 1.0e-6_dp
      !! Hartree per radian squared. What the softest curvature is raised to
      !! where it is less.
   ! Below the softest real modes, which are 1e-5: a floor of 1e-3 made hundreds
   ! of steps of the way along one.
   real(dp), parameter :: RADIUS_PER_ELEMENT = 2.0_dp
      !! 2-norm a step may have for each radian its largest element may
   integer, parameter :: MAX_DRAWN_IN = 10
      !! Times the region is drawn in for that element
   integer, parameter :: SHIFT_HALVINGS = 60
      !! Halvings that place the shift of a step held to a radius

   real(dp), parameter :: SAME_CURVATURE = 1.0e-7_dp
      !! Hartree per radian squared between two curvatures that are one

   integer, parameter :: MODES = 3
      !! Lowest curvatures converged together
   ! They come close, and a search for one alone settles on another.
   integer, parameter :: EXPLORED = 2
      !! Of them, those a Newton step looks at in its first rounds
   real(dp), parameter :: CURVATURE_TOLERANCE = 1.0e-8_dp
      !! What an eigenvalue may still fall by, in hartree per radian squared
   real(dp), parameter :: CURVATURE_SHARE = 1.0e-3_dp
      !! The same as a share of the eigenvalue, where that is more

   type, abstract, extends(rotation_hessian_t) :: rotating_orbitals_t
      !! What the coupled equations ask of whoever holds the integrals
   contains
      procedure(integral_change_along), deferred :: integral_change
      procedure(gradient_of_densities), deferred :: density_gradient
      procedure(pairs_among_active), deferred :: active_pairs
   end type rotating_orbitals_t

   abstract interface
      subroutine integral_change_along(this, rotation, dh1e, deri)
         !! The active integrals differentiated along a rotation
         import :: rotating_orbitals_t, dp
         implicit none
         class(rotating_orbitals_t), intent(in) :: this
         real(dp), intent(in) :: rotation(:)   !! (n_param)
         real(dp), allocatable, intent(out) :: dh1e(:, :), deri(:, :, :, :)
      end subroutine integral_change_along

      subroutine gradient_of_densities(this, ddm1, ddm2, gradient)
         !! The orbital gradient a change of the active densities adds
         import :: rotating_orbitals_t, dp
         implicit none
         class(rotating_orbitals_t), intent(in) :: this
         real(dp), intent(in) :: ddm1(:, :), ddm2(:, :, :, :)
         real(dp), intent(out) :: gradient(:)   !! (n_param)
      end subroutine gradient_of_densities

      function pairs_among_active(this) result(pairs)
         !! (2, n_param) the two active orbitals each rotation mixes, `kappa`'s
         !! row first; zeros for one with an orbital outside
         import :: rotating_orbitals_t
         implicit none
         class(rotating_orbitals_t), intent(in) :: this
         integer, allocatable :: pairs(:, :)
      end function pairs_among_active
   end interface

   type :: energy_model_t
      !! The quadratic model of the energy, along the eigenvectors of `S_X`
      real(dp), allocatable :: curvatures(:)   !! (n_param), ascending
      real(dp), allocatable :: modes(:, :)     !! (n_param, n_param)
      real(dp), allocatable :: slopes(:)       !! (n_param) the gradient along them
   contains
      procedure :: destroy => energy_model_destroy
   end type energy_model_t

   type :: coupled_step_t
      !! A rotation, the change of the CI vector that goes with it and what the
      !! two are worth
      real(dp), allocatable :: rotation(:)    !! (n_param)
      real(dp), allocatable :: ci_change(:)
         !! (n_determinants of `ormas_response_t%space`), first order
      real(dp) :: lowest = 0.0_dp
         !! Upper bound on the smallest curvature
      real(dp) :: predicted = 0.0_dp
         !! What the quadratic model says the step is worth, positive downhill
      integer :: rounds = 0
      logical :: settled = .false.
         !! Whether it was converged. For the softest mode, whether `lowest` is
         !! the lowest curvature; false says nothing about a minimum, and a
         !! negative `lowest` is a way down all the same.
      type(energy_model_t) :: model   !! What a Newton step was taken on
   contains
      procedure :: restrict => step_restrict
      procedure :: destroy => coupled_step_destroy
   end type coupled_step_t

   type :: ci_basis_t
      !! The changes of the CI vector the energy is minimised over
      !!
      !! Two kinds. A few vectors, held; and, where they were asked for, all the
      !! vectors a rotation between two subspaces makes of the state to first
      !! order, as far as the space holds them. Those are made again when they
      !! are needed, in one pass whatever the combination.
      ! A window that lets electrons change subspace lets the CI undo most of a
      ! rotation between the subspaces, and what it undoes it with is that
      ! vector. Those rotations are the ones whose curvature at a fixed CI
      ! vector says nothing (0.4 for 0.02), and no others are: in six molecules
      ! they lost 0.8 to all of it to the CI and no other lost more than 0.65.
      ! A search that has them all covered from the start has nowhere for a way
      ! down to hide.
      integer :: n_family = 0
      integer, allocatable :: family(:, :)     !! (2, n_family) active orbitals
      real(dp), allocatable :: squares(:)      !! (n_family) `x.x` of their vectors
      integer :: n = 0
      real(dp), allocatable :: vectors(:, :)
         !! (n_determinants, room), orthonormal and orthogonal to the state and
         !! its partners
      real(dp), allocatable :: images(:, :)    !! `(H - E)` times them
      real(dp), allocatable :: slopes(:, :)
         !! (n_param, n_family + room) `2 W^T x`, the family's first
      real(dp), allocatable :: small(:, :)     !! `X^T (H - E) X`, in that order
      real(dp), allocatable :: root(:, :)
         !! (n_family + n, any) `R` with `R R^T` the inverse of `small`
      real(dp) :: least = 0.0_dp
         !! Lowest eigenvalue of `small`, scaled to a diagonal of ones, minus
         !! one for a vector whose own energy lies below the state's
      real(dp), allocatable :: levels(:), turn(:, :)
         !! Eigenvalues, ascending, and eigenvectors of the held vectors' part
   contains
      procedure :: destroy => ci_basis_destroy
   end type ci_basis_t

contains

   subroutine energy_model_destroy(this)
      !! Give back the model
      class(energy_model_t), intent(inout) :: this

      if (allocated(this%curvatures)) deallocate (this%curvatures)
      if (allocated(this%modes)) deallocate (this%modes)
      if (allocated(this%slopes)) deallocate (this%slopes)
   end subroutine energy_model_destroy

   subroutine coupled_step_destroy(this)
      !! Give back the step and its model; every number is as in one not taken
      class(coupled_step_t), intent(inout) :: this

      if (allocated(this%rotation)) deallocate (this%rotation)
      if (allocated(this%ci_change)) deallocate (this%ci_change)
      call this%model%destroy()
      this%lowest = 0.0_dp
      this%predicted = 0.0_dp
      this%rounds = 0
      this%settled = .false.
   end subroutine coupled_step_destroy

   subroutine ci_basis_destroy(this)
      !! Give back every vector and what is known of them
      class(ci_basis_t), intent(inout) :: this

      if (allocated(this%family)) deallocate (this%family)
      if (allocated(this%squares)) deallocate (this%squares)
      if (allocated(this%vectors)) deallocate (this%vectors)
      if (allocated(this%images)) deallocate (this%images)
      if (allocated(this%slopes)) deallocate (this%slopes)
      if (allocated(this%small)) deallocate (this%small)
      if (allocated(this%root)) deallocate (this%root)
      if (allocated(this%levels)) deallocate (this%levels)
      if (allocated(this%turn)) deallocate (this%turn)
      this%n_family = 0
      this%n = 0
   end subroutine ci_basis_destroy

   subroutine coupled_newton_step(orbitals, ci, fixed, gradient, trust, tolerance, explore, &
                                  step, error)
      !! The trust-region Newton step on the energy with its CI solved again
      class(rotating_orbitals_t), intent(in) :: orbitals
      type(ormas_response_t), intent(inout) :: ci     !! Prepared at these orbitals
      real(dp), intent(in) :: fixed(:, :)
         !! (n_param, n_param) the orbital Hessian at a fixed CI vector
      real(dp), intent(in) :: gradient(:)             !! (n_param)
      real(dp), intent(in) :: trust
         !! Largest element the step may have, in radians
      real(dp), intent(in) :: tolerance
         !! Of the square root of the energy the CI equations have left to
         !! give, over that of the step
      integer, intent(in) :: explore
         !! Rounds in which the softest modes are followed as well, so that a
         !! way down the gradient has no part in is found and taken now rather
         !! than from the saddle beside it
      type(coupled_step_t), intent(out) :: step
      type(error_t), intent(inout) :: error

      type(ci_basis_t) :: basis
      real(dp), allocatable :: residual(:), rotation(:), keep(:, :)
      integer :: k, kept
      logical :: moved, sound

      if (error%has_error()) return
      call open_basis(basis, ci, size(gradient))
      do while (step%rounds < MAX_ROUNDS)
         step%rounds = step%rounds + 1
         call model_energy(basis, fixed, gradient, step%model, error)
         if (error%has_error()) return
         call step%restrict(trust)
         call ci_residual(basis, orbitals, ci, step%rotation, residual, error)
         if (error%has_error()) return
         step%settled = left_to_give(ci, residual) <= tolerance**2*step%predicted
         if (step%settled .and. step%rounds > explore) exit

         if (step%rounds <= explore) then
            do k = 1, min(size(gradient), EXPLORED)
               ! No room is left where more rounds explore than the smallest
               ! basis holds; what follows makes it before it extends.
               if (basis%n == size(basis%vectors, 2)) exit
               rotation = step%model%modes(:, k) + &
                          generic_direction(size(gradient), EXPLORED*(step%rounds - 1) + k)
               rotation = rotation/norm2(rotation)
               call extend(basis, orbitals, ci, residual, moved, error)
               call ci_residual(basis, orbitals, ci, rotation, residual, error)
               if (error%has_error()) return
            end do
         end if
         if (basis%n == size(basis%vectors, 2)) then
            kept = min(size(gradient), size(basis%vectors, 2)/2)
            keep = step%model%modes(:, 1:kept)
            keep(:, kept) = step%rotation
            call shrink(basis, keep, error)
         end if
         call extend(basis, orbitals, ci, residual, moved, error)
         if (.not. moved) exit
         call look_for_neighbours(basis, ci, sound, error)
         if (error%has_error()) return
         if (.not. sound) exit
      end do
      call ci_change(basis, ci, step%rotation, step%ci_change)
      call basis%destroy()
      call ci%forget_partners()
   end subroutine coupled_newton_step

   subroutine model_energy(basis, fixed, gradient, model, error)
      !! The model for the changes of the CI vector there are
      type(ci_basis_t), intent(in) :: basis
      real(dp), intent(in) :: fixed(:, :), gradient(:)
      type(energy_model_t), intent(out) :: model
      type(error_t), intent(inout) :: error

      call fold(basis, fixed, model%modes)
      call lowest_modes(model%modes, model%curvatures, error)
      call settle_vectors(model%modes, model%curvatures, SAME_CURVATURE)
      allocate (model%slopes(size(gradient)))
      call pic_gemv(model%modes, gradient, model%slopes, trans_a="T")
   end subroutine model_energy

   subroutine step_restrict(this, trust)
      !! The lowest point of the model within a trust region
      !!
      !! A region of the 2-norm, drawn in until no element is above `trust`. A
      !! mode going down with little or no gradient on it is followed as far as
      !! the region goes: the lowest point is on its edge.
      class(coupled_step_t), intent(inout) :: this   !! With its `model`
      real(dp), intent(in) :: trust                  !! Radians

      real(dp), allocatable :: along(:)
      real(dp) :: radius, below, above, shift, others, longest
      integer :: attempt, k

      associate (w => this%model%curvatures, q => this%model%slopes)
         radius = RADIUS_PER_ELEMENT*trust
         do attempt = 1, MAX_DRAWN_IN
            shift = max(0.0_dp, LEAST_CURVATURE - w(1))
            along = -q/(w + shift)
            if (norm2(along) > radius) then
               below = shift
               above = shift + norm2(q)/radius
               do k = 1, SHIFT_HALVINGS
                  shift = 0.5_dp*(below + above)
                  if (norm2(q/(w + shift)) > radius) then
                     below = shift
                  else
                     above = shift
                  end if
               end do
               along = -q/(w + above)
            else if (w(1) < SADDLE_CURVATURE) then
               others = norm2(along(2:))
               ! Either way along it: what slope there is moves the energy by
               ! less than 1e-7 of a hartree, and its sign may be rounding's.
               along(1) = sqrt(max(0.0_dp, radius**2 - others**2))
            end if
            this%rotation = matmul(this%model%modes, along)
            longest = maxval(abs(this%rotation))
            if (longest <= trust) exit
            radius = 0.999_dp*radius*trust/longest
         end do
         if (longest > trust) then
            along = along*(trust/longest)
            this%rotation = this%rotation*(trust/longest)
         end if
         this%lowest = w(1)
         this%predicted = -dot_product(q, along) - 0.5_dp*dot_product(w*along, along)
      end associate
   end subroutine step_restrict

   subroutine coupled_softest_mode(orbitals, ci, fixed, step, error, start)
      !! The rotation of lowest curvature of the energy with its CI solved
      !! again, normalised
      !!
      !! Stops early on a curvature that is negative beyond doubt: a bound from
      !! above is proof enough of a saddle.
      class(rotating_orbitals_t), intent(in) :: orbitals
      type(ormas_response_t), intent(inout) :: ci     !! Prepared at these orbitals
      real(dp), intent(in) :: fixed(:, :)             !! As `coupled_newton_step`
      type(coupled_step_t), intent(out) :: step
      type(error_t), intent(inout) :: error
      real(dp), intent(in), optional :: start(:, :)
         !! (n_param, any) softest modes at orbitals close by, the softest first

      type(ci_basis_t) :: basis
      real(dp), allocatable :: modes_now(:, :), values(:), residual(:)
      real(dp), allocatable :: waiting(:, :), rotation(:)
      real(dp) :: remaining, before
      integer :: n_param, wanted, k, n_generic, n_waiting, room, held
      integer :: since_empty   !! Rounds since the basis was last empty
      logical :: moved, sound, probed

      if (error%has_error()) return
      n_param = size(fixed, 1)
      wanted = min(MODES, n_param)
      call open_basis(basis, ci, n_param)
      room = size(basis%vectors, 2)
      allocate (waiting(size(ci%vector, kind=int64), wanted))
      n_generic = 0
      since_empty = 0
      probed = .false.
      before = huge(1.0_dp)
      sound = .true.
      rounds: do while (step%rounds < MAX_ROUNDS)
         step%rounds = step%rounds + 1
         since_empty = since_empty + 1
         if (since_empty == 1) call open_family(basis, orbitals, ci, error)
         call fold(basis, fixed, modes_now)
         call lowest_modes(modes_now, values, error)
         if (error%has_error()) return
         call settle_vectors(modes_now, values, SAME_CURVATURE)
         step%lowest = values(1)
         step%rotation = modes_now(:, 1)

         ! What each mode has left to gain. The first round blurs the modes: the
         ! lowest of `A` have the symmetries of the molecule, exactly, and a
         ! response in another symmetry would never enter `X` from them.
         n_waiting = 0
         do k = 1, wanted
            rotation = modes_now(:, k)
            if (present(start) .and. since_empty == 1) then
               if (k <= size(start, 2)) rotation = start(:, k)
            end if
            if (since_empty == 1) then
               n_generic = n_generic + 1
               rotation = rotation + generic_direction(n_param, n_generic)
               rotation = rotation/norm2(rotation)
            end if
            call ci_residual(basis, orbitals, ci, rotation, residual, error)
            if (error%has_error()) return
            remaining = 2.0_dp*left_to_give(ci, residual)
            if (k == 1 .and. since_empty > 1 .and. &
                step%lowest < SADDLE_CURVATURE .and. &
                remaining < 0.1_dp*abs(step%lowest)) then
               step%settled = .true.
               exit rounds
            end if
            if (remaining <= max(CURVATURE_TOLERANCE, CURVATURE_SHARE*abs(values(k)))) cycle
            n_waiting = n_waiting + 1
            call tall_store(residual, waiting(:, n_waiting))
         end do

         ! Converged modes are the lowest of what `X` has met. Before they are
         ! believed, `X` is shown rotations that have a part in every mode.
         if (n_waiting == 0 .and. since_empty > 1) then
            if (probed .and. abs(step%lowest - before) <= &
                max(2.0_dp*CURVATURE_TOLERANCE, CURVATURE_SHARE*abs(step%lowest))) then
               step%settled = .true.
               exit rounds
            end if
            probed = .true.
            before = step%lowest
            do k = 1, wanted
               n_generic = n_generic + 1
               rotation = generic_direction(n_param, n_generic)
               call ci_residual(basis, orbitals, ci, rotation, residual, error)
               if (error%has_error()) return
               call tall_store(residual, waiting(:, k))
            end do
            n_waiting = wanted
         end if

         if (basis%n + n_waiting > room) then
            call shrink(basis, modes_now(:, 1:min(n_param, room/2)), error)
         end if
         do k = 1, n_waiting
            call extend(basis, orbitals, ci, waiting(:, k), moved, error)
            if (error%has_error()) return
         end do
         held = basis%n
         call look_for_neighbours(basis, ci, sound, error)
         if (error%has_error()) return
         if (.not. sound) exit rounds
         if (basis%n < held) then
            since_empty = 0
            probed = .false.
         end if
      end do rounds

      step%settled = step%settled .and. sound .and. .not. splits(orbitals, ci, n_param, error)
      step%predicted = -0.5_dp*step%lowest
      call ci_change(basis, ci, step%rotation, step%ci_change)
      call basis%destroy()
      call ci%forget_partners()
   end subroutine coupled_softest_mode

   subroutine open_basis(basis, ci, n_param)
      !! An empty basis with as much room as the memory allows
      type(ci_basis_t), intent(out) :: basis
      type(ormas_response_t), intent(in) :: ci
      integer, intent(in) :: n_param

      integer(int64) :: n_determinants
      integer :: room

      n_determinants = size(ci%vector, kind=int64)
      room = coupled_room(ci%space)
      allocate (basis%vectors(n_determinants, room), basis%images(n_determinants, room))
      allocate (basis%slopes(n_param, room), basis%small(room, room))
      allocate (basis%levels(0), basis%turn(0, 0), basis%root(0, 0), basis%family(2, 0))
      allocate (basis%squares(0))
   end subroutine open_basis

   subroutine fold(basis, fixed, folded)
      !! `S_X`, from the orbital Hessian at a fixed CI vector
      type(ci_basis_t), intent(in) :: basis
      real(dp), intent(in) :: fixed(:, :)
      real(dp), allocatable, intent(out) :: folded(:, :)   !! (n_param, n_param)

      real(dp), allocatable :: along(:, :)

      folded = fixed
      if (size(basis%root) == 0) return
      allocate (along(size(fixed, 1), size(basis%root, 2)))
      call pic_gemm(basis%slopes(:, 1:size(basis%root, 1)), basis%root, along)
      call pic_gemm(along, along, folded, transb="T", alpha=-0.5_dp, beta=1.0_dp)
   end subroutine fold

   subroutine lowest_modes(matrix, values, error)
      !! Eigenvectors in place of a symmetric matrix, and its eigenvalues
      real(dp), intent(inout) :: matrix(:, :)
      real(dp), allocatable, intent(out) :: values(:)
      type(error_t), intent(inout) :: error

      integer :: info

      allocate (values(size(matrix, 1)))
      if (error%has_error()) return
      call pic_syevd(matrix, values, jobz="V", uplo="U", info=info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "the coupled orbital Hessian could not be "// &
                        "diagonalized (info = "//to_char(info)//")")
      end if
   end subroutine lowest_modes

   subroutine best_weights(basis, rotation, weights)
      !! The combination of `X` that lowers the energy most beside a rotation
      type(ci_basis_t), intent(in) :: basis
      real(dp), intent(in) :: rotation(:)
      real(dp), allocatable, intent(out) :: weights(:)   !! (n_family + n)

      real(dp), allocatable :: slope(:), turned(:)
      integer :: n

      n = basis%n_family + basis%n
      allocate (weights(n), slope(n), turned(size(basis%root, 2)))
      weights = 0.0_dp
      if (size(basis%root) == 0) return
      call pic_gemv(basis%slopes(:, 1:n), rotation, slope, trans_a="T")
      call pic_gemv(basis%root, slope, turned, trans_a="T")
      call pic_gemv(basis%root, turned, weights, alpha=-0.5_dp)
   end subroutine best_weights

   subroutine ci_residual(basis, orbitals, ci, rotation, residual, error)
      !! `W k + (H - E) x` with the best `x` there is; one product, two where the
      !! basis has a family
      type(ci_basis_t), intent(in) :: basis
      class(rotating_orbitals_t), intent(in) :: orbitals
      type(ormas_response_t), intent(inout) :: ci
      real(dp), intent(in) :: rotation(:)
      real(dp), allocatable, intent(out) :: residual(:)   !! (n_determinants)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: dh1e(:, :), deri(:, :, :, :), weights(:)
      real(dp), allocatable, target :: undone(:), image(:)

      if (error%has_error()) return
      call orbitals%integral_change(rotation, dh1e, deri)
      call ci%perturb(dh1e, deri, residual, error)
      if (error%has_error()) return
      call best_weights(basis, rotation, weights)
      associate (f => basis%n_family)
         call tall_remove(basis%images(:, 1:basis%n), -weights(f + 1:), residual)
         if (f > 0) then
            allocate (undone(size(residual, kind=int64)), image(size(residual, kind=int64)))
            call family_change(basis, ci, weights(1:f), undone)
            call ci%multiply(undone, image)
            call tall_remove(as_column(image), [-1.0_dp], residual)
         end if
      end associate
      if (ci%n_partners > 0) call ci%project(residual)
   end subroutine ci_residual

   function left_to_give(ci, residual) result(energy)
      !! `r (H - E)^-1 r` with the diagonal for the matrix: what the energy
      !! would still fall by if the CI equations were solved
      type(ormas_response_t), intent(in) :: ci
      real(dp), intent(in) :: residual(:)
      real(dp) :: energy

      real(dp), allocatable :: scaled(:)

      call over_diagonal(ci, residual, scaled)
      energy = tall_dot(residual, scaled)
   end function left_to_give

   subroutine over_diagonal(ci, vector, scaled)
      !! A vector over the diagonal of `H - E`, held away from zero
      type(ormas_response_t), intent(in) :: ci
      real(dp), intent(in) :: vector(:)
      real(dp), allocatable, intent(out) :: scaled(:)

      integer(int64) :: i

      allocate (scaled(size(vector, kind=int64)))
      !$omp parallel do default(shared) schedule(static) private(i)
      do i = 1_int64, size(vector, kind=int64)
         scaled(i) = vector(i)/max(ci%diagonal(i), DIAGONAL_FLOOR)
      end do
      !$omp end parallel do
   end subroutine over_diagonal

   subroutine extend(basis, orbitals, ci, residual, moved, error)
      !! Take a residual into the basis; one product and one density build
      type(ci_basis_t), intent(inout) :: basis
      class(rotating_orbitals_t), intent(in) :: orbitals
      type(ormas_response_t), intent(inout) :: ci
      real(dp), intent(in) :: residual(:)
      logical, intent(out) :: moved   !! False if the basis had all of it already
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: vector(:)

      moved = .false.
      if (error%has_error()) return
      call over_diagonal(ci, residual, vector)
      call extend_by(basis, orbitals, ci, vector, moved, error)
   end subroutine extend

   subroutine extend_by(basis, orbitals, ci, vector, moved, error)
      !! Take a change of the CI vector into the basis; one product and one
      !! density build
      type(ci_basis_t), intent(inout) :: basis
      class(rotating_orbitals_t), intent(in) :: orbitals
      type(ormas_response_t), intent(inout) :: ci
      real(dp), intent(inout) :: vector(:)   !! Comes back as what was taken
      logical, intent(out) :: moved   !! False if the basis had all of it already
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: ddm1(:, :), ddm2(:, :, :, :), across(:, :)
      real(dp) :: overlaps(max(1, basis%n), 1), row(basis%n + 1, 1)
      real(dp) :: length, left
      integer :: n, f, k, pass

      moved = .false.
      if (error%has_error()) return
      if (ci%even) call average_exchange(ci%space, vector)
      length = sqrt(tall_dot(vector, vector))
      if (length <= tiny(1.0_dp)) return
      do pass = 1, 3
         call ci%project(vector)
         if (basis%n > 0) then
            associate (held => basis%vectors(:, 1:basis%n))
               call overlap_with(held, vector, overlaps)
               call tall_remove(held, overlaps(:, 1), vector)
            end associate
         end if
         left = sqrt(tall_dot(vector, vector))
         if (left <= ALREADY_SPANNED*length) return
         call tall_normalize(left, vector)
         length = 1.0_dp
      end do
      if (ci%even) call average_exchange(ci%space, vector)

      n = basis%n + 1
      f = basis%n_family
      call tall_store(vector, basis%vectors(:, n))
      call ci%multiply(vector, basis%images(:, n))
      call ci%change_of_densities(vector, ddm1, ddm2, error)
      if (error%has_error()) return
      call orbitals%density_gradient(ddm1, ddm2, basis%slopes(:, f + n))
      call overlap_with(basis%vectors(:, 1:n), basis%images(:, n), row)
      basis%small(f + 1:f + n, f + n) = row(:, 1)
      if (f > 0) then
         call ci%rotated_overlaps(basis%images(:, n), across)
         do k = 1, f
            basis%small(k, f + n) = across(basis%family(1, k), basis%family(2, k))
         end do
      end if
      basis%small(f + n, 1:f + n) = basis%small(1:f + n, f + n)
      basis%n = n
      call solve_small(basis, error)
      moved = .true.
   end subroutine extend_by

   subroutine open_family(basis, orbitals, ci, error)
      !! Give the basis what the CI undoes of every rotation between two
      !! subspaces; a product and a density build for each
      type(ci_basis_t), intent(inout) :: basis
      class(rotating_orbitals_t), intent(in) :: orbitals
      type(ormas_response_t), intent(inout) :: ci
      type(error_t), intent(inout) :: error

      integer, allocatable :: pairs(:, :)
      real(dp), allocatable :: ddm1(:, :), ddm2(:, :, :, :), across(:, :), slopes(:, :)
      real(dp), allocatable :: undone(:), image(:), unit(:)
      integer :: k, j, room

      if (error%has_error()) return
      pairs = orbitals%active_pairs()
      room = size(basis%vectors, 2)
      basis%n_family = count(pairs(1, :) > 0)
      basis%family = reshape(pack(pairs, pairs > 0), [2, basis%n_family])
      deallocate (basis%small, basis%slopes)
      allocate (basis%small(basis%n_family + room, basis%n_family + room), source=0.0_dp)
      allocate (basis%slopes(size(pairs, 2), basis%n_family + room), source=0.0_dp)
      allocate (undone(size(ci%vector, kind=int64)), image(size(ci%vector, kind=int64)))
      allocate (unit(basis%n_family))
      if (allocated(basis%squares)) deallocate (basis%squares)
      allocate (basis%squares(basis%n_family), source=0.0_dp)
      do k = 1, basis%n_family
         unit = 0.0_dp
         unit(k) = 1.0_dp
         call family_change(basis, ci, unit, undone)
         if (tall_largest(undone) <= ALREADY_SPANNED) cycle
         basis%squares(k) = tall_dot(undone, undone)
         call ci%multiply(undone, image)
         call ci%rotated_overlaps(image, across)
         do j = 1, basis%n_family
            basis%small(j, k) = across(basis%family(1, j), basis%family(2, j))
         end do
         call ci%change_of_densities(undone, ddm1, ddm2, error)
         if (error%has_error()) return
         call orbitals%density_gradient(ddm1, ddm2, basis%slopes(:, k))
      end do
      associate (f => basis%n_family)
         slopes = 0.5_dp*(basis%small(1:f, 1:f) + transpose(basis%small(1:f, 1:f)))
         basis%small(1:f, 1:f) = slopes
      end associate
      call solve_small(basis, error)
   end subroutine open_family

   subroutine family_change(basis, ci, weights, change)
      !! A combination of the family's vectors
      type(ci_basis_t), intent(in) :: basis
      type(ormas_response_t), intent(in) :: ci
      real(dp), intent(in) :: weights(:)   !! (n_family)
      real(dp), intent(out) :: change(:)   !! (n_determinants)

      real(dp) :: kappa(ci%n_orbitals, ci%n_orbitals)
      integer :: k

      kappa = 0.0_dp
      do k = 1, basis%n_family
         kappa(basis%family(1, k), basis%family(2, k)) = weights(k)
         kappa(basis%family(2, k), basis%family(1, k)) = -weights(k)
      end do
      call ci%rotated_state(kappa, change)
   end subroutine family_change

   function as_column(vector) result(column)
      !! A vector as an array of one column, the same storage
      real(dp), intent(in), target, contiguous :: vector(:)
      real(dp), pointer, contiguous :: column(:, :)

      column(1:size(vector, kind=int64), 1:1) => vector
   end function as_column

   subroutine overlap_with(held, vector, overlaps)
      !! `X^T v` for one vector
      real(dp), intent(in) :: held(:, :)
      real(dp), intent(in), target, contiguous :: vector(:)
      real(dp), intent(out) :: overlaps(:, :)   !! (size(held, 2), 1)

      call tall_overlap(held, as_column(vector), overlaps)
   end subroutine overlap_with

   subroutine solve_small(basis, error)
      !! `H - E` over the basis: its inverse, and its eigenvalues over the
      !! vectors held
      type(ci_basis_t), intent(inout) :: basis
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: scale(:), scaled(:, :), values(:)
      real(dp) :: square
      integer :: n, f, k, first

      f = basis%n_family
      n = f + basis%n
      basis%turn = basis%small(f + 1:n, f + 1:n)
      call lowest_modes(basis%turn, basis%levels, error)
      if (error%has_error()) return

      ! The family's vectors are neither independent nor of one length.
      allocate (scale(n), scaled(n, n))
      do k = 1, n
         scale(k) = 0.0_dp
         square = 1.0_dp
         if (k <= f) square = basis%squares(k)
         ! Negative by more than rounding is a state below this one, and shows
         ! in `least`. Left at zero it would drop out of sight.
         if (basis%small(k, k) > tiny(1.0_dp) .or. basis%small(k, k) < BELOW*square) then
            scale(k) = 1.0_dp/sqrt(abs(basis%small(k, k)))
         end if
      end do
      do k = 1, n
         scaled(:, k) = scale*basis%small(1:n, k)*scale(k)
      end do
      call lowest_modes(scaled, values, error)
      if (error%has_error()) return
      basis%least = 0.0_dp
      if (n > 0) basis%least = values(1)
      first = n - count(values > DEPENDENT) + 1
      if (allocated(basis%root)) deallocate (basis%root)
      allocate (basis%root(n, n - first + 1))
      do k = first, n
         basis%root(:, k - first + 1) = scale*scaled(:, k)/sqrt(values(k))
      end do
   end subroutine solve_small

   subroutine shrink(basis, rotations, error)
      !! Keep only the changes of the CI vector that go with some rotations
      !!
      !! `S_X` stays what it was among those rotations and rises elsewhere.
      type(ci_basis_t), intent(inout) :: basis
      real(dp), intent(in) :: rotations(:, :)   !! (n_param, up to half the room)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: changes(:, :), weights(:), values(:), overlap(:, :), keep(:, :)
      integer :: k, n, f, kept

      n = basis%n
      f = basis%n_family
      if (n == 0 .or. error%has_error()) return
      allocate (changes(n, size(rotations, 2)), overlap(n, n))
      do k = 1, size(rotations, 2)
         call best_weights(basis, rotations(:, k), weights)
         changes(:, k) = weights(f + 1:)
      end do
      ! Scaled, so that a small change is not taken for a dependent one.
      do k = 1, size(changes, 2)
         if (norm2(changes(:, k)) > 0.0_dp) changes(:, k) = changes(:, k)/norm2(changes(:, k))
      end do
      call pic_gemm(changes, changes, overlap, transb="T")
      call lowest_modes(overlap, values, error)
      if (error%has_error()) return
      kept = min(size(changes, 2), max(1, count(values > ALREADY_SPANNED)))
      keep = overlap(:, n - kept + 1:n)
      call tall_rotate(basis%vectors(:, 1:n), keep)
      call tall_rotate(basis%images(:, 1:n), keep)
      basis%slopes(:, f + 1:f + kept) = matmul(basis%slopes(:, f + 1:f + n), keep)
      basis%small(1:f + n, f + 1:f + kept) = matmul(basis%small(1:f + n, f + 1:f + n), keep)
      basis%small(f + 1:f + kept, 1:f + kept) = &
         matmul(transpose(keep), basis%small(f + 1:f + n, 1:f + kept))
      basis%n = kept
      call solve_small(basis, error)
   end subroutine shrink

   subroutine look_for_neighbours(basis, ci, sound, error)
      !! Keep `H - E` positive over the basis
      !!
      !! A state of another spin below this one is taken away by the penalty on
      !! spin, and a degenerate partner of the same spin by leaving it out, both
      !! as `ormas_response_t%respond` does. Either changes the equations, so
      !! the basis starts again empty.
      type(ci_basis_t), intent(inout) :: basis
      type(ormas_response_t), intent(inout) :: ci
      logical, intent(out) :: sound
         !! False if `H - E` is not positive and nothing makes it so: the
         !! state is not the lowest of its spin
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: suspect(:, :)
      logical :: found

      sound = .true.
      if (error%has_error() .or. basis%n == 0) return
      if (basis%levels(1) > SUSPICIOUS .and. basis%least > BELOW) return
      if (basis%levels(1) > BELOW .and. .not. ci%no_more_partners) then
         allocate (suspect(size(ci%vector, kind=int64), 1))
         call tall_combine(basis%vectors(:, 1:basis%n), basis%turn(:, 1:1), suspect)
         call ci%find_partner(suspect(:, 1), suspect(:, 1), found)
         if (found) then
            call empty(basis)
            return
         end if
      end if
      if (basis%levels(1) > 0.0_dp .and. basis%least > BELOW) return
      call empty(basis)
      sound = .not. ci%penalised
      if (sound) call ci%penalise(error)
   end subroutine look_for_neighbours

   subroutine empty(basis)
      !! Take everything out of the basis
      type(ci_basis_t), intent(inout) :: basis

      basis%n = 0
      basis%n_family = 0
      deallocate (basis%root)
      allocate (basis%root(0, 0))
   end subroutine empty

   function splits(orbitals, ci, n_param, error) result(split)
      !! Whether some rotation couples the state to a partner degenerate with
      !! it: the lower one then has a cusp there and no curvature
      class(rotating_orbitals_t), intent(in) :: orbitals
      type(ormas_response_t), intent(inout) :: ci
      integer, intent(in) :: n_param
      type(error_t), intent(inout) :: error
      logical :: split

      real(dp), allocatable :: ddm1(:, :), ddm2(:, :, :, :)
      real(dp) :: slope(n_param)
      integer :: k

      split = .false.
      do k = 1, ci%n_partners
         call ci%change_of_densities(ci%partners(:, k), ddm1, ddm2, error)
         if (error%has_error()) return
         call orbitals%density_gradient(ddm1, ddm2, slope)
         split = split .or. 0.5_dp*maxval(abs(slope)) > PARTNER_COUPLING
      end do
   end function splits

   subroutine ci_change(basis, ci, rotation, change)
      !! The change of the CI vector beside a rotation
      type(ci_basis_t), intent(in) :: basis
      type(ormas_response_t), intent(in) :: ci
      real(dp), intent(in) :: rotation(:)
      real(dp), allocatable, intent(out) :: change(:)   !! (n_determinants)

      real(dp), allocatable :: weights(:)

      allocate (change(size(ci%vector, kind=int64)))
      call tall_fill(0.0_dp, change)
      call best_weights(basis, rotation, weights)
      if (basis%n_family > 0) call family_change(basis, ci, weights(1:basis%n_family), change)
      if (basis%n > 0) then
         call tall_remove(basis%vectors(:, 1:basis%n), -weights(basis%n_family + 1:), change)
      end if
   end subroutine ci_change

end module mqc_ormas_coupled
