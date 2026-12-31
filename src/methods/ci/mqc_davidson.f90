!! The lowest eigenpairs of the CI Hamiltonian, without the Hamiltonian
module mqc_davidson
   !! Davidson's method: build a small subspace, diagonalise the Hamiltonian
   !! inside it, and grow it in the direction the residual points. The only
   !! thing it asks of the operator is a matrix-vector product, which is what
   !! `sigma_vector` provides.
   !!
   !! **The preconditioner is the whole method.** Without it this is Lanczos
   !! with extra steps. Dividing the residual by `theta - H_DD` before adding it
   !! is the correction that would be exact if the Hamiltonian were diagonal,
   !! and a CI Hamiltonian is diagonally dominant enough for that to converge in
   !! tens of iterations rather than thousands. A wrong preconditioner does not
   !! give a wrong answer, only a slow one or none at all, so `ci_diagonal` is
   !! checked separately rather than trusted because the solver seems to work.
   use pic_types, only: dp
   use pic_blas_interfaces, only: pic_gemm
   use pic_lapack_interfaces, only: pic_syev
   use pic_io, only: to_char
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_determinants, only: link_table_t
   use mqc_ci, only: sigma_vector, add_spin_penalty
   use, intrinsic :: iso_fortran_env, only: output_unit, int64
   use pic_logger, only: logger => global_logger
   use mqc_convergence_report, only: convergence_header, convergence_footer
   implicit none
   private

   public :: davidson_lowest
   public :: davidson_lowest_singlet
   public :: davidson_lowest_of_spin
   public :: starting_vectors
   public :: flat_starting_vectors
   public :: SPIN_PENALTY
   public :: davidson_flat
   public :: davidson_result_t
   public :: davidson_control_t
   public :: sigma_operator_t
   ! The arithmetic of vectors one element per determinant long, threaded and
   ! the same to the bit on any number of threads.
   public :: tall_combine, tall_dot, tall_overlap, tall_remove, tall_rotate
   ! And what writes a long vector first, which decides the memory it lies in:
   ! on two sockets, one written on one thread is read by half of them across.
   public :: tall_fill, tall_largest, tall_normalize, tall_store
   public :: group_rows   ! For the unit tests, past what a default integer counts

   real(dp), parameter :: DEFAULT_TOLERANCE = 1.0e-10_dp
      !! On the residual norm, not the energy: near an eigenvector the energy
      !! error is second order in the vector error, so an energy test stops
      !! about half way through the digits the vector has, and the vector is
      !! what the density matrices are built from.
   integer, parameter :: DEFAULT_MAX_ITERATIONS = 200
   real(dp), parameter :: PRECONDITION_FLOOR = 1.0e-8_dp
      !! A determinant whose diagonal sits on the current eigenvalue estimate
      !! would divide by nothing. It happens: the reference determinant's own
      !! diagonal approaches the ground state energy as the expansion converges.
   real(dp), parameter :: LINEAR_DEPENDENCE = 1.0e-8_dp
      !! How much of a new direction has to survive projection out of the
      !! subspace for it to be worth adding, as a fraction of its own length.
      !!
      !! **The fraction is the point.** Tested against the raw correction the
      !! threshold scales with the residual, so near convergence every
      !! correction looks tiny, the subspace stops growing, and the solve stalls
      !! short of its tolerance. Normalising first makes the test scale-free.
      !! `initial_basis` reaches the same property from the other side, by
      !! measuring what survives against the column's own length, so that a
      !! guess it means to keep is handed on with its arithmetic untouched.

   integer(int64), parameter :: ROW_CHUNK = 4096_int64
      !! Determinants one thread takes at a time in the subspace arithmetic:
      !! a few columns of that length stay in its cache.

   integer, parameter :: KEEP_DIVISOR = 2
      !! The share of the subspace kept when it is collapsed, as the lowest
      !! Ritz vectors: one in this many.

   integer, parameter :: ROW_GROUPS = 256
      !! Pieces a sum over determinants is cut into. Each is summed by one
      !! thread and the pieces are added in order, so the sum is the same
      !! number whatever the thread count and however the threads are scheduled.

   real(dp), parameter :: SPIN_PENALTY = 0.5_dp
      !! Hartree. What `davidson_lowest_singlet` puts on `<S^2>`: a quintet
      !! goes up by 3 hartree and a nonet by 10, which should pass any
      !! singlet it lies below. The caller can tell from `<S^2>`.
   integer, parameter :: GUARD_ROOTS = 3
      !! Roots followed above the wanted one, so that a state the starting
      !! vectors hold little of comes down past it before the solve ends
   integer, parameter :: STARTS_PER_ROOT = 4
      !! Starting vectors for each root followed; one in a large space
   integer, parameter :: GUARD_SUBSPACE = 40
   integer, parameter :: GUARD_SUBSPACE_LARGE = 16
   integer, parameter :: LARGE_SPACE = 1000000
      !! Determinants past which the `_LARGE` numbers are used, and one
      !! starting vector for each root: a subspace vector is held twice
   real(dp), parameter :: GUARD_TOLERANCE = 1.0e-3_dp
      !! Residual norm at which a guard root counts as settled
   real(dp), parameter :: GUARD_TOLERANCE_LARGE = 1.0e-2_dp
   real(dp), parameter :: GENERIC_SHARE = 0.2_dp
      !! Norm of the part of each singlet starting vector that belongs to no
      !! symmetry, against one for its determinant

   type, abstract :: sigma_operator_t
      !! Whatever can multiply a vector by the Hamiltonian
      !!
      !! Davidson needs a matrix-vector product and a diagonal to precondition
      !! with, neither of which needs the vector shaped -- and a restricted
      !! active space cannot shape it, its determinants not being a rectangle.
      !! Hence a flat vector and this type.
      !!
      !! The solver never applies a single vector on its own: it collects the
      !! vectors it wants and hands them over as a block through `apply_many`,
      !! whose default is a loop over `apply`. An operator whose cost is
      !! dominated by something a block can share -- a Fock build over several
      !! densities, a quadrature grid walked once -- overrides `apply_many` and
      !! gets that sharing without the solver knowing.
   contains
      procedure(apply_sigma), deferred :: apply
      procedure :: apply_many => apply_many_default
   end type sigma_operator_t

   abstract interface
      subroutine apply_sigma(this, vector, image, error)
         import :: sigma_operator_t, dp, error_t
         implicit none
         class(sigma_operator_t), intent(inout) :: this
         real(dp), intent(in) :: vector(:)
         real(dp), intent(out) :: image(:)
         type(error_t), intent(inout) :: error
      end subroutine apply_sigma
   end interface

   type, extends(sigma_operator_t) :: cas_operator_t
      !! The complete-active-space Hamiltonian, as an operator
      real(dp), pointer :: folded(:, :) => null()
      type(link_table_t), pointer :: alpha => null(), beta => null()
      integer :: na = 0, nb = 0
      real(dp), allocatable :: shaped(:, :), shaped_image(:, :)
         !! (na, nb). The vector and its image as the rectangle
         !! `sigma_vector` works on, allocated at the first product and kept.
   contains
      procedure :: apply => cas_apply
   end type cas_operator_t

   type :: davidson_result_t
      real(dp), allocatable :: values(:)       !! (n_roots), ascending
      real(dp), allocatable :: vectors(:, :, :)
         !! (n_alpha, n_beta, n_roots), each normalised
      real(dp), allocatable :: residuals(:)    !! (n_roots), final norms
      integer :: iterations = 0
      integer :: sigma_products = 0
         !! Columns handed to the operator, summed over the block calls
         !!
         !! That is the cost only for an operator that inherits the default
         !! `apply_many`, which is a loop over single-vector products. An
         !! operator that overrides it pays once per call for whatever the
         !! block shares, so `iterations` is the count to read there: the
         !! solver makes one block call before the loop and one more per
         !! iteration that expands the subspace.
      logical :: converged = .false.
   end type davidson_result_t

   type :: davidson_control_t
      !! How a solve for the lowest states is run
      real(dp) :: tolerance = DEFAULT_TOLERANCE
         !! Residual norm at which a root is converged
      integer :: max_iterations = 0
         !! Zero leaves the limit to the routine that takes this
      integer :: max_subspace = 0
         !! Vectors kept before a collapse, as `davidson_flat` has it; zero is
         !! its default
      logical :: verbose = .false.   !! Print a line per iteration
      real(dp) :: energy_offset = 0.0_dp
         !! Added to the eigenvalue before printing, and to nothing else
   end type davidson_control_t

contains

   subroutine apply_many_default(this, vectors, images, error)
      !! `sigma = H c` for a block of vectors, one column at a time
      !!
      !! What every operator gets unless it says otherwise, and the whole of
      !! the contract: column `i` of `images` is `apply` of column `i` of
      !! `vectors`, in that order. An override is free to compute the block
      !! however it likes, but it may not reorder the columns -- the solver
      !! pairs them by position.
      class(sigma_operator_t), intent(inout) :: this
      real(dp), intent(in) :: vectors(:, :)   !! (n_determinants, n_vectors)
      real(dp), intent(out) :: images(:, :)   !! (n_determinants, n_vectors)
      type(error_t), intent(inout) :: error

      integer :: i

      do i = 1, size(vectors, 2)
         call this%apply(vectors(:, i), images(:, i), error)
         if (error%has_error()) return
      end do
   end subroutine apply_many_default

   subroutine cas_apply(this, vector, image, error)
      !! `sigma = H c` for a complete active space, shaping and unshaping
      class(cas_operator_t), intent(inout) :: this
      real(dp), intent(in) :: vector(:)
      real(dp), intent(out) :: image(:)
      type(error_t), intent(inout) :: error

      integer :: na, ib

      na = this%na
      if (.not. allocated(this%shaped)) then
         allocate (this%shaped(na, this%nb), this%shaped_image(na, this%nb))
      end if
      !$omp parallel do default(shared) schedule(static) private(ib)
      do ib = 1, this%nb
         this%shaped(:, ib) = vector((ib - 1)*na + 1:ib*na)
      end do
      !$omp end parallel do
      call sigma_vector(this%folded, this%shaped, this%alpha, this%beta, this%shaped_image, error)
      if (error%has_error()) return
      !$omp parallel do default(shared) schedule(static) private(ib)
      do ib = 1, this%nb
         image((ib - 1)*na + 1:ib*na) = this%shaped_image(:, ib)
      end do
      !$omp end parallel do
   end subroutine cas_apply

   subroutine davidson_lowest(folded, diagonal, alpha, beta, n_roots, result, error, &
                              tolerance, max_iterations, max_subspace, guess, verbose, &
                              energy_offset, symmetrize_singlet, collapse_to, &
                              n_converge, guard_tolerance)
      !! The `n_roots` lowest eigenpairs of the CI Hamiltonian
      !!
      !! The complete-space spelling of `davidson_flat`: the same method, with
      !! the vector shaped back into the alpha-by-beta rectangle its
      !! determinants form.
      real(dp), intent(in), target :: folded(:, :)      !! From `absorb_one_electron`
      real(dp), intent(in) :: diagonal(:, :)            !! From `ci_diagonal`
      type(link_table_t), intent(in), target :: alpha, beta
      integer, intent(in) :: n_roots
      type(davidson_result_t), intent(out) :: result
      type(error_t), intent(inout) :: error
      real(dp), intent(in), optional :: tolerance
      integer, intent(in), optional :: max_iterations
      integer, intent(in), optional :: max_subspace
      real(dp), intent(in), optional :: guess(:, :, :)
         !! (n_alpha, n_beta, n_roots) starting vectors
      logical, intent(in), optional :: verbose
         !! Print a line per iteration, off by default
      real(dp), intent(in), optional :: energy_offset
         !! Added to the eigenvalue before printing, and to nothing else. The
         !! Davidson solves the active-space problem, so its own eigenvalue is
         !! the active energy alone; the caller knows the inactive-plus-nuclear
         !! constant this adds back.
      logical, intent(in), optional :: symmetrize_singlet
         !! Restrict the search to singlets by symmetrising every guess and
         !! correction vector under `c(ia, ib) -> (c(ia,ib) + c(ib,ia))/2`,
         !! which excludes every odd-`S` state exactly when `n_alpha ==
         !! n_beta` -- alpha and beta strings are then built from the same
         !! `(n_active, n_electrons)`, so `build_link_table` gives them
         !! identical tables and the swap is well defined (see
         !! `mqc_docs/source/developer_sa_casscf.rst`, "Spin"). Off by default,
         !! so an ordinary CASCI/CASSCF is unaffected; refused when `n_alpha /=
         !! n_beta`, where the swap does not make sense.
      integer, intent(in), optional :: collapse_to, n_converge
      real(dp), intent(in), optional :: guard_tolerance
         !! All three as `davidson_flat` has them

      type(cas_operator_t) :: operator
      real(dp), allocatable :: vectors(:, :), flat_guess(:, :)
      integer, allocatable :: singlet_na
      integer :: na, nb, ndet, iroot

      if (error%has_error()) return
      na = alpha%n_strings
      nb = beta%n_strings
      ndet = na*nb

      if (present(symmetrize_singlet)) then
         if (symmetrize_singlet) then
            if (na /= nb) then
               call error%set(ERROR_VALIDATION, "singlet symmetrisation needs equal "// &
                              "alpha and beta string counts, and this active space has "// &
                              to_char(na)//" and "//to_char(nb)//".")
               return
            end if
            singlet_na = na
         end if
      end if

      operator%folded => folded
      operator%alpha => alpha
      operator%beta => beta
      operator%na = na
      operator%nb = nb

      if (present(guess)) then
         allocate (flat_guess(ndet, size(guess, 3)))
         do iroot = 1, size(guess, 3)
            flat_guess(:, iroot) = reshape(guess(:, :, iroot), [ndet])
         end do
         call davidson_flat(operator, reshape(diagonal, [ndet]), n_roots, &
                            result%values, vectors, result%residuals, &
                            result%iterations, result%sigma_products, &
                            result%converged, error, tolerance, max_iterations, &
                            max_subspace, flat_guess, verbose, energy_offset, &
                            singlet_na=singlet_na, collapse_to=collapse_to, &
                            n_converge=n_converge, guard_tolerance=guard_tolerance)
      else
         call davidson_flat(operator, reshape(diagonal, [ndet]), n_roots, &
                            result%values, vectors, result%residuals, &
                            result%iterations, result%sigma_products, &
                            result%converged, error, tolerance, max_iterations, &
                            max_subspace, verbose=verbose, &
                            energy_offset=energy_offset, singlet_na=singlet_na, &
                            collapse_to=collapse_to, n_converge=n_converge, &
                            guard_tolerance=guard_tolerance)
      end if
      if (error%has_error()) return

      allocate (result%vectors(na, nb, n_roots))
      do iroot = 1, n_roots
         result%vectors(:, :, iroot) = reshape(vectors(:, iroot), [na, nb])
      end do
   end subroutine davidson_lowest

   subroutine davidson_lowest_singlet(folded, diagonal, alpha, beta, result, error, &
                                      tolerance, max_iterations, verbose, energy_offset)
      !! The lowest singlet of a complete active space, whatever its symmetry
      !!
      !! `davidson_lowest` started from one determinant never leaves that
      !! determinant's spatial symmetry, so it converges on the lowest root
      !! *there*, of whatever spin, and cleanly. Three things differ here.
      !!
      !! - Odd spins are excluded by the alpha/beta symmetrisation, and even
      !!   ones above zero by `SPIN_PENALTY`, which a singlet does not see.
      !! - Every starting vector carries a part of all determinants, so that
      !!   it has something of every symmetry. The numbers come from a fixed
      !!   generator: the solve is the same on any number of threads.
      !! - Roots above the wanted one are followed until they have settled
      !!   above it.
      real(dp), intent(in) :: folded(:, :)      !! From `absorb_one_electron`
      real(dp), intent(in) :: diagonal(:, :)    !! From `ci_diagonal`
      type(link_table_t), intent(in) :: alpha, beta
         !! As many electrons in each; refused otherwise
      type(davidson_result_t), intent(out) :: result
         !! One root. Its value is the energy, the penalty being zero on it;
         !! `converged` covers the guard roots too.
      type(error_t), intent(inout) :: error
      real(dp), intent(in), optional :: tolerance
      integer, intent(in), optional :: max_iterations
      logical, intent(in), optional :: verbose
      real(dp), intent(in), optional :: energy_offset

      type(davidson_result_t) :: all_roots
      real(dp), allocatable :: penalised(:, :), shifted(:, :), guess(:, :, :)
      real(dp) :: settled
      integer :: n_roots, n_start, n_subspace, n_symmetric, ndet, iterations

      if (error%has_error()) return
      if (alpha%n_strings /= beta%n_strings .or. alpha%n_electrons /= beta%n_electrons) then
         call error%set(ERROR_VALIDATION, "a singlet has as many alpha as beta "// &
                        "electrons, and this active space has "// &
                        to_char(alpha%n_electrons)//" and "//to_char(beta%n_electrons)//".")
         return
      end if

      penalised = folded
      shifted = diagonal
      call add_spin_penalty(alpha, beta, SPIN_PENALTY, penalised, shifted, error)
      if (error%has_error()) return

      ndet = size(diagonal)
      ! What the symmetrisation leaves to start from: a determinant and its
      ! alpha/beta swap are one vector.
      n_symmetric = (ndet - alpha%n_strings)/2 + alpha%n_strings
      n_roots = 1 + GUARD_ROOTS
      if (ndet > LARGE_SPACE) then
         n_subspace = GUARD_SUBSPACE_LARGE
         n_start = n_roots
         settled = GUARD_TOLERANCE_LARGE
      else
         n_subspace = GUARD_SUBSPACE
         n_start = STARTS_PER_ROOT*n_roots
         settled = GUARD_TOLERANCE
      end if
      n_roots = min(n_roots, n_symmetric)
      n_start = min(n_start, n_symmetric, n_subspace)
      iterations = 2*DEFAULT_MAX_ITERATIONS
      if (present(max_iterations)) iterations = max_iterations

      call starting_vectors(shifted, n_start, .true., guess)
      call davidson_lowest(penalised, shifted, alpha, beta, n_roots, all_roots, error, &
                           tolerance=tolerance, max_iterations=iterations, &
                           max_subspace=n_subspace, guess=guess, verbose=verbose, &
                           energy_offset=energy_offset, symmetrize_singlet=.true., &
                           collapse_to=n_start, n_converge=1, &
                           guard_tolerance=settled)
      if (error%has_error()) return

      result%values = all_roots%values(1:1)
      result%residuals = all_roots%residuals(1:1)
      result%vectors = all_roots%vectors(:, :, 1:1)
      result%iterations = all_roots%iterations
      result%sigma_products = all_roots%sigma_products
      result%converged = all_roots%converged
   end subroutine davidson_lowest_singlet

   subroutine davidson_lowest_of_spin(folded, diagonal, alpha, beta, result, error, &
                                      control, guess)
      !! The lowest state of spin `S = (n_alpha - n_beta)/2`, whatever its symmetry
      !!
      !! `davidson_lowest_singlet` for equal counts, and the same solve for
      !! `n_alpha > n_beta`: starting vectors with a part of every determinant,
      !! guard roots, and a penalty on spin. The component `M_S = S` holds no
      !! lower spin, so a penalty on `S^2` lifts everything but the states
      !! wanted, and there is no exchange of the two spins' strings to use.
      real(dp), intent(in) :: folded(:, :)      !! From `absorb_one_electron`
      real(dp), intent(in) :: diagonal(:, :)    !! From `ci_diagonal`
      type(link_table_t), intent(in) :: alpha, beta
      type(davidson_result_t), intent(out) :: result
         !! One root, its value the energy with the penalty taken off
      type(error_t), intent(inout) :: error
      type(davidson_control_t), intent(in), optional :: control
         !! Defaults if absent. The size of the subspace is chosen here, and
         !! `max_subspace` not looked at.
      real(dp), intent(in), optional :: guess(:, :, :)
         !! (n_alpha_strings, n_beta_strings, 1), a vector to continue from,
         !! already near the state wanted. The solve then keeps the penalty
         !! and drops the rest: no part of every determinant, no guard roots,
         !! at the cost of a solve for one root.

      type(davidson_control_t) :: how
      type(davidson_result_t) :: all_roots
      real(dp), allocatable :: penalised(:, :), shifted(:, :), starts(:, :, :)
      real(dp) :: settled, spin, lift, offset
      integer :: n_roots, n_start, n_subspace, ndet

      if (error%has_error()) return
      if (present(control)) how = control
      if (how%max_iterations == 0) how%max_iterations = 2*DEFAULT_MAX_ITERATIONS
      if (alpha%n_electrons == beta%n_electrons .and. .not. present(guess)) then
         call davidson_lowest_singlet(folded, diagonal, alpha, beta, result, error, &
                                      tolerance=how%tolerance, &
                                      max_iterations=how%max_iterations, &
                                      verbose=how%verbose, energy_offset=how%energy_offset)
         return
      end if
      if (alpha%n_electrons < beta%n_electrons) then
         call error%set(ERROR_VALIDATION, "the lowest state of a spin is looked for "// &
                        "in its component with the most alpha electrons, and this "// &
                        "active space has "//to_char(alpha%n_electrons)//" alpha and "// &
                        to_char(beta%n_electrons)//" beta.")
         return
      end if

      penalised = folded
      shifted = diagonal
      call add_spin_penalty(alpha, beta, SPIN_PENALTY, penalised, shifted, error)
      if (error%has_error()) return
      spin = 0.5_dp*real(alpha%n_electrons - beta%n_electrons, dp)
      lift = SPIN_PENALTY*spin*(spin + 1.0_dp)

      offset = how%energy_offset - lift

      if (present(guess)) then
         call davidson_lowest(penalised, shifted, alpha, beta, 1, result, error, &
                              tolerance=how%tolerance, max_iterations=how%max_iterations, &
                              guess=guess, verbose=how%verbose, energy_offset=offset, &
                              symmetrize_singlet=(alpha%n_electrons == beta%n_electrons))
         if (error%has_error()) return
         result%values = result%values - lift
         return
      end if

      ndet = size(diagonal)
      n_roots = 1 + GUARD_ROOTS
      if (ndet > LARGE_SPACE) then
         n_subspace = GUARD_SUBSPACE_LARGE
         n_start = n_roots
         settled = GUARD_TOLERANCE_LARGE
      else
         n_subspace = GUARD_SUBSPACE
         n_start = STARTS_PER_ROOT*n_roots
         settled = GUARD_TOLERANCE
      end if
      n_roots = min(n_roots, ndet)
      n_start = min(n_start, ndet, n_subspace)

      call starting_vectors(shifted, n_start, .false., starts)
      call davidson_lowest(penalised, shifted, alpha, beta, n_roots, all_roots, error, &
                           tolerance=how%tolerance, max_iterations=how%max_iterations, &
                           max_subspace=n_subspace, guess=starts, verbose=how%verbose, &
                           energy_offset=offset, symmetrize_singlet=.false., &
                           collapse_to=n_start, n_converge=1, &
                           guard_tolerance=settled)
      if (error%has_error()) return

      result%values = all_roots%values(1:1) - lift
      result%residuals = all_roots%residuals(1:1)
      result%vectors = all_roots%vectors(:, :, 1:1)
      result%iterations = all_roots%iterations
      result%sigma_products = all_roots%sigma_products
      result%converged = all_roots%converged
   end subroutine davidson_lowest_of_spin

   subroutine starting_vectors(diagonal, n_start, swapped, guess)
      !! The lowest determinants, each with a little of every other one added
      !!
      !! The added part is pseudo-random, weighted towards determinants of low
      !! energy, and the same on every run.
      real(dp), intent(in) :: diagonal(:, :)   !! (n_alpha_strings, n_beta_strings)
      integer, intent(in) :: n_start
         !! No more than the determinants, or than those with `ia <= ib` when
         !! `swapped`
      logical, intent(in) :: swapped
         !! A determinant and its alpha/beta swap are one vector, as they are
         !! once symmetrised, so only one of the two is taken
      real(dp), allocatable, intent(out) :: guess(:, :, :)
         !! (n_alpha_strings, n_beta_strings, n_start)

      integer :: na, nb

      na = size(diagonal, 1)
      nb = size(diagonal, 2)
      allocate (guess(na, nb, n_start))
      call flat_starting_vectors(int(na, int64)*nb, diagonal, n_start, guess, &
                                 swapped_na=merge(na, 0, swapped))
   end subroutine starting_vectors

   subroutine flat_starting_vectors(n_determinants, diagonal, n_start, guess, swapped_na)
      !! `starting_vectors` over determinants that need not form a rectangle
      integer(int64), intent(in) :: n_determinants
      real(dp), intent(in) :: diagonal(n_determinants)
      integer, intent(in) :: n_start
      real(dp), intent(out) :: guess(n_determinants, n_start)
      integer, intent(in), optional :: swapped_na
         !! Alpha strings of a square rectangle whose determinants and their
         !! alpha/beta swaps count as one. Absent or zero, each is its own.

      integer(int64), parameter :: MULTIPLIER = 48271_int64, MODULUS = 2147483647_int64
      integer(int64), allocatable :: taken(:)
      real(dp) :: lowest
      integer(int64) :: state, pick, i, ia, ib
      integer :: k, na

      na = 0
      if (present(swapped_na)) na = swapped_na
      lowest = minval(diagonal)
      allocate (taken(0))
      state = 1_int64
      do k = 1, n_start
         do i = 1_int64, n_determinants
            state = mod(MULTIPLIER*state, MODULUS)
            guess(i, k) = (2.0_dp*real(state, dp)/real(MODULUS, dp) - 1.0_dp) &
                          /(1.0_dp + diagonal(i) - lowest)
         end do
         guess(:, k) = guess(:, k)*GENERIC_SHARE/norm2(guess(:, k))
         pick = lowest_free(diagonal, taken)
         taken = [taken, pick]
         if (na > 0) then
            ia = mod(pick - 1_int64, int(na, int64)) + 1_int64
            ib = (pick - 1_int64)/na + 1_int64
            taken = [taken, ib + (ia - 1_int64)*na]
         end if
         guess(pick, k) = guess(pick, k) + 1.0_dp
      end do
   end subroutine flat_starting_vectors

   subroutine davidson_flat(operator, diagonal, n_roots, values, vectors, residuals, &
                            iterations_taken, sigma_products, converged, error, &
                            tolerance, max_iterations, max_subspace, guess, verbose, &
                            energy_offset, label, value_label, singlet_na, collapse_to, &
                            n_converge, guard_tolerance)
      !! The `n_roots` lowest eigenpairs of anything that can multiply a vector
      !!
      !! The method itself, over a flat vector. Everything that knows what a
      !! determinant is lives in `operator` and in `diagonal`.
      class(sigma_operator_t), intent(inout) :: operator
      real(dp), intent(in) :: diagonal(:)       !! `<D|H|D>` for every determinant
      integer, intent(in) :: n_roots
      real(dp), allocatable, intent(out) :: values(:), vectors(:, :), residuals(:)
      integer, intent(out) :: iterations_taken
      integer, intent(out) :: sigma_products
         !! Columns handed to the operator, not calls made to it. The two
         !! differ for an operator that overrides `apply_many`; see
         !! `davidson_result_t`.
      logical, intent(out) :: converged
      type(error_t), intent(inout) :: error
      real(dp), intent(in), optional :: tolerance
      integer, intent(in), optional :: max_iterations
      integer, intent(in), optional :: max_subspace
         !! Vectors kept before the subspace is collapsed onto the current Ritz
         !! vectors. Defaults to `max(2*n_roots + 8, 16)`, bounded by the size of
         !! the determinant space.
      real(dp), intent(in), optional :: guess(:, :)
         !! (n_determinants, n_start) starting vectors, `n_start >= n_roots`.
         !! Absent takes `n_roots` unit vectors on the lowest diagonal
         !! elements, which for a CI is the reference determinant and its
         !! nearest neighbours in energy.
         !!
         !! More columns than roots widens the **starting subspace** and does
         !! not ask for more roots: `n_roots` eigenpairs still come back. A
         !! root the `n_roots` lowest diagonal elements cannot reach -- one
         !! the off-diagonal pushes below others whose diagonal sits lower --
         !! is otherwise missed silently, the solver converging cleanly onto
         !! whatever its subspace does span. Columns past `max_subspace` are
         !! dropped.
      logical, intent(in), optional :: verbose
         !! Print a line per iteration, off by default
      real(dp), intent(in), optional :: energy_offset
         !! Added to the eigenvalue before printing, and to nothing else. The
         !! Davidson solves the active-space problem, so its own eigenvalue is
         !! the active energy alone; the caller knows the inactive-plus-nuclear
         !! constant this adds back.
      character(len=*), intent(in), optional :: label
         !! What the iteration table is called. Defaults to the CI this solver
         !! was written for; the electronic Hessian is the other operator that
         !! reaches it, and a verbose run of that has no business claiming to
         !! be a CI.
      character(len=*), intent(in), optional :: value_label
         !! What the eigenvalue column is called, `energy` by default. The same
         !! reason: the lowest eigenvalue of an orbital-rotation Hessian is a
         !! curvature, not an energy.
      integer, intent(in), optional :: singlet_na
         !! Forwarded from `davidson_lowest`'s `symmetrize_singlet`; present
         !! only for the CI operator, never the orbital-rotation Hessian, which
         !! has no alpha/beta strings to swap.
      integer, intent(in), optional :: collapse_to
         !! Ritz vectors kept when the subspace is collapsed, lowest first.
         !! Defaults to one in `KEEP_DIVISOR` of `max_subspace`; raised to at
         !! least `n_roots`, and held to `max_subspace - n_roots` so a collapse
         !! always leaves room for an iteration's expansion.
      integer, intent(in), optional :: n_converge
         !! How many of the lowest roots have to converge for the solve to
         !! end; the rest are tracked -- expanded with their own corrections
         !! and kept through a collapse -- but not waited for. Defaults to
         !! `n_roots`. `converged` and the printed residual are over these.
      real(dp), intent(in), optional :: guard_tolerance
         !! Wait for the roots past `n_converge` after all, but only until
         !! each has a residual under this and lies further above the first
         !! root than that residual, which is how far the nearest eigenvalue
         !! can be. Stops a solve from ending on a root that a slower one is
         !! still on its way down past.

      real(dp), allocatable :: basis(:, :), sigma(:, :), small(:, :), small_values(:)
      character(len=128) :: line, header, name_of_value
      integer(int64) :: tick, last, rate
      real(dp) :: shift
      logical :: loud
      real(dp), allocatable :: ritz(:, :), hritz(:, :), correction(:, :)
      real(dp) :: tol, norm, denominator
      integer(int64) :: ndet, i
      integer :: nsub, nmax, nstart, iterations, iroot, info, added
      integer :: iteration, keep, nc, n_wait
      logical, allocatable :: root_converged(:)

      if (error%has_error()) return
      ndet = size(diagonal, kind=int64)
      iterations_taken = 0
      sigma_products = 0
      converged = .false.
      nc = n_roots
      if (present(n_converge)) nc = max(1, min(n_converge, n_roots))
      n_wait = nc
      if (present(guard_tolerance)) n_wait = n_roots

      tol = DEFAULT_TOLERANCE
      if (present(tolerance)) tol = tolerance
      iterations = DEFAULT_MAX_ITERATIONS
      if (present(max_iterations)) iterations = max_iterations
      nmax = max(2*n_roots + 8, 16)
      if (present(max_subspace)) nmax = max_subspace
      nmax = int(min(int(nmax, int64), ndet))

      if (n_roots < 1 .or. n_roots > ndet) then
         call error%set(ERROR_VALIDATION, "asked for "//to_char(n_roots)// &
                        " roots of a Hamiltonian with "//to_char(ndet)// &
                        " determinants.")
         return
      end if
      if (nmax < n_roots) then
         call error%set(ERROR_VALIDATION, "the subspace is capped at "// &
                        to_char(nmax)//" vectors, which cannot hold "// &
                        to_char(n_roots)//" roots.")
         return
      end if

      ! A guess wider than the roots asked for is a wider starting subspace,
      ! bounded by what the subspace can hold.
      nstart = n_roots
      if (present(guess)) nstart = min(max(size(guess, 2), n_roots), nmax)

      allocate (basis(ndet, nmax), sigma(ndet, nmax))
      allocate (ritz(ndet, n_roots), hritz(ndet, n_roots))
      allocate (correction(ndet, 1))
      allocate (root_converged(n_roots))
      allocate (values(n_roots), residuals(n_roots))

      loud = .false.
      if (present(verbose)) loud = verbose
      shift = 0.0_dp
      if (present(energy_offset)) shift = energy_offset
      name_of_value = "energy"
      if (present(value_label)) name_of_value = value_label
      ! Built rather than a literal, so the column heading lines up with the
      ! `f23.12` the rows are written in whatever the caller named it.
      write (header, "(a,a23,a)") "    iter", trim(name_of_value), &
         "    residual   subspace     sigma       time"
      if (present(label)) then
         call convergence_header(loud, label, trim(header), 74)
      else
         call convergence_header(loud, "CI iterations", trim(header), 74)
      end if

      call system_clock(last, rate)
      call initial_basis(diagonal, nstart, ndet, basis, error, guess, singlet_na)
      if (error%has_error()) return
      nsub = nstart

      ! Sigma for the starting vectors, as one block.
      call operator%apply_many(basis(:, 1:nsub), sigma(:, 1:nsub), error)
      if (error%has_error()) return
      sigma_products = sigma_products + nsub

      do iteration = 1, iterations
         iterations_taken = iteration

         ! The Hamiltonian projected into the subspace, and its eigenpairs.
         allocate (small(nsub, nsub), small_values(nsub))
         call tall_overlap(basis(:, 1:nsub), sigma(:, 1:nsub), small)
         ! Symmetric to rounding; the average is what a symmetric solver would
         ! read anyway and keeps a drifting subspace from biasing a root.
         small = 0.5_dp*(small + transpose(small))
         call pic_syev(small, small_values, jobz="V", uplo="U", info=info)
         if (info /= 0) then
            call error%set(ERROR_VALIDATION, "the Davidson subspace matrix could "// &
                           "not be diagonalized (info = "//to_char(info)//")")
            return
         end if

         ! Ritz vectors and their images, both from the subspace, so no new
         ! sigma products are needed.
         call tall_combine(basis(:, 1:nsub), small(:, 1:n_roots), ritz)
         call tall_combine(sigma(:, 1:nsub), small(:, 1:n_roots), hritz)
         values = small_values(1:n_roots)

         do iroot = 1, n_roots
            call tall_residual(hritz(:, iroot), ritz(:, iroot), small_values(iroot), correction(:, 1))
            residuals(iroot) = tall_norm(correction)
            root_converged(iroot) = residuals(iroot) < tol
            if (present(guard_tolerance) .and. iroot > nc) then
               root_converged(iroot) = root_converged(iroot) .or. &
                                       (residuals(iroot) < guard_tolerance .and. &
                                        small_values(iroot) - small_values(1) > residuals(iroot))
            end if
         end do

         ! Time per iteration rather than a total, as the SCF prints it.
         if (loud) then
            call system_clock(tick)
            write (line, "(i8,f23.12,es12.3,i11,i10,f10.2,a)") &
               iteration, values(1) + shift, maxval(residuals(1:nc)), nsub, sigma_products, &
               real(tick - last, dp)/real(rate, dp), " s"
            call logger%info(trim(line))
            ! Redirected output is block buffered, so without this the rows sit
            ! in a 4 kB buffer and arrive in lumps.
            flush (output_unit)
            last = tick
         end if

         if (all(root_converged(1:n_wait))) then
            converged = .true.
            deallocate (small, small_values)
            exit
         end if

         ! Collapse before growing, so the expansion vectors below are added to
         ! a fresh subspace rather than discarded by it.
         if (nsub + count(.not. root_converged) > nmax) then
            keep = max(n_roots, nmax/KEEP_DIVISOR)
            if (present(collapse_to)) keep = collapse_to
            keep = min(max(keep, n_roots), nmax - n_roots)
            if (keep > n_roots) then
               call tall_rotate(basis(:, 1:nsub), small(:, 1:keep))
               call tall_rotate(sigma(:, 1:nsub), small(:, 1:keep))
            else
               keep = n_roots
               call tall_copy(ritz, basis(:, 1:n_roots))
               call tall_copy(hritz, sigma(:, 1:n_roots))
            end if
            nsub = keep
         end if

         added = 0
         do iroot = 1, n_roots
            if (root_converged(iroot)) cycle
            if (nsub + added >= nmax) exit

            call tall_residual(hritz(:, iroot), ritz(:, iroot), small_values(iroot), correction(:, 1))
            !$omp parallel do default(shared) schedule(static) private(i, denominator)
            do i = 1, ndet
               denominator = small_values(iroot) - diagonal(i)
               if (abs(denominator) < PRECONDITION_FLOOR) then
                  denominator = sign(PRECONDITION_FLOOR, denominator)
               end if
               correction(i, 1) = correction(i, 1)/denominator
            end do
            !$omp end parallel do

            ! Excludes odd-S content from the new direction exactly, rather
            ! than trusting that it was never there: the operator conserves
            ! the symmetric subspace only up to the non-associativity of
            ! floating-point sums, and a correction built from a residual with
            ! a little of that noise would otherwise let it back into the
            ! basis. See `symmetrize_singlet_vector`.
            if (present(singlet_na)) call symmetrize_singlet_vector(correction(:, 1), singlet_na)

            ! Normalise before projecting, so the linear-dependence test below
            ! measures direction rather than magnitude.
            norm = tall_norm(correction)
            if (norm < tiny(1.0_dp)) cycle
            call tall_scale(1.0_dp/norm, correction)
            call project_out(basis(:, 1:nsub + added), correction, norm)

            ! The correction can lie in the subspace while the residual does
            ! not. A Hamiltonian that is nearly its diagonal gives back the
            ! Ritz vector itself, whatever that vector still lacks, and the
            ! solve would stop there. The residual is orthogonal to the
            ! subspace by construction, so it always opens a direction.
            if (norm < LINEAR_DEPENDENCE) then
               call tall_residual(hritz(:, iroot), ritz(:, iroot), small_values(iroot), &
                                  correction(:, 1))
               if (present(singlet_na)) call symmetrize_singlet_vector(correction(:, 1), singlet_na)
               norm = tall_norm(correction)
               if (norm < tiny(1.0_dp)) cycle
               call tall_scale(1.0_dp/norm, correction)
               call project_out(basis(:, 1:nsub + added), correction, norm)
               if (norm < LINEAR_DEPENDENCE) cycle
            end if

            added = added + 1
            call tall_scale(1.0_dp/norm, correction)
            call tall_copy(correction, basis(:, nsub + added:nsub + added))
         end do

         deallocate (small, small_values)

         ! Nothing left to expand with: every direction the residuals point in
         ! is already spanned. The answer is as converged as this subspace can
         ! make it, which for a full space is exactly converged.
         if (added == 0) then
            converged = all(root_converged(1:n_wait))
            exit
         end if

         ! The whole expansion in one call. Each correction was orthogonalised
         ! against the ones before it as it was built, so the block is already
         ! independent and nothing is lost by deferring the products to here.
         call operator%apply_many(basis(:, nsub + 1:nsub + added), &
                                  sigma(:, nsub + 1:nsub + added), error)
         if (error%has_error()) return
         sigma_products = sigma_products + added

         nsub = nsub + added
      end do

      call convergence_footer(loud, converged, iterations_taken, "iterations", 74)
      call move_alloc(ritz, vectors)

      deallocate (basis, sigma, hritz, correction)
      deallocate (root_converged)
   end subroutine davidson_flat

   subroutine project_out(basis, vector, norm)
      !! Remove from a vector its part in the span of an orthonormal set
      !!
      !! Each pass takes every overlap from the same vector and removes them
      !! together.
      ! Twice, because one pass of Gram-Schmidt loses orthogonality when the new
      ! direction is nearly in the subspace already -- which near convergence it
      ! always is.
      real(dp), intent(in) :: basis(:, :)       !! (n_determinants, n_vectors)
      real(dp), intent(inout) :: vector(:, :)   !! (n_determinants, 1)
      real(dp), intent(out) :: norm             !! Of what is left

      real(dp) :: overlaps(size(basis, 2), 1)
      integer :: pass

      do pass = 1, 2
         call tall_overlap(basis, vector, overlaps)
         call tall_remove(basis, overlaps(:, 1), vector(:, 1))
      end do
      norm = tall_norm(vector)
   end subroutine project_out

   subroutine tall_overlap(a, b, c)
      !! `c = a^T b` for two arrays with one row per determinant
      !!
      !! The rows are split across threads and the small products summed: a
      !! BLAS does not split the summed index, and a sequential one leaves the
      !! whole product on one core. Summed as `ROW_GROUPS` describes.
      real(dp), intent(in) :: a(:, :), b(:, :)   !! (n_determinants, m) and (n_determinants, n)
      real(dp), intent(out) :: c(:, :)           !! (m, n)

      real(dp), allocatable :: part(:, :), grouped(:, :, :)
      integer(int64) :: n, low, high, first, last
      integer :: n_groups, group

      n = size(a, 1, kind=int64)
      c = 0.0_dp
      if (n < 1 .or. size(c) < 1) return
      n_groups = int(min(int(ROW_GROUPS, int64), (n + ROW_CHUNK - 1)/ROW_CHUNK))
      allocate (grouped(size(c, 1), size(c, 2), n_groups))

      !$omp parallel default(shared) private(group, low, high, first, last, part)
      allocate (part(size(c, 1), size(c, 2)))
      !$omp do schedule(dynamic)
      do group = 1, n_groups
         call group_rows(n, n_groups, group, low, high)
         grouped(:, :, group) = 0.0_dp
         do first = low, high, ROW_CHUNK
            last = min(first + ROW_CHUNK - 1, high)
            call pic_gemm(a(first:last, :), b(first:last, :), part, transa="T")
            grouped(:, :, group) = grouped(:, :, group) + part
         end do
      end do
      !$omp end do
      deallocate (part)
      !$omp end parallel

      do group = 1, n_groups
         c = c + grouped(:, :, group)
      end do
      deallocate (grouped)
   end subroutine tall_overlap

   pure subroutine group_rows(n, n_groups, group, low, high)
      !! The rows of one of the pieces `ROW_GROUPS` describes
      integer(int64), intent(in) :: n
      integer, intent(in) :: n_groups, group
      integer(int64), intent(out) :: low, high

      low = (int(group - 1, int64)*n)/int(n_groups, int64) + 1_int64
      high = (int(group, int64)*n)/int(n_groups, int64)
   end subroutine group_rows

   subroutine tall_residual(image, vector, value, residual)
      !! `residual = image - value vector`, threaded
      real(dp), intent(in) :: image(:), vector(:)
      real(dp), intent(in) :: value
      real(dp), intent(out) :: residual(:)

      integer(int64) :: i

      !$omp parallel do default(shared) schedule(static) private(i)
      do i = 1_int64, size(residual, kind=int64)
         residual(i) = image(i) - value*vector(i)
      end do
      !$omp end parallel do
   end subroutine tall_residual

   subroutine tall_combine(a, coefficients, out)
      !! `out = a coefficients`, the rows split across threads
      real(dp), intent(in) :: a(:, :)              !! (n_determinants, m)
      real(dp), intent(in) :: coefficients(:, :)   !! (m, n)
      real(dp), intent(out) :: out(:, :)           !! (n_determinants, n)

      integer(int64) :: n, first, last
      integer :: j, k

      n = size(a, 1, kind=int64)
      !$omp parallel do default(shared) schedule(static) private(first, last, j, k)
      do first = 1_int64, n, ROW_CHUNK
         last = min(first + ROW_CHUNK - 1, n)
         do k = 1, size(out, 2)
            out(first:last, k) = 0.0_dp
            do j = 1, size(a, 2)
               out(first:last, k) = out(first:last, k) + coefficients(j, k)*a(first:last, j)
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine tall_combine

   subroutine tall_rotate(a, coefficients)
      !! `a(:, 1:n) = a coefficients` in place, the rows split across threads
      !!
      !! The first `n` columns become combinations of all `m`, a piece of rows
      !! at a time through a buffer of that piece, so no second copy of `a` is
      !! held. The columns past `n` are left as they were.
      real(dp), intent(inout) :: a(:, :)           !! (n_determinants, m)
      real(dp), intent(in) :: coefficients(:, :)   !! (m, n), `n <= m`

      real(dp), allocatable :: piece(:, :)
      integer(int64) :: rows, first, last, width
      integer :: j, k

      rows = size(a, 1, kind=int64)
      !$omp parallel default(shared) private(first, last, width, j, k, piece)
      allocate (piece(ROW_CHUNK, size(coefficients, 2)))
      !$omp do schedule(static)
      do first = 1_int64, rows, ROW_CHUNK
         last = min(first + ROW_CHUNK - 1, rows)
         width = last - first + 1
         do k = 1, size(coefficients, 2)
            piece(1:width, k) = 0.0_dp
            do j = 1, size(a, 2)
               piece(1:width, k) = piece(1:width, k) + coefficients(j, k)*a(first:last, j)
            end do
         end do
         do k = 1, size(coefficients, 2)
            a(first:last, k) = piece(1:width, k)
         end do
      end do
      !$omp end do
      deallocate (piece)
      !$omp end parallel
   end subroutine tall_rotate

   subroutine tall_remove(a, overlaps, v)
      !! `v = v - a overlaps`, the rows split across threads
      real(dp), intent(in) :: a(:, :)        !! (n_determinants, m)
      real(dp), intent(in) :: overlaps(:)    !! (m)
      real(dp), intent(inout) :: v(:)        !! (n_determinants)

      integer(int64) :: n, first, last
      integer :: j

      n = size(a, 1, kind=int64)
      !$omp parallel do default(shared) schedule(static) private(first, last, j)
      do first = 1_int64, n, ROW_CHUNK
         last = min(first + ROW_CHUNK - 1, n)
         do j = 1, size(a, 2)
            v(first:last) = v(first:last) - overlaps(j)*a(first:last, j)
         end do
      end do
      !$omp end parallel do
   end subroutine tall_remove

   subroutine tall_copy(from, to)
      !! `to = from`, threaded
      real(dp), intent(in) :: from(:, :)
      real(dp), intent(out) :: to(:, :)

      integer(int64) :: n, first, last
      integer :: k

      n = size(from, 1, kind=int64)
      !$omp parallel do default(shared) schedule(static) private(first, last, k)
      do first = 1_int64, n, ROW_CHUNK
         last = min(first + ROW_CHUNK - 1, n)
         do k = 1, size(from, 2)
            to(first:last, k) = from(first:last, k)
         end do
      end do
      !$omp end parallel do
   end subroutine tall_copy

   subroutine tall_store(from, to)
      !! `tall_copy` for one vector
      real(dp), intent(in) :: from(:)
      real(dp), intent(out) :: to(:)

      integer(int64) :: i

      !$omp parallel do default(shared) schedule(static) private(i)
      do i = 1_int64, size(from, kind=int64)
         to(i) = from(i)
      end do
      !$omp end parallel do
   end subroutine tall_store

   subroutine tall_fill(value, v)
      !! `v = value`, threaded
      real(dp), intent(in) :: value
      real(dp), intent(out) :: v(:)

      integer(int64) :: i

      !$omp parallel do default(shared) schedule(static) private(i)
      do i = 1_int64, size(v, kind=int64)
         v(i) = value
      end do
      !$omp end parallel do
   end subroutine tall_fill

   subroutine tall_scale(factor, v)
      !! `v = factor v`, threaded
      real(dp), intent(in) :: factor
      real(dp), intent(inout) :: v(:, :)

      integer(int64) :: i
      integer :: k

      do k = 1, size(v, 2)
         !$omp parallel do default(shared) schedule(static) private(i)
         do i = 1_int64, size(v, 1, kind=int64)
            v(i, k) = factor*v(i, k)
         end do
         !$omp end parallel do
      end do
   end subroutine tall_scale

   subroutine tall_normalize(length, v)
      !! `v = v/length`, threaded; not `tall_scale` by the inverse, which rounds
      !! twice
      real(dp), intent(in) :: length
      real(dp), intent(inout) :: v(:)

      integer(int64) :: i

      !$omp parallel do default(shared) schedule(static) private(i)
      do i = 1_int64, size(v, kind=int64)
         v(i) = v(i)/length
      end do
      !$omp end parallel do
   end subroutine tall_normalize

   function tall_largest(v) result(largest)
      !! The largest modulus of a vector's elements, threaded
      real(dp), intent(in) :: v(:)
      real(dp) :: largest

      integer(int64) :: i

      largest = 0.0_dp
      !$omp parallel do default(shared) schedule(static) private(i) reduction(max: largest)
      do i = 1_int64, size(v, kind=int64)
         largest = max(largest, abs(v(i)))
      end do
      !$omp end parallel do
   end function tall_largest

   function tall_norm(v) result(norm)
      !! The Euclidean length of the first column of `v`, from `tall_dot`
      real(dp), intent(in) :: v(:, :)
      real(dp) :: norm

      norm = sqrt(tall_dot(v(:, 1), v(:, 1)))
   end function tall_norm

   function tall_dot(a, b) result(total)
      !! `a . b` over the determinants, to the last digit
      !!
      !! A compensated sum. A CI vector is one coefficient near one and
      !! millions near nothing, and a plain running sum loses the small squares
      !! against the large one: the length of an eleven-million-determinant
      !! vector came out wrong in the eleventh digit, which is a subspace that
      !! is not orthonormal and a residual that cannot fall below that times
      !! the energy. Threaded, and summed as `ROW_GROUPS` describes.
      real(dp), intent(in) :: a(:), b(:)
      real(dp) :: total

      real(dp), allocatable :: grouped(:)
      real(dp) :: partial, lost, term, next
      integer(int64) :: n, low, high, i
      integer :: n_groups, group

      ! TODO(mqc): the compensation is arithmetic a compiler allowed to
      ! reassociate floating point may simplify away -- Intel's default model,
      ! `nvfortran -fast` -- which would bring back the stall this exists to
      ! prevent. Checked with gfortran only; `dominant_coefficient_does_not_stall`
      ! in `test_mqc_davidson` is the test that would show it.
      n = size(a, kind=int64)
      total = 0.0_dp
      if (n < 1) return
      n_groups = int(min(int(ROW_GROUPS, int64), (n + ROW_CHUNK - 1)/ROW_CHUNK))
      allocate (grouped(n_groups))
      !$omp parallel do default(shared) schedule(dynamic) &
      !$omp   private(group, low, high, i, partial, lost, term, next)
      do group = 1, n_groups
         call group_rows(n, n_groups, group, low, high)
         partial = 0.0_dp
         lost = 0.0_dp
         do i = low, high
            term = a(i)*b(i)
            next = partial + term
            if (abs(partial) >= abs(term)) then
               lost = lost + ((partial - next) + term)
            else
               lost = lost + ((term - next) + partial)
            end if
            partial = next
         end do
         grouped(group) = partial + lost
      end do
      !$omp end parallel do

      lost = 0.0_dp
      do group = 1, n_groups
         term = grouped(group)
         next = total + term
         if (abs(total) >= abs(term)) then
            lost = lost + ((total - next) + term)
         else
            lost = lost + ((term - next) + total)
         end if
         total = next
      end do
      total = total + lost
   end function tall_dot

   subroutine symmetrize_singlet_vector(v, na)
      !! `c(ia, ib) -> (c(ia,ib) + c(ib,ia))/2` on a flat `(na*na)` CI vector
      !!
      !! Excludes every odd-`S` component exactly when `na` is both the alpha
      !! and the beta string count for the same `(n_active, n_electrons)`, so
      !! that the two string orders are the same table (see
      !! `davidson_lowest`'s `symmetrize_singlet`). `v` is addressed the way
      !! `reshape(v, [na, na])` would shape it: `v(ia + (ib-1)*na)`.
      real(dp), intent(inout) :: v(:)
      integer, intent(in) :: na

      call keep_exchange_parity(v, na, 1)
   end subroutine symmetrize_singlet_vector

   subroutine keep_exchange_parity(v, na, parity)
      !! `c(ia, ib) -> (c(ia,ib) + parity c(ib,ia))/2` on a flat `(na*na)` vector
      !!
      !! The part of `v` that is even under exchanging the two spins' strings
      !! for `parity` +1, the odd part for -1. `v` is addressed as
      !! `v(ia + (ib-1)*na)`. Each pair of elements is one thread's.
      real(dp), intent(inout) :: v(:)
      integer, intent(in) :: na
      integer, intent(in) :: parity

      integer, parameter :: TILE = 64
      real(dp) :: averaged, sign_of
      integer :: ia, ib, i0, j0

      sign_of = real(parity, dp)
      !$omp parallel do default(shared) schedule(dynamic) private(i0, j0, ia, ib, averaged)
      do j0 = 1, na, TILE
         do i0 = j0, na, TILE
            do ib = j0, min(j0 + TILE - 1, na)
               do ia = max(i0, ib), min(i0 + TILE - 1, na)
                  averaged = 0.5_dp*(v(ia + (ib - 1)*na) + sign_of*v(ib + (ia - 1)*na))
                  v(ia + (ib - 1)*na) = averaged
                  v(ib + (ia - 1)*na) = sign_of*averaged
               end do
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine keep_exchange_parity

   subroutine initial_basis(diagonal, n_start, ndet, basis, error, guess, singlet_na)
      !! Starting vectors: the supplied ones, or the lowest determinants
      !!
      !! The linear-dependence test here is on the *fraction* of a guess
      !! column that survives projection, for the reason `LINEAR_DEPENDENCE`
      !! gives: a test against an absolute length is a test of how long the
      !! caller happened to make its vectors. Comparing the surviving length
      !! against the column's own length is scale-free without rescaling the
      !! column, which would round every well-conditioned guess for the sake
      !! of the degenerate ones.
      !!
      !! Without a guess, `lowest_free` cannot come back empty: this branch
      !! takes `n_start` determinants out of `ndet`, `davidson_flat` refuses
      !! `n_roots > ndet` before calling here, and the widening it does after
      !! that is bounded by a subspace already capped at `ndet`.
      real(dp), intent(in) :: diagonal(:)
      integer, intent(in) :: n_start
         !! Columns of `basis` to fill. More than the roots asked for is a
         !! wider starting subspace; a guess narrower than this is topped up
         !! from the lowest free diagonal elements, as an absent one is.
      integer(int64), intent(in) :: ndet
      real(dp), intent(inout) :: basis(:, :)
      type(error_t), intent(inout) :: error
         !! Set when a guess column cannot be replaced by any determinant
      real(dp), intent(in), optional :: guess(:, :)
      integer, intent(in), optional :: singlet_na
         !! Present only under singlet symmetrisation (see `davidson_flat`).
         !! Every column, guess or fallback unit vector, is symmetrised before
         !! it is measured or projected, so a guess (or a fallback unit vector
         !! that happens to be the swap of an earlier one) that carries no
         !! singlet content is correctly treated as dependent and replaced,
         !! rather than seeding the subspace with a vector the operator will
         !! never move.

      integer(int64), allocatable :: taken(:)
      integer(int64) :: pick
      real(dp) :: norm, length
      integer :: iroot, n_guess

      allocate (taken(0))

      if (present(singlet_na)) then
         n_guess = 0
         if (present(guess)) n_guess = size(guess, 2)
         do iroot = 1, n_start
            if (iroot <= n_guess) then
               call tall_copy(guess(:, iroot:iroot), basis(:, iroot:iroot))
            else
               basis(:, iroot) = 0.0_dp
            end if
            call symmetrize_singlet_vector(basis(:, iroot), singlet_na)
            length = sqrt(tall_dot(basis(:, iroot), basis(:, iroot)))
            norm = project_out_earlier(basis, iroot)
            do while (norm <= LINEAR_DEPENDENCE*max(length, tiny(1.0_dp)))
               pick = lowest_free(diagonal, taken)
               if (pick == 0) then
                  call error%set(ERROR_VALIDATION, "starting vector "//to_char(iroot)// &
                                 " is spanned by the ones before it, and all "// &
                                 to_char(ndet)//" determinants have already been "// &
                                 "used to replace one.")
                  deallocate (taken)
                  return
               end if
               taken = [taken, pick]
               basis(:, iroot) = 0.0_dp
               basis(pick, iroot) = 1.0_dp
               call symmetrize_singlet_vector(basis(:, iroot), singlet_na)
               length = sqrt(tall_dot(basis(:, iroot), basis(:, iroot)))
               norm = project_out_earlier(basis, iroot)
            end do
            call tall_normalize(norm, basis(:, iroot))
         end do
         deallocate (taken)
         return
      end if

      if (present(guess)) then
         do iroot = 1, n_start
            if (iroot <= size(guess, 2)) then
               call tall_copy(guess(:, iroot:iroot), basis(:, iroot:iroot))
            else
               ! Past the end of the guess. A zero column has zero length, so
               ! the fallback below takes it as dependent and fills it from the
               ! determinants, which is what an absent guess would have done.
               basis(:, iroot) = 0.0_dp
            end if
            length = sqrt(tall_dot(basis(:, iroot), basis(:, iroot)))
            norm = project_out_earlier(basis, iroot)
            ! A supplied vector the earlier ones already span leaves nothing
            ! behind to normalise, and a near-null column makes every Ritz
            ! vector built on it meaningless. Fall back to the lowest
            ! determinant still free, which is where an absent guess would
            ! have started, and keep falling back until something survives.
            do while (norm <= LINEAR_DEPENDENCE*length)
               pick = lowest_free(diagonal, taken)
               if (pick == 0) then
                  ! Every determinant has been spent and the column is still
                  ! null. Keeping it would seed the subspace with noise and
                  ! report the resulting Ritz values as eigenvalues, so the
                  ! solve stops instead.
                  call error%set(ERROR_VALIDATION, "starting vector "//to_char(iroot)// &
                                 " is spanned by the ones before it, and all "// &
                                 to_char(ndet)//" determinants have already been "// &
                                 "used to replace one.")
                  deallocate (taken)
                  return
               end if
               taken = [taken, pick]
               basis(:, iroot) = 0.0_dp
               basis(pick, iroot) = 1.0_dp
               length = 1.0_dp
               norm = project_out_earlier(basis, iroot)
            end do
            call tall_normalize(norm, basis(:, iroot))
         end do
         deallocate (taken)
         return
      end if

      basis(:, 1:n_start) = 0.0_dp
      do iroot = 1, n_start
         ! Never zero here; see the note on the routine.
         pick = lowest_free(diagonal, taken)
         taken = [taken, pick]
         basis(pick, iroot) = 1.0_dp
      end do
      deallocate (taken)
   end subroutine initial_basis

   pure function lowest_free(diagonal, taken) result(pick)
      !! The determinant of lowest diagonal energy not already spoken for
      real(dp), intent(in) :: diagonal(:)
      integer(int64), intent(in) :: taken(:)   !! Those that are
      integer(int64) :: pick
         !! Zero when every determinant has been taken

      real(dp) :: best
      integer(int64) :: i

      pick = 0_int64
      best = huge(1.0_dp)
      do i = 1_int64, size(diagonal, kind=int64)
         if (.not. diagonal(i) < best) cycle
         if (any(taken == i)) cycle
         best = diagonal(i)
         pick = i
      end do
   end function lowest_free

   function project_out_earlier(basis, iroot) result(norm)
      !! Project columns 1 to `iroot - 1` out of column `iroot`, in place
      !!
      !! Twice, for the same reason the expansion loop does it twice: one
      !! pass of Gram-Schmidt loses orthogonality when the column is nearly
      !! in the subspace already, and a column nearly in the subspace is the
      !! entire input domain of the fallback this feeds. A single pass leaves
      !! a residue of the earlier columns behind, which is then divided by a
      !! small norm and blown up into the basis.
      real(dp), intent(inout) :: basis(:, :)
      integer, intent(in) :: iroot
      real(dp) :: norm
         !! What is left of the column's length, before it is normalised

      real(dp) :: overlap
      integer :: j, pass

      do pass = 1, 2
         do j = 1, iroot - 1
            overlap = tall_dot(basis(:, j), basis(:, iroot))
            basis(:, iroot) = basis(:, iroot) - overlap*basis(:, j)
         end do
      end do
      norm = sqrt(tall_dot(basis(:, iroot), basis(:, iroot)))
   end function project_out_earlier

end module mqc_davidson
