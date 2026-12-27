!! How a restricted CI vector follows a change of its Hamiltonian
module mqc_ormas_response
   !! The first-order response of an ORMAS wave function to a perturbation of
   !! its integrals, as density matrices.
   !!
   !! For `H -> H + lambda V` the lowest eigenvector `c` moves by `lambda x`,
   !!
   !!     (H - E) x = -(V - <c|V|c>) c,     <c|x> = 0
   !!
   !! and the density matrices by `<c|..|x> + <x|..|c>`. With `V` the active
   !! Hamiltonian differentiated along an orbital rotation, that is the coupling
   !! an orbital Hessian at fixed CI coefficients leaves out.
   !!
   !! The state need not be the lowest of the space, only the lowest of its
   !! spin.
   !!
   !! A state may also be degenerate with another of its spin, as either
   !! component of the first singlet of O2 is. A change that keeps them so mixes
   !! them freely, at no cost in energy, and the response is taken without the
   !! partner.
   !!
   !! Second-order MCSCF with the orbitals and the CI vector coupled is
   !! Lengsfield's, J. Chem. Phys. 73, 382 (1980), and Werner and Meyer's,
   !! J. Chem. Phys. 73, 2342 (1980); for a complete active space, Siegbahn,
   !! Almlof, Heiberg and Roos's, J. Chem. Phys. 74, 2384 (1981); and see Werner
   !! and Knowles, J. Chem. Phys. 82, 5053 (1985). The restricted spaces are
   !! Ivanic's, J. Chem. Phys. 119, 9364 (2003). Folding the CI's response into
   !! the products of an orbital-only Hessian, as here, eliminates the CI block
   !! of their coupled equations. The implementation is this repository's own.
   ! `x` has the spin of `c`, since no `V` made of integrals changes it, so a
   ! penalty on the other spins leaves `x` what it was and makes `H - E`
   ! positive on them. It is put on where a solve fails without it.
   use pic_types, only: dp, int64
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_determinants, only: link_table_t
   use mqc_ci, only: absorb_one_electron
   use mqc_ormas_space, only: ormas_space_t, ormas_closure_t, build_ormas_closure, &
                              ormas_strings
   use mqc_ormas_ci, only: closed_split_t, split_closed_subspaces, fold_closed_shell, &
                           build_ormas_links, ormas_diagonal, &
                           ormas_transition_densities, &
                           penalise_spin
   use mqc_ormas_product, only: ormas_plan_t, plan_ormas_product, ormas_product, &
                                average_exchange, ormas_exchange_parity, ormas_one_electron, &
                                ormas_one_electron_overlaps
   use mqc_davidson, only: tall_dot, tall_fill, tall_largest, tall_normalize, &
                           tall_store
   implicit none
   private

   public :: ormas_response_t

   integer, parameter :: MAX_CYCLES = 200
      !! Conjugate-gradient cycles of one response
   real(dp), parameter :: DEFAULT_TOLERANCE = 1.0e-6_dp
      !! Residual of the response equations relative to their right-hand side
   real(dp), parameter :: DIAGONAL_FLOOR = 1.0e-2_dp
      !! Smallest `<D|H|D> - E` the preconditioner divides by, in hartree

   real(dp), parameter :: NO_CHANGE = 1.0e-13_dp
      !! Largest change of an integral, in hartree, that is the rounding of the
      !! integrals it came from and moves no vector. A rotation of an inactive
      !! orbital into a closed subspace leaves nothing else.

   real(dp), parameter :: ROUNDING = 1.0e-13_dp
      !! What `V c` has beside a multiple of `c` is nothing below this share of
      !! it, and the vector has no response

   integer, parameter :: MAX_PARTNERS = 4
      !! States degenerate with the one responding that are looked for
   real(dp), parameter :: DEGENERATE = 1.0e-6_dp
      !! Hartree. Two states this close are taken for degenerate
   real(dp), parameter :: TOO_LONG = 1.0e3_dp
      !! Length of a response over that of its right-hand side, per hartree,
      !! past which something lies within a millihartree and a partner is looked
      !! for.
   ! Two energies equal to rounding differ by some 1e-13, and divided by that
   ! a coupling of rounding passes for solved.
   real(dp), parameter :: PARTNER_COUPLING = 1.0e-5_dp
      !! Hartree per radian. A change that couples the state to a partner by
      !! more than this splits them, and the lower one then has a cusp there
      !! and no curvature
   real(dp), parameter :: PARTNER_SHIFT = 1.0e-4_dp
      !! What the inverse iteration for a partner adds to `H - E`
   real(dp), parameter :: PARTNER_RESIDUAL = 1.0e-9_dp
      !! Residual norm of a partner found
   integer, parameter :: PARTNER_STEPS = 12
      !! Steps of that iteration, each some hundred times nearer

   type :: ormas_response_t
      !! A restricted CI and its lowest state, ready to be perturbed
      integer :: n_orbitals = 0                 !! Active orbitals, closed ones included
      type(closed_split_t) :: split
      type(ormas_space_t) :: space              !! Without the closed subspaces
      type(ormas_closure_t) :: closure
      type(link_table_t) :: alpha_table, beta_table
      type(ormas_plan_t) :: plan
      real(dp), allocatable :: h1e(:, :), eri(:, :, :, :)
         !! The active integrals `prepare` was given, for `build_hamiltonian`
      logical :: penalised = .false.
         !! Whether the Hamiltonian carries the penalty on other spins
      real(dp), allocatable :: vector(:)        !! (space%n_determinants), normalised
      real(dp), allocatable :: partners(:, :)
         !! (space%n_determinants, MAX_PARTNERS), orthonormal states degenerate
         !! with `vector`, the first `n_partners` of them
      integer :: n_partners = 0
      logical :: no_more_partners = .false.
         !! A search since `prepare` found none
      real(dp), allocatable :: diagonal(:)      !! (space%n_determinants), `<D|H|D> - E`
      real(dp), allocatable :: dm1(:, :)        !! (n_orbitals, n_orbitals), of the state
      real(dp) :: energy = 0.0_dp
         !! Of `vector` over `space`, with what `penalise_spin` adds to it
      logical :: even = .false.
         !! Whether `vector` is even to the bit under exchanging the spins'
         !! strings, and every vector of its response is to be kept so
      integer :: products = 0                   !! Hamiltonian products spent so far
      integer :: density_builds = 0             !! Transition densities built so far
      integer :: unsolved = 0
         !! Responses since `prepare` that did not reach their tolerance. What
         !! `respond` returned for them is as far as the solve got, down to no
         !! response at all, and a Hessian made of it is not the Hessian.
   contains
      procedure :: prepare => response_prepare
      procedure :: respond => response_respond
      procedure :: perturb => response_perturb
      procedure :: multiply => response_multiply
      procedure :: change_of_densities => response_change_of_densities
      procedure :: moved_state => response_moved_state
      procedure :: rotated_state => response_rotated_state
      procedure :: rotated_overlaps => response_rotated_overlaps
      procedure :: project => project_states
      procedure :: find_partner
      procedure :: forget_partners
      procedure :: penalise => response_penalise
      procedure :: destroy => response_destroy
   end type ormas_response_t

contains

   subroutine response_prepare(this, space, h1e, eri, ci, dm1, error, spin_penalty)
      !! Tables, diagonal and energy, once per Hamiltonian
      class(ormas_response_t), intent(inout) :: this
      type(ormas_space_t), intent(in) :: space
      real(dp), intent(in) :: h1e(:, :), eri(:, :, :, :)   !! Active, chemist (pq|rs)
      real(dp), intent(in) :: ci(:)
         !! (space%n_determinants) the converged vector, as `ormas_solve` gives it
      real(dp), intent(in) :: dm1(:, :)    !! Its one-particle density
      type(error_t), intent(inout) :: error
      logical, intent(in), optional :: spin_penalty
         !! Penalise other spins than that of `ci` from the start, for a state
         !! known to have one of them below it. Absent is no, and `respond` finds
         !! out: what it costs is the solve that failed.

      integer(int64), allocatable :: alpha(:), beta(:)

      call this%destroy()
      if (error%has_error()) return
      this%n_orbitals = space%n_active_orbitals
      this%dm1 = dm1
      call split_closed_subspaces(space, this%split, error)
      if (error%has_error()) return
      allocate (this%vector, mold=ci)
      call tall_store(ci, this%vector)
      this%h1e = h1e
      this%eri = eri
      if (this%split%reduced) then
         this%space = this%split%open
         if (allocated(this%split%sign)) call change_signs(this%split%sign, this%vector)
      else
         this%space = space
      end if

      call ormas_strings(this%space, alpha, beta, error)
      call build_ormas_closure(this%space, this%closure, error)
      call build_ormas_links(this%space, alpha, .true., this%alpha_table, error)
      call build_ormas_links(this%space, beta, .false., this%beta_table, error)
      if (this%space%n_alpha == this%space%n_beta .and. .not. error%has_error()) then
         this%even = ormas_exchange_parity(this%space, this%vector) == 1
      end if
      if (present(spin_penalty)) this%penalised = spin_penalty
      call build_hamiltonian(this, error)
   end subroutine response_prepare

   subroutine build_hamiltonian(this, error)
      !! The product's tables, the diagonal and the energy, with the penalty on
      !! spin if `penalised`
      type(ormas_response_t), intent(inout) :: this
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: active(:, :, :, :)
      real(dp), allocatable :: h_open(:, :), eri_open(:, :, :, :), folded(:, :), image(:)
      integer(int64), allocatable :: alpha(:), beta(:)
      real(dp) :: closed_energy
      integer(int64) :: i

      if (error%has_error()) return
      active = this%eri
      if (this%penalised) call penalise_spin(active)
      if (this%split%reduced) then
         call fold_closed_shell(this%split, this%h1e, active, h_open, eri_open, closed_energy)
      else
         h_open = this%h1e
         call move_alloc(active, eri_open)
      end if
      call ormas_strings(this%space, alpha, beta, error)
      if (allocated(this%diagonal)) deallocate (this%diagonal)
      call ormas_diagonal(this%space, alpha, beta, h_open, eri_open, this%diagonal, error)
      call absorb_one_electron(h_open, eri_open, this%space%n_alpha + this%space%n_beta, &
                               folded, error)
      call plan_ormas_product(this%space, this%alpha_table, this%beta_table, this%plan, &
                              error, folded)
      if (error%has_error()) return
      if (.not. this%plan%usable) then
         call error%set(ERROR_VALIDATION, "the active integrals lack the symmetry of a "// &
                        "Hamiltonian, so the restricted CI's response cannot be worked out.")
         return
      end if
      ! Exactly even, for the reason `solve_in_space` gives.
      if (this%space%n_alpha == this%space%n_beta) then
         call average_exchange(this%space, this%diagonal)
      end if

      allocate (image(this%space%n_determinants))
      call ormas_product(this%space, this%closure, this%plan, this%vector, image)
      this%energy = tall_dot(this%vector, image)
      !$omp parallel do default(shared) schedule(static) private(i)
      do i = 1_int64, size(this%diagonal, kind=int64)
         this%diagonal(i) = this%diagonal(i) - this%energy
      end do
      !$omp end parallel do
   end subroutine build_hamiltonian

   subroutine response_respond(this, dh1e, deri, ddm1, ddm2, error, tolerance)
      !! The densities' first-order change under a change of the integrals
      !!
      !! A solve that stops short is not an error, since a step made of it is
      !! still a step; it is counted in `unsolved`, for whoever concludes
      !! something from the result.
      class(ormas_response_t), intent(inout) :: this
      real(dp), intent(in) :: dh1e(:, :), deri(:, :, :, :)
         !! Change of the active integrals, with the symmetry of integrals
      real(dp), allocatable, intent(out) :: ddm1(:, :), ddm2(:, :, :, :)
         !! Laid out as `ormas_density_matrices` lays out the densities
      type(error_t), intent(inout) :: error
      real(dp), intent(in), optional :: tolerance
         !! Residual relative to the right-hand side; `DEFAULT_TOLERANCE` if absent

      real(dp), allocatable :: right(:), shift(:)
      real(dp) :: length, tol, coupling
      integer :: k
      logical :: solved, found

      if (error%has_error()) return
      tol = DEFAULT_TOLERANCE
      if (present(tolerance)) tol = tolerance

      call this%perturb(dh1e, deri, right, error)
      if (error%has_error()) return
      right = -right
      allocate (shift(size(right, kind=int64)))
      call solve_response(this, right, tol, shift, solved)
      ! The usual way to fail is a state of another spin below this one. The
      ! penalty takes it away; it is not there from the start because the
      ! products with it cost up to half as much again, and most states are
      ! their space's lowest.
      if (.not. solved .and. .not. this%penalised) then
         call this%penalise(error)
         if (error%has_error()) return
         call solve_response(this, right, tol, shift, solved)
      end if
      length = sqrt(tall_dot(right, right))
      do while (this%n_partners < MAX_PARTNERS)
         if (solved .and. (this%no_more_partners .or. &
                           sqrt(tall_dot(shift, shift)) <= TOO_LONG*length)) exit
         call this%find_partner(right, shift, found)
         if (.not. found) exit
         call solve_response(this, right, tol, shift, solved)
      end do
      coupling = 0.0_dp
      do k = 1, this%n_partners
         coupling = max(coupling, abs(tall_dot(this%partners(:, k), right)))
      end do
      if (.not. solved .or. coupling > PARTNER_COUPLING) this%unsolved = this%unsolved + 1

      call this%change_of_densities(shift, ddm1, ddm2, error)
   end subroutine response_respond

   subroutine response_perturb(this, dh1e, deri, image, error)
      !! `(V - <V>) c`, for a change `V` of the integrals; one product
      class(ormas_response_t), intent(inout) :: this
      real(dp), intent(in) :: dh1e(:, :), deri(:, :, :, :)
         !! Change of the active integrals, with the symmetry of integrals
      real(dp), allocatable, intent(out) :: image(:)
         !! (space%n_determinants), exactly zero for a change that moves nothing
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: h_open(:, :), eri_open(:, :, :, :), folded(:, :)
      real(dp), allocatable :: even1(:, :), even2(:, :, :, :)
      type(ormas_plan_t) :: change
      real(dp) :: closed_energy, length

      if (error%has_error()) return
      allocate (image(this%space%n_determinants))
      call tall_fill(0.0_dp, image)
      if (this%split%reduced) then
         ! Linear in the integrals, so the change folds as they do.
         call fold_closed_shell(this%split, dh1e, deri, even1, even2, closed_energy)
         call symmetric_integrals(even1, even2, h_open, eri_open)
      else
         call symmetric_integrals(dh1e, deri, h_open, eri_open)
      end if
      if (max(maxval(abs(h_open)), maxval(abs(eri_open))) < NO_CHANGE) return
      call absorb_one_electron(h_open, eri_open, this%space%n_alpha + this%space%n_beta, &
                               folded, error)
      call plan_ormas_product(this%space, this%alpha_table, this%beta_table, change, error, &
                              folded)
      if (error%has_error()) return
      if (.not. change%usable) then
         call error%set(ERROR_VALIDATION, "the change of the active integrals lacks their "// &
                        "symmetry, so the restricted CI's response to it cannot be worked out.")
         return
      end if
      call ormas_product(this%space, this%closure, change, this%vector, image)
      this%products = this%products + 1
      ! Twice: what one projection leaves of the state is rounding of `V c`, and
      ! where the change moves the vector little or not at all that is a large
      ! part of the right-hand side. `H - E` is zero on it, and the solve took
      ! it to curvatures of 1e14.
      length = sqrt(tall_dot(image, image))
      call project_out(this%vector, image)
      call project_out(this%vector, image)
      if (sqrt(tall_dot(image, image)) <= ROUNDING*length) call tall_fill(0.0_dp, image)
   end subroutine response_perturb

   subroutine response_multiply(this, vector, image)
      !! `(H - E) x` without the state and its partners; one product
      class(ormas_response_t), intent(inout) :: this
      real(dp), intent(in) :: vector(:)   !! (space%n_determinants), orthogonal to them
      real(dp), intent(out) :: image(:)

      integer(int64) :: i

      call ormas_product(this%space, this%closure, this%plan, vector, image)
      this%products = this%products + 1
      !$omp parallel do default(shared) schedule(static) private(i)
      do i = 1_int64, size(image, kind=int64)
         image(i) = image(i) - this%energy*vector(i)
      end do
      !$omp end parallel do
      call this%project(image)
   end subroutine response_multiply

   subroutine response_change_of_densities(this, shift, ddm1, ddm2, error)
      !! `<c|..|x> + <x|..|c>`, with the closed subspaces put back
      class(ormas_response_t), intent(inout) :: this
      real(dp), intent(in) :: shift(:)   !! (space%n_determinants) `x`, orthogonal to the state
      real(dp), allocatable, intent(out) :: ddm1(:, :), ddm2(:, :, :, :)
         !! Laid out as `ormas_density_matrices` lays out the densities
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: open1(:, :), open2(:, :, :, :)

      if (error%has_error()) return
      if (tall_largest(shift) > 0.0_dp) then
         call ormas_transition_densities(this%space, this%vector, shift, open1, open2, error)
         this%density_builds = this%density_builds + 1
         if (error%has_error()) return
      else
         associate (n => this%space%n_active_orbitals)
            allocate (open1(n, n), open2(n, n, n, n))
         end associate
         open1 = 0.0_dp
         open2 = 0.0_dp
      end if
      call unfold_change(this, open1, open2, ddm1, ddm2)
   end subroutine response_change_of_densities

   function response_moved_state(this, shift, scale) result(moved)
      !! `c + scale x`, normalised, over the space `prepare` was given
      class(ormas_response_t), intent(in) :: this
      real(dp), intent(in) :: shift(:)   !! (space%n_determinants) `x`
      real(dp), intent(in) :: scale
      real(dp), allocatable :: moved(:)

      allocate (moved, mold=this%vector)
      call tall_store(this%vector, moved)
      call add_multiple(scale, shift, moved)
      if (this%even) call average_exchange(this%space, moved)
      call tall_normalize(sqrt(tall_dot(moved, moved)), moved)
      if (allocated(this%split%sign)) call change_signs(this%split%sign, moved)
   end function response_moved_state

   subroutine response_rotated_state(this, kappa, image)
      !! What a rotation among the active orbitals makes of the state, to first
      !! order and as far as the space holds it, without the state and its
      !! partners
      class(ormas_response_t), intent(in) :: this
      real(dp), intent(in) :: kappa(:, :)
         !! (n_orbitals, n_orbitals), antisymmetric. A closed subspace's
         !! orbitals take no part: rotating one leaves the space.
      real(dp), intent(out) :: image(:)       !! (space%n_determinants)

      if (this%split%reduced) then
         associate (o => this%split%open_orbital)
            call ormas_one_electron(this%space, this%alpha_table, this%beta_table, &
                                    kappa(o, o), this%vector, image)
         end associate
      else
         call ormas_one_electron(this%space, this%alpha_table, this%beta_table, kappa, &
                                 this%vector, image)
      end if
      if (this%even) call average_exchange(this%space, image)
      call this%project(image)
   end subroutine response_rotated_state

   subroutine response_rotated_overlaps(this, vector, overlaps)
      !! `<y|v>` with the `rotated_state` of every pair: element `(p, q)` for
      !! `kappa_pq = 1 = -kappa_qp`
      class(ormas_response_t), intent(in) :: this
      real(dp), intent(in) :: vector(:)
         !! (space%n_determinants), orthogonal to the state and its partners
      real(dp), allocatable, intent(out) :: overlaps(:, :)   !! (n_orbitals, n_orbitals)

      real(dp), allocatable :: open (:, :)

      allocate (overlaps(this%n_orbitals, this%n_orbitals), source=0.0_dp)
      associate (n => this%space%n_active_orbitals)
         allocate (open (n, n))
      end associate
      call ormas_one_electron_overlaps(this%space, this%alpha_table, this%beta_table, vector, &
                                       this%vector, open)
      open = open - transpose(open)
      if (this%split%reduced) then
         overlaps(this%split%open_orbital, this%split%open_orbital) = open
      else
         overlaps = open
      end if
   end subroutine response_rotated_overlaps

   subroutine response_penalise(this, error)
      !! Put the penalty on other spins into the Hamiltonian
      class(ormas_response_t), intent(inout) :: this
      type(error_t), intent(inout) :: error

      this%penalised = .true.
      this%no_more_partners = .false.
      call build_hamiltonian(this, error)
   end subroutine response_penalise

   subroutine symmetric_integrals(h1e, eri, h_even, eri_even)
      !! The integrals averaged over their permutational symmetry
      !!
      !! They have it already, to rounding of the larger numbers they were made
      !! from, which for a small change is not to rounding of itself.
      real(dp), intent(in) :: h1e(:, :), eri(:, :, :, :)
      real(dp), allocatable, intent(out) :: h_even(:, :), eri_even(:, :, :, :)

      integer :: n, p, q, r, s

      n = size(h1e, 1)
      h_even = 0.5_dp*(h1e + transpose(h1e))
      allocate (eri_even(n, n, n, n))
      do s = 1, n
         do r = 1, n
            do q = 1, n
               do p = 1, n
                  eri_even(p, q, r, s) = 0.125_dp*(eri(p, q, r, s) + eri(q, p, r, s) &
                                                   + eri(p, q, s, r) + eri(q, p, s, r) &
                                                   + eri(r, s, p, q) + eri(r, s, q, p) &
                                                   + eri(s, r, p, q) + eri(s, r, q, p))
               end do
            end do
         end do
      end do
   end subroutine symmetric_integrals

   subroutine project_out(unit, vector)
      !! Take a normalised vector out of another
      real(dp), intent(in) :: unit(:)
      real(dp), intent(inout) :: vector(:)

      call add_multiple(-tall_dot(unit, vector), unit, vector)
   end subroutine project_out

   subroutine add_multiple(factor, x, y)
      !! `y = y + factor x` over the determinants, threaded
      real(dp), intent(in) :: factor
      real(dp), intent(in) :: x(:)
      real(dp), intent(inout) :: y(:)

      integer(int64) :: i

      !$omp parallel do default(shared) schedule(static) private(i)
      do i = 1_int64, size(y, kind=int64)
         y(i) = y(i) + factor*x(i)
      end do
      !$omp end parallel do
   end subroutine add_multiple

   subroutine change_signs(sign_of, vector)
      !! A vector times the signs of `closed_split_t`, threaded
      real(dp), intent(in) :: sign_of(:)
      real(dp), intent(inout) :: vector(:)

      integer(int64) :: i

      !$omp parallel do default(shared) schedule(static) private(i)
      do i = 1_int64, size(vector, kind=int64)
         vector(i) = sign_of(i)*vector(i)
      end do
      !$omp end parallel do
   end subroutine change_signs

   subroutine project_states(this, vector)
      !! Take the state and its partners out of a vector
      class(ormas_response_t), intent(in) :: this
      real(dp), intent(inout) :: vector(:)

      integer :: k

      call project_out(this%vector, vector)
      do k = 1, this%n_partners
         call project_out(this%partners(:, k), vector)
      end do
   end subroutine project_states

   subroutine find_partner(this, right, start, found)
      !! Look for a state degenerate with this one, and keep it if there is one
      !!
      !! By inverse iteration, from what a failed solve left: such a state is
      !! what `H - E` makes nothing of, so most of it is that already.
      class(ormas_response_t), intent(inout) :: this
      real(dp), intent(in) :: right(:)   !! What was solved for
      real(dp), intent(in) :: start(:)   !! What came out, zero if nothing did
      logical, intent(out) :: found

      real(dp), allocatable :: vector(:), image(:)
      real(dp) :: length, excess
      integer :: step
      logical :: solved

      found = .false.
      this%no_more_partners = .true.
      if (this%n_partners >= MAX_PARTNERS) return
      allocate (vector, mold=start)
      call tall_store(start, vector)
      call project_states(this, vector)
      if (tall_largest(vector) <= 0.0_dp) call tall_store(right, vector)
      call project_states(this, vector)
      length = sqrt(tall_dot(vector, vector))
      if (length <= 0.0_dp) return
      call tall_normalize(length, vector)
      allocate (image, mold=vector)
      do step = 1, PARTNER_STEPS
         call solve_response(this, vector, DEFAULT_TOLERANCE, image, solved, PARTNER_SHIFT)
         if (.not. solved) return
         call tall_store(image, vector)
         call project_states(this, vector)
         call tall_normalize(sqrt(tall_dot(vector, vector)), vector)
         call ormas_product(this%space, this%closure, this%plan, vector, image)
         this%products = this%products + 1
         excess = tall_dot(vector, image)
         call add_multiple(-excess, vector, image)
         if (sqrt(tall_dot(image, image)) <= PARTNER_RESIDUAL) exit
      end do
      found = step <= PARTNER_STEPS .and. abs(excess - this%energy) < DEGENERATE
      if (.not. found) return
      this%no_more_partners = .false.
      if (.not. allocated(this%partners)) then
         allocate (this%partners(size(vector, kind=int64), MAX_PARTNERS))
      end if
      this%n_partners = this%n_partners + 1
      call tall_store(vector, this%partners(:, this%n_partners))
   end subroutine find_partner

   subroutine forget_partners(this)
      !! Give back the partners, which are four vectors, when a step is done
      class(ormas_response_t), intent(inout) :: this

      if (allocated(this%partners)) deallocate (this%partners)
      this%n_partners = 0
      this%no_more_partners = .false.
   end subroutine forget_partners

   subroutine solve_response(this, right, tolerance, solution, solved, shift)
      !! `(H - E) x = right` over what is orthogonal to the state and to its
      !! partners, by conjugate gradients with the diagonal as the preconditioner
      type(ormas_response_t), intent(inout) :: this
      real(dp), intent(in) :: right(:)
         !! Orthogonal to `this%vector`; what it has of the partners is left out
      real(dp), intent(in) :: tolerance     !! Relative to `right`
      real(dp), intent(out) :: solution(:)
      logical, intent(out) :: solved        !! Whether `tolerance` was reached
      real(dp), intent(in), optional :: shift   !! Added to `H - E`, zero if absent

      real(dp), allocatable :: residual(:), scaled(:), direction(:), image(:)
      real(dp) :: stop_at, work, previous, curvature, step, level
      integer(int64) :: i
      integer :: cycle_count

      call tall_fill(0.0_dp, solution)
      solved = tall_largest(right) <= 0.0_dp
      if (solved) return
      stop_at = tolerance*sqrt(tall_dot(right, right))

      level = this%energy
      if (present(shift)) level = level - shift
      allocate (residual, scaled, direction, image, mold=right)
      call tall_store(right, residual)
      if (this%n_partners > 0) call project_states(this, residual)
      call tall_fill(0.0_dp, direction)
      previous = 1.0_dp
      do cycle_count = 1, MAX_CYCLES
         !$omp parallel do default(shared) schedule(static) private(i)
         do i = 1_int64, size(scaled, kind=int64)
            scaled(i) = residual(i)/max(this%diagonal(i), DIAGONAL_FLOOR)
         end do
         !$omp end parallel do
         call project_states(this, scaled)
         work = tall_dot(residual, scaled)
         ! From nothing on the first cycle, whatever `previous` is then.
         !$omp parallel do default(shared) schedule(static) private(i)
         do i = 1_int64, size(direction, kind=int64)
            direction(i) = scaled(i) + (work/previous)*direction(i)
         end do
         !$omp end parallel do
         previous = work

         call ormas_product(this%space, this%closure, this%plan, direction, image)
         this%products = this%products + 1
         call add_multiple(-level, direction, image)
         call project_states(this, image)
         curvature = tall_dot(direction, image)
         ! Not positive only where a state lies below this one: of its own spin,
         ! or of another without the penalty, since the diagonal the residual is
         ! divided by mixes spins. What is solved so far is what there is.
         if (curvature <= 0.0_dp) exit
         step = work/curvature
         call add_multiple(step, direction, solution)
         call add_multiple(-step, image, residual)
         solved = sqrt(tall_dot(residual, residual)) <= stop_at
         if (solved) exit
      end do
   end subroutine solve_response

   subroutine unfold_change(this, open1, open2, ddm1, ddm2)
      !! The change of the densities with the closed subspaces put back
      !!
      !! The closed orbitals' own density does not change, and an element of the
      !! two-particle matrix with one of them in it is `D_pq D_rs - D_ps D_rq/2`,
      !! differentiated here.
      type(ormas_response_t), intent(in) :: this
      real(dp), allocatable, intent(inout) :: open1(:, :), open2(:, :, :, :)
      real(dp), allocatable, intent(out) :: ddm1(:, :), ddm2(:, :, :, :)

      integer :: n, p, q, r, s

      if (.not. this%split%reduced) then
         call move_alloc(open1, ddm1)
         call move_alloc(open2, ddm2)
         return
      end if
      n = this%n_orbitals
      allocate (ddm1(n, n), ddm2(n, n, n, n))
      ddm1 = 0.0_dp
      ddm1(this%split%open_orbital, this%split%open_orbital) = open1
      do s = 1, n
         do r = 1, n
            do q = 1, n
               do p = 1, n
                  ddm2(p, q, r, s) = ddm1(p, q)*this%dm1(r, s) + this%dm1(p, q)*ddm1(r, s) &
                                     - 0.5_dp*(ddm1(p, s)*this%dm1(r, q) &
                                               + this%dm1(p, s)*ddm1(r, q))
               end do
            end do
         end do
      end do
      associate (o => this%split%open_orbital)
         ddm2(o, o, o, o) = open2
      end associate
   end subroutine unfold_change

   subroutine response_destroy(this)
      !! Give back everything the response holds
      class(ormas_response_t), intent(inout) :: this

      call this%forget_partners()
      call this%split%destroy()
      call this%space%destroy()
      call this%closure%destroy()
      call this%alpha_table%destroy()
      call this%beta_table%destroy()
      call this%plan%destroy()
      if (allocated(this%h1e)) deallocate (this%h1e)
      if (allocated(this%eri)) deallocate (this%eri)
      if (allocated(this%vector)) deallocate (this%vector)
      if (allocated(this%diagonal)) deallocate (this%diagonal)
      if (allocated(this%dm1)) deallocate (this%dm1)
      this%n_orbitals = 0
      this%energy = 0.0_dp
      this%even = .false.
      this%products = 0
      this%density_builds = 0
      this%unsolved = 0
      this%penalised = .false.
   end subroutine response_destroy

end module mqc_ormas_response
