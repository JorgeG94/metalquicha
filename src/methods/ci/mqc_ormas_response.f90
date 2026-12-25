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
   !! spin. `x` has the spin of `c`, since no `V` made of integrals changes it,
   !! so a penalty on the other spins leaves `x` what it was and makes
   !! `H - E` positive over the vectors the solver meets.
   !!
   !! Second-order MCSCF with the orbitals and the CI vector coupled is
   !! Lengsfield's, J. Chem. Phys. 73, 382 (1980), and Werner and Meyer's,
   !! J. Chem. Phys. 73, 2342 (1980); for a complete active space, Siegbahn,
   !! Almlof, Heiberg and Roos's, J. Chem. Phys. 74, 2384 (1981); and see Werner
   !! and Knowles, J. Chem. Phys. 82, 5053 (1985). The restricted spaces are
   !! Ivanic's, J. Chem. Phys. 119, 9364 (2003). Folding the CI's response into
   !! the products of an orbital-only Hessian, as here, eliminates the CI block
   !! of their coupled equations. The implementation is this repository's own.
   use pic_types, only: dp, int64
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_determinants, only: link_table_t
   use mqc_ci, only: absorb_one_electron
   use mqc_ormas_space, only: ormas_space_t, ormas_closure_t, build_ormas_closure, &
                              ormas_strings
   use mqc_ormas_ci, only: closed_split_t, split_closed_subspaces, fold_closed_shell, &
                           build_ormas_links, ormas_diagonal, ormas_density_matrices, &
                           penalise_spin
   use mqc_ormas_product, only: ormas_plan_t, plan_ormas_product, ormas_product, &
                                average_exchange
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

   type :: ormas_response_t
      !! A restricted CI and its lowest state, ready to be perturbed
      integer :: n_orbitals = 0                 !! Active orbitals, closed ones included
      type(closed_split_t) :: split
      type(ormas_space_t) :: space              !! Without the closed subspaces
      type(ormas_closure_t) :: closure
      type(link_table_t) :: alpha_table, beta_table
      type(ormas_plan_t) :: plan
      real(dp), allocatable :: vector(:)        !! (space%n_determinants), normalised
      real(dp), allocatable :: diagonal(:)      !! (space%n_determinants), `<D|H|D> - E`
      real(dp), allocatable :: dm1(:, :)        !! (n_orbitals, n_orbitals), of the state
      real(dp) :: energy = 0.0_dp
         !! Of `vector` over `space`, with what `penalise_spin` adds to it
      integer :: products = 0                   !! Hamiltonian products spent so far
      integer :: unsolved = 0
         !! Responses since `prepare` that did not reach their tolerance. What
         !! `respond` returned for them is as far as the solve got, down to no
         !! response at all, and a Hessian made of it is not the Hessian.
   contains
      procedure :: prepare => response_prepare
      procedure :: respond => response_respond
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
         !! Solve the response with a penalty on other spins than that of `ci`,
         !! for a state that is not the lowest root of the space. Absent is no.

      real(dp), allocatable :: active(:, :, :, :)
      real(dp), allocatable :: h_open(:, :), eri_open(:, :, :, :), folded(:, :), image(:)
      integer(int64), allocatable :: alpha(:), beta(:)
      real(dp) :: closed_energy

      call this%destroy()
      if (error%has_error()) return
      this%n_orbitals = space%n_active_orbitals
      this%dm1 = dm1
      call split_closed_subspaces(space, this%split, error)
      if (error%has_error()) return
      this%vector = ci
      active = eri
      if (present(spin_penalty)) then
         if (spin_penalty) call penalise_spin(active)
      end if
      if (this%split%reduced) then
         this%space = this%split%open
         if (allocated(this%split%sign)) this%vector = this%split%sign*ci
         call fold_closed_shell(this%split, h1e, active, h_open, eri_open, closed_energy)
      else
         this%space = space
         h_open = h1e
         call move_alloc(active, eri_open)
      end if

      call ormas_strings(this%space, alpha, beta, error)
      call build_ormas_closure(this%space, this%closure, error)
      call ormas_diagonal(this%space, alpha, beta, h_open, eri_open, this%diagonal, error)
      call absorb_one_electron(h_open, eri_open, this%space%n_alpha + this%space%n_beta, &
                               folded, error)
      call build_ormas_links(this%space, alpha, .true., this%alpha_table, error)
      call build_ormas_links(this%space, beta, .false., this%beta_table, error)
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

      allocate (image(size(this%vector)))
      call ormas_product(this%space, this%closure, this%plan, this%vector, image)
      this%energy = dot_product(this%vector, image)
      this%diagonal = this%diagonal - this%energy
   end subroutine response_prepare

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

      real(dp), allocatable :: h_open(:, :), eri_open(:, :, :, :), folded(:, :)
      real(dp), allocatable :: right(:), shift(:), up1(:, :), up2(:, :, :, :)
      real(dp), allocatable :: down1(:, :), down2(:, :, :, :)
      type(ormas_plan_t) :: change
      real(dp) :: closed_energy, length, tol
      logical :: solved

      if (error%has_error()) return
      tol = DEFAULT_TOLERANCE
      if (present(tolerance)) tol = tolerance

      if (this%split%reduced) then
         ! Linear in the integrals, so the change folds as they do.
         call fold_closed_shell(this%split, dh1e, deri, up1, up2, closed_energy)
         call symmetric_integrals(up1, up2, h_open, eri_open)
         deallocate (up1, up2)
      else
         call symmetric_integrals(dh1e, deri, h_open, eri_open)
      end if
      if (max(maxval(abs(h_open)), maxval(abs(eri_open))) < NO_CHANGE) then
         allocate (ddm1(this%n_orbitals, this%n_orbitals))
         allocate (ddm2(this%n_orbitals, this%n_orbitals, this%n_orbitals, this%n_orbitals))
         ddm1 = 0.0_dp
         ddm2 = 0.0_dp
         return
      end if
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

      allocate (right(size(this%vector)), shift(size(this%vector)))
      call ormas_product(this%space, this%closure, change, this%vector, right)
      this%products = this%products + 1
      call change%destroy()
      right = -right
      call project_out(this%vector, right)
      call solve_response(this, right, tol, shift, solved)
      if (.not. solved) this%unsolved = this%unsolved + 1

      ! `<c|..|x> + <x|..|c>`, as half the difference of the densities of
      ! `c + x` and `c - x`: exact, whatever the length of `x`, which is made
      ! that of `c` so that neither is lost against the other.
      length = sqrt(dot_product(shift, shift))
      if (length > 0.0_dp) then
         right = this%vector + shift/length
         call ormas_density_matrices(this%space, right, up1, up2, error)
         right = this%vector - shift/length
         call ormas_density_matrices(this%space, right, down1, down2, error)
         if (error%has_error()) return
         up1 = 0.5_dp*length*(up1 - down1)
         up2 = 0.5_dp*length*(up2 - down2)
      else
         associate (n => this%space%n_active_orbitals)
            allocate (up1(n, n), up2(n, n, n, n))
         end associate
         up1 = 0.0_dp
         up2 = 0.0_dp
      end if
      call unfold_change(this, up1, up2, ddm1, ddm2)
   end subroutine response_respond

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

      vector = vector - dot_product(unit, vector)*unit
   end subroutine project_out

   subroutine solve_response(this, right, tolerance, solution, solved)
      !! `(H - E) x = right` over what is orthogonal to the state, by conjugate
      !! gradients with the diagonal as the preconditioner
      type(ormas_response_t), intent(inout) :: this
      real(dp), intent(in) :: right(:)      !! Orthogonal to `this%vector`
      real(dp), intent(in) :: tolerance     !! Relative to `right`
      real(dp), intent(out) :: solution(:)
      logical, intent(out) :: solved        !! Whether `tolerance` was reached

      real(dp), allocatable :: residual(:), scaled(:), direction(:), image(:)
      real(dp) :: stop_at, work, previous, curvature, step
      integer :: cycle_count

      solution = 0.0_dp
      solved = maxval(abs(right)) <= 0.0_dp
      if (solved) return
      stop_at = tolerance*sqrt(dot_product(right, right))

      residual = right
      allocate (scaled(size(right)), direction(size(right)), image(size(right)))
      direction = 0.0_dp
      previous = 1.0_dp
      do cycle_count = 1, MAX_CYCLES
         scaled = residual/max(this%diagonal, DIAGONAL_FLOOR)
         call project_out(this%vector, scaled)
         work = dot_product(residual, scaled)
         if (cycle_count == 1) then
            direction = scaled
         else
            direction = scaled + (work/previous)*direction
         end if
         previous = work

         call ormas_product(this%space, this%closure, this%plan, direction, image)
         this%products = this%products + 1
         image = image - this%energy*direction
         call project_out(this%vector, image)
         curvature = dot_product(direction, image)
         ! Not positive only where the state is not the lowest and rounding has
         ! brought in one below it. What is solved so far is what there is.
         if (curvature <= 0.0_dp) exit
         step = work/curvature
         solution = solution + step*direction
         residual = residual - step*image
         solved = sqrt(dot_product(residual, residual)) <= stop_at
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

      call this%split%destroy()
      call this%space%destroy()
      call this%closure%destroy()
      call this%alpha_table%destroy()
      call this%beta_table%destroy()
      call this%plan%destroy()
      if (allocated(this%vector)) deallocate (this%vector)
      if (allocated(this%diagonal)) deallocate (this%diagonal)
      if (allocated(this%dm1)) deallocate (this%dm1)
      this%n_orbitals = 0
      this%energy = 0.0_dp
      this%products = 0
      this%unsolved = 0
   end subroutine response_destroy

end module mqc_ormas_response
