!! The generalised Fock matrix, the orbital gradient and the orbital Hessian
module mqc_czt_mcscf
   !! What CASSCF adds to CASCI is that the orbitals move. CASCI minimises the
   !! energy over the CI coefficients at fixed orbitals; the derivative with
   !! respect to the orbitals is generally not zero, and driving it to zero is
   !! the whole of the extra work.
   !!
   !! Orbital changes are parametrised as `C -> C exp(kappa)` with `kappa`
   !! antisymmetric, so the transformation is orthogonal for any `kappa` and the
   !! orbitals cannot drift out of orthonormality however large a step is taken.
   !! The derivative of the energy with respect to `kappa_pq` is
   !!
   !!     g_pq = 2 (F_qp - F_pq)
   !!
   !! where `F` is the generalised Fock matrix. **That sign is fixed by finite
   !! differences, not asserted**, in `test_mqc_mcscf.f90`: both orderings
   !! appear in the literature because both `C exp(kappa)` and `C exp(-kappa)`
   !! are used as the parametrisation, and getting it backwards gives an
   !! optimiser that climbs. The rows of `F` are built differently depending on
   !! what the orbital is:
   !!
   !!     F_in = 2 (FI_ni + FA_ni)                            n inactive
   !!     F_tn = sum_u D_tu FI_nu + sum_uvw d_tuvw (nu|vw)    t active
   !!     F_an = 0                                            a virtual
   !!
   !! with `FI` the inactive Fock -- the closed-shell Fock of the doubly
   !! occupied orbitals -- and `FA` the mean field of the active density. A
   !! virtual orbital is empty in every determinant and contributes nothing, so
   !! its row vanishes; that is why the gradient has no virtual-virtual block
   !! and why rotations among virtual orbitals are redundant.
   !!
   !! **Most orbital rotations are redundant and must be left out.** Mixing two
   !! inactive orbitals does not change a single determinant, and neither does
   !! mixing two active orbitals in a *complete* active space, because the CI
   !! spans every distribution of the electrons over them either way. Including
   !! redundant parameters does not merely waste effort: the Hessian is singular
   !! along them, so a Newton step is undefined and even a gradient step wanders
   !! along directions the energy does not depend on. The three non-redundant
   !! blocks are inactive-active, inactive-virtual and active-virtual.
   !!
   !! **The Hessian is the same expression again, not a second one.** Expanding
   !! `C exp(kappa)` shows the term of the energy quadratic in `kappa` to be the
   !! term linear in it, evaluated on integrals differentiated once, so
   !! `one_index_fock` is `generalized_fock` with each orbital in turn replaced
   !! by `C kappa` and the Hessian is read out of it through the gradient
   !! formula above. Nothing here can have a Hessian that disagrees with its
   !! gradient.
   use omp_lib, only: omp_get_max_threads
   use pic_types, only: dp, int64
   use pic_blas_interfaces, only: pic_gemm, pic_dgemm_x
   use pic_io, only: to_char
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_czt_integrals, only: czt_molecule_t
   use mqc_czt_direct, only: schwarz_bounds, build_fock_direct, direct_stats_t
   use mqc_czt_mp2, only: transform_block
   use mqc_czt_casci, only: run_czt_casci, casci_result_t, &
                            run_czt_ormas_ci, SPIN_TOL, report_spin_square
   use mqc_czt_orbital_file, only: write_orbital_file
   use mqc_determinants, only: link_table_t, build_link_table
   use mqc_davidson, only: tall_store, tall_dot
   use mqc_ormas_memory, only: ormas_memory_t, plan_ormas_memory, keep_ormas_plan, &
                               drop_ormas_plan, gigabytes
   use mqc_rdm, only: active_space_rdms, spin_squared
   use mqc_ormas_space, only: ormas_space_t, build_ormas_space
   use mqc_ormas_response, only: ormas_response_t
   use mqc_czt_atomic_partition, only: atomic_partition_t, excluded_gradient, held_slope, &
                                       LEAST_GAP, NUDGE, MOST_NUDGED, SETTLED, CAME_BACK, &
                                       STAYED, WENT_AWAY
   use mqc_czt_quao, only: REFINE_ANGLE_TOL
   use mqc_settled_vectors, only: settle_vectors
   use mqc_lowest_curvature, only: curvature_t, lowering_t, turned_hessian_t, softest_by_turns
   use mqc_ormas_coupled, only: rotating_orbitals_t, coupled_step_t, coupled_newton_step, &
                                coupled_softest_mode
   use pic_logger, only: logger => global_logger
   use pic_lapack_interfaces, only: pic_syev
   use mqc_orbital_rotation, only: rotation_matrix, level_shifted_step, &
                                   subspace_newton_step, &
                                   step_control_t, &
                                   MIN_CURVATURE, SADDLE_CURVATURE, MAX_ROTATION, &
                                   MIN_ROTATION, ENERGY_RESOLUTION, TRUST_GROWTH
   implicit none
   private

   public :: mcscf_fock_t
   public :: generalized_fock
   public :: orbital_gradient
   public :: rotation_matrix
   public :: is_redundant
   public :: subspace_of
   public :: rotation_parameters
   public :: orbital_hessian
   public :: orbital_hessian_from_blocks
   public :: orbital_counts_t
   public :: mo_integral_blocks
   public :: fock_from_blocks
   public :: orbital_hessian_operator_t
   public :: approximate_hessian_diagonal
   public :: iterative_newton_step
   public :: run_czt_casscf
   public :: casscf_result_t
   public :: casscf_shortfall
   public :: natural_orbitals
   public :: softest_rotation   ! For the unit tests
   public :: soft_rotation_t    ! For the unit tests
   public :: energy_noise       ! For the unit tests
   public :: goes_down          ! For the unit tests
   public :: next_trust         ! For the unit tests
   public :: end_of_trial       ! For the unit tests
   public :: STILL_GOING, CAME_HOME, TURNED_ABOUT, STAYED_THERE, LEFT_FOR_GOOD
   public :: hessian_buffer_bytes, threads_that_fit   ! For the unit tests
   ! Public for `mqc_czt_sa_hessian`, which reuses rather than reimplements
   ! them: its orbital-orbital block is exactly `one_index_fock`, and its
   ! one-index-transformed active Hamiltonian needs the same inactive-density
   ! potential, from `transformed_potential`.
   public :: one_index_fock
   public :: transformed_potential
   public :: general_fock_from_blocks
   public :: one_index_active_integrals
   public :: sa_density_matrices

   ! The step-control constants and the matrix exponential are
   ! `mqc_orbital_rotation`'s, used from there rather than declared here: the
   ! second-order SCF takes the same trust-region Newton step on the same
   ! parametrisation, and two copies of `MIN_CURVATURE` would be two things to
   ! keep equal. The numbers are unchanged; see that module for what each is
   ! for.

   type :: casscf_result_t
      !! What an orbital optimisation leaves behind
      real(dp) :: energy = 0.0_dp
      real(dp) :: core_energy = 0.0_dp
      real(dp) :: active_energy = 0.0_dp
      real(dp) :: gradient_norm = 0.0_dp     !! Largest element, at exit
      real(dp), allocatable :: orbitals(:, :)
      real(dp), allocatable :: ci_vector(:, :)
         !! (n_alpha_strings, n_beta_strings). Left unallocated by a restricted
         !! space, whose determinants are not a rectangle -- `ci_flat` carries
         !! it there instead, exactly as in `casci_result_t`.
      real(dp), allocatable :: ci_flat(:)
         !! (n_determinants), the vector of a restricted space
      type(ormas_space_t) :: ormas
         !! The partition `ci_flat` is addressed by, as `casci_result_t` carries
         !! it; `n_determinants` is zero for a complete active space
      real(dp), allocatable :: dm1(:, :)     !! Active one-particle density
      real(dp), allocatable :: dm2(:, :, :, :)
         !! Active two-particle density, spin-traced. Consistent with `dm1`,
         !! `orbitals` and `energy` when the optimisation converged, because the
         !! loop tests the gradient and leaves before touching the orbitals. On
         !! a run that ran out of iterations instead, both densities are one
         !! orbital step behind -- consistent with each other, which is what a
         !! cumulant needs, but not with the orbitals they are reported beside.
         !!
         !! Under state averaging (`n_states > 1`, below) these are the
         !! **state-averaged** densities `D_SA = sum_J w_J D_J`, `d_SA = sum_J
         !! w_J d_J` -- what the orbital optimiser actually used -- and not any
         !! one root's own density. A per-root density is not carried here;
         !! `energy` is likewise `E_SA`, not root 1's energy.
      real(dp), allocatable :: energies(:)
         !! Every state's total energy, ascending, when `n_states > 1`;
         !! `weights(J)` belongs to `energies(J)`. Unallocated otherwise.
      real(dp), allocatable :: ci_vectors(:, :, :)
         !! (n_alpha_strings, n_beta_strings, n_states): every state's CI
         !! vector at the final orbitals, when `n_states > 1`
      real(dp), allocatable :: spins(:)
         !! `<S^2>` of each state in `energies`, from its CI vector
         !! (`spin_squared`). Same shape as `energies`.
      real(dp) :: spin_square = 0.0_dp
         !! `<S^2>` of the one state, zero under state averaging
      integer :: iterations = 0
      integer(int64) :: n_determinants = 0_int64
      integer :: ci_products = 0
         !! Products of the CI Hamiltonian a restricted space's optimisation
         !! took, those of its CI solves included; zero for a complete space
      integer :: checkpoints = 0
         !! Times the orbitals were written to `checkpoint`: at the start of
         !! every macro-iteration, and once at the end
      logical :: converged = .false.
      logical :: stalled = .false.
         !! The optimisation stopped because no step downhill could be found,
         !! rather than because it ran out of iterations -- so more iterations
         !! will not help. A step whose gain is lost in `energy_noise` is taken
         !! untested, so this means the surface defeated the quadratic model
         !! and not that the gradient outran what the energy can resolve.
      real(dp) :: energy_known_to = 0.0_dp
         !! `energy_noise` the last step was judged by, in hartree
      logical :: lone_pairs_held = .false.
         !! A `partition` was in force
      integer :: hessian_threads = 0
         !! Threads the orbital Hessian of a restricted space could be built on in
         !! the memory there was, zero where none was built or none counted
      real(dp) :: lowest_curvature = 0.0_dp
         !! Smallest curvature found by the last iteration, in hartree per
         !! radian squared; an upper bound where the Hessian is not built
      integer :: saddles = 0
         !! Times the gradient vanished at a saddle that was then to be left
      logical :: curvature_unknown = .false.
         !! The gradient reached the threshold and the lowest curvature could
         !! not be established, so the orbitals may be at a minimum or at a
         !! saddle. Not converged; the energy and the orbitals are still those
         !! of that point.
      logical :: apart = .false.
         !! The orbitals of a restricted space with a window open were stepped at
         !! a fixed CI vector and not together with it, as `coupled_steps` says
      real(dp) :: hybrids_off = 0.0_dp
         !! Largest angle, in radians, between the lone pairs held on their
         !! atoms and the fullest natural orbitals there; zero where none are
      logical :: hybrids_untried = .false.
         !! They were as asked, and the iterations ended before it was known
         !! whether the lone pairs come back there from a small turn. Not
         !! converged.
   end type casscf_result_t

   type :: orbital_counts_t
      !! How the lowest orbitals are divided; the rest are virtual
      integer :: n_inactive = 0   !! Doubly occupied, the first
      integer :: n_active = 0     !! After them
   end type orbital_counts_t

   type :: soft_rotation_t
      !! What a search for the lowest curvature found, and what following it is
      !! worth
      real(dp) :: lowest = 0.0_dp
         !! The lowest curvature if `settled`, an upper bound on it otherwise
      real(dp) :: predicted = 0.0_dp   !! Positive for a negative curvature
      integer :: products = 0          !! Hamiltonian products spent
      logical :: settled = .false.
         !! Whether `lowest` is the lowest curvature, or below
         !! `SADDLE_CURVATURE` for certain. False says nothing about a
         !! minimum, and a negative `lowest` is a way down all the same.
   end type soft_rotation_t

   type :: mcscf_fock_t
      !! The generalised Fock matrix and the pieces it was built from
      real(dp), allocatable :: general(:, :)    !! (n_mo, n_mo), `F_mn`
      real(dp), allocatable :: inactive(:, :)   !! (n_mo, n_mo), `FI` in the MO basis
      real(dp), allocatable :: active(:, :)     !! (n_mo, n_mo), `FA` in the MO basis
      real(dp), allocatable :: occupation(:)
         !! (n_mo). Two for inactive, `D_tt` for active, zero for virtual. Worth
         !! having explicitly because it is what makes a rotation redundant when
         !! two orbitals share it.
   end type mcscf_fock_t

   type :: resting_point_t
      !! A converged state, kept while its hybrids are tried
      type(casci_result_t) :: ci
      type(mcscf_fock_t) :: fock
      real(dp), allocatable :: orbitals(:, :), dm1(:, :), dm2(:, :, :, :), gradient(:, :)
      real(dp) :: energy = 0.0_dp, largest = 0.0_dp, lowest = 0.0_dp, hybrids_off = 0.0_dp
   contains
      procedure :: destroy => resting_point_destroy
   end type resting_point_t

   real(dp), parameter :: RESPONSE_TOLERANCE_TIGHT = 1.0e-6_dp
      !! To which a CI response is solved close to convergence. Looser, the
      !! products of a small space do not resolve a curvature of 1e-5.

   integer, parameter :: HELD_AT_REST = 1
      !! CI vectors held while the hybrids are tried, `resting_point_t`'s
   integer, parameter :: HELD_BY_STEPS = 1
      !! CI vectors held beside a solve where the orbitals are stepped at a fixed
      !! CI vector: the one of the last accepted orbitals

   type, extends(rotating_orbitals_t) :: orbital_hessian_operator_t
      !! The orbital Hessian, applied to vectors without being built: at fixed
      !! CI, or with `response` that of the energy the CI is solved again for
      !!
      !! A vector holds one value per non-redundant rotation, in `rows`/`cols`
      !! order, and its image is that vector times `orbital_hessian_from_blocks`'s
      !! columns before that routine averages the matrix with its transpose.
      !! The integral blocks are the caller's, pointed to rather than copied.
      real(dp), pointer, contiguous :: a_block(:, :, :, :) => null()
         !! (n_mo, n_occ, n_mo, n_occ): `(p q|r s)`, `q` and `s` occupied
      real(dp), pointer, contiguous :: b_block(:, :, :, :) => null()
         !! (n_mo, n_mo, n_occ, n_occ): `(p q|r s)`, `r` and `s` occupied
      type(mcscf_fock_t) :: fock
      real(dp), allocatable :: dm1(:, :), dm2(:, :, :, :)
      integer :: n_inactive = 0
      integer :: n_active = 0
      integer, allocatable :: rows(:), cols(:)
      type(ormas_response_t), allocatable :: response
         !! The restricted CI at these orbitals. Allocated, the products carry
         !! what the CI vector's response to the rotation adds.
      real(dp) :: response_tolerance = RESPONSE_TOLERANCE_TIGHT
         !! Relative residual each response is solved to
      real(dp), allocatable :: tangent(:, :), bend(:, :)
         !! `atomic_partition_t`'s. Allocated, a vector has one value for each
         !! column of `tangent` and not for each of `rows`, and the Hessian is
         !! that of the energy under the constraint.
      integer, allocatable :: free(:)
         !! Beside them, which of `rows` each column is named after
      integer :: most_threads = huge(1)
         !! Threads the Hessian at a fixed CI vector may be built on
   contains
      procedure :: apply => orbital_hessian_apply
      procedure :: n_parameters => operator_n_parameters
      procedure :: kappa_of => operator_kappa_of
      procedure :: gradient_along => operator_gradient_along
      procedure :: at_fixed_ci => operator_at_fixed_ci
      procedure :: integral_change => operator_integral_change
      procedure :: density_gradient => operator_density_gradient
      procedure :: active_pairs => operator_active_pairs
   end type orbital_hessian_operator_t

   type, extends(turned_hessian_t) :: relaxed_hessian_t
      !! The orbital Hessian of the energy whose CI is solved again, from the
      !! gradient at orbitals turned a little either way
      !!
      !! Holds one CI vector and what its solves do, and no response. For lone
      !! pairs held to their atoms. A product is symmetric only to the turn
      !! times the hybrids' slope: its symmetric part is the Hessian.
      ! The turn at which `keep` leaves an atom's hybrids depends on the way
      ! taken, and they have a slope.
      type(czt_molecule_t), pointer :: mol => null()
      real(dp), pointer, contiguous :: orbitals(:, :) => null()     !! At the point itself
      real(dp), pointer, contiguous :: eri_packed(:, :) => null()   !! `mol%eris_packed`
      real(dp), pointer, contiguous :: state(:) => null()           !! The CI vector there
      type(orbital_hessian_operator_t), pointer :: there => null()
         !! For what a vector's values rotate at the point
      type(atomic_partition_t) :: partition   !! A copy, to be moved about
      integer :: n_inactive = 0, n_active = 0, n_alpha = 0, n_beta = 0, n_frozen = 0
      integer, allocatable :: subspaces(:), min_electrons(:), max_electrons(:)
      logical :: penalise = .false.           !! As `solve_ci`
      real(dp), allocatable :: guess(:, :)    !! (n_determinants, 1), the solves' vector
      integer :: ci_products = 0              !! With the CI Hamiltonian, so far
      real(dp), allocatable :: slope(:)       !! (n_param), the gradient at the point
   contains
      procedure :: apply => relaxed_hessian_apply
      procedure :: gradient_at => relaxed_gradient_at
      procedure :: destroy => relaxed_hessian_destroy
   end type relaxed_hessian_t

   real(dp), parameter :: DIFFERENCE = 0.01_dp
      !! Radians, the length of a turn `relaxed_hessian_t` takes either way
   real(dp), parameter :: CI_FOR_DIFFERENCES = 1.0e-8_dp
      !! Residual norm of the CI there. What it lacks is divided by twice the
      !! turn.
   integer, parameter :: COLUMN_BLOCK = 48
      !! Columns of the orbital Hessian per `one_index_fock_many` call: enough
      !! that its products are matrix-matrix. `hessian_buffer_bytes` is what
      !! they take.
   integer, parameter :: AT_THE_HESSIAN = 6, AT_THE_HESSIAN_APART = 3
      !! CI vectors held while the orbital Hessian is built, `HELD_AT_REST` not
      !! counted: the accepted one, the last trial's and the starting one, and
      !! with coupled steps the response's own and its diagonal and the change
      !! that went with the last step
   integer, parameter :: ITERATIVE_HESSIAN_ABOVE = 800
      !! Rotation count above which `run_czt_casscf` takes its Newton step
      !! iteratively instead of building and diagonalising the Hessian
   integer, parameter :: ITERATIVE_SUBSPACE = 40
      !! Largest Krylov subspace of an iterative Newton step
   real(dp), parameter :: ITERATIVE_TOLERANCE = 1.0e-4_dp
      !! Residual of the projected Newton equations, relative to the gradient,
      !! at which an iterative step stops expanding
   real(dp), parameter :: LOOSEST_TOLERANCE = 0.1_dp, TIGHTEST_TOLERANCE = 0.01_dp
      !! `step_control_t%tolerance` of a coupled step, far from convergence and
      !! close to it. The square root of the largest gradient element between.
   real(dp), parameter :: NOISE_UNITS = 64.0_dp
      !! Units in the last place of an energy that rounding may change
   real(dp), parameter :: LOST_IN_NOISE = 4.0_dp
      !! Times `energy_noise`: a gain that may not be seen, since both energies have
      !! it and a larger basis more of it
   real(dp), parameter :: FLAT_CURVATURE = -3.0e-7_dp
      !! A curvature below this and above `SADDLE_CURVATURE` passes for a
      !! minimum's, but not before a coupled optimisation has looked for lower
      !! energies either way along it
   integer, parameter :: FLAT_TRIALS = 4
      !! Steps it takes to look
   integer, parameter :: EXPLORE_FIRST = 4, EXPLORE_LATER = 0
      !! Rounds in which the first coupled step and the others look for ways
      !! down beside the gradient
   real(dp), parameter :: CI_TOLERANCE = 1.0e-11_dp
      !! Residual norm of a CI whose energy or densities are handed out, and of
      !! every CI but those of a coupled optimisation on its way
   real(dp), parameter :: LOOSEST_CI = 1.0e-5_dp
      !! The most any of those is let have
   real(dp), parameter :: CI_SHARE_OF_GRADIENT = 1.0e-3_dp
      !! Its residual norm over the largest gradient element of the step before
   real(dp), parameter :: GRADIENT_SHARE_OF_HYBRIDS = 0.1_dp
      !! Largest gradient element, over the turn the natural hybrids ask for,
      !! at which they are turned rather than the other orbitals moved first
   integer, parameter :: STILL_GOING = 0, CAME_HOME = 1, TURNED_ABOUT = 2, &
                         STAYED_THERE = 3, LEFT_FOR_GOOD = 4
      !! What `end_of_trial` finds. The second and third are places of rest.
   real(dp), parameter :: SAME_ENERGY = 1.0e-7_dp
      !! Hartree. Hybrids that stay where they are turned to change it by
      !! 5e-6 or more on a slope, and by 2e-9 about an axis.
   real(dp), parameter :: HYBRIDS_OVER_CI = 100.0_dp
      !! The turn the natural hybrids ask for, over the residual norm of the CI
      !! whose density asks, above which that CI is good enough to turn them by
   real(dp), parameter :: LESS_SLACK = 0.1_dp, LEAST_SLACK = 1.0e-3_dp
      !! What the slack of the last three and of `CI_SHARE_OF_GRADIENT` is
      !! multiplied by each time a turn did not halve what the hybrids ask for,
      !! and the least it comes to.
   ! Where another state lies half a millihartree above, a residual norm of
   ! 1e-3 of the angle asked for leaves the density, and the next angle,
   ! wrong by twice that angle.
   real(dp), parameter :: CI_SHARE_OF_STEP = 2.0e-2_dp
      !! Its residual norm over the square root of what the step is to gain, so
      !! that what the CI lacks does not decide whether the energy fell

contains

   subroutine relaxed_hessian_destroy(this)
      !! Give back the copies held and let go of what is pointed to, which stays
      class(relaxed_hessian_t), intent(inout) :: this

      call this%partition%destroy()
      if (allocated(this%subspaces)) deallocate (this%subspaces)
      if (allocated(this%min_electrons)) deallocate (this%min_electrons)
      if (allocated(this%max_electrons)) deallocate (this%max_electrons)
      if (allocated(this%guess)) deallocate (this%guess)
      if (allocated(this%slope)) deallocate (this%slope)
      nullify (this%mol)
      nullify (this%orbitals)
      nullify (this%eri_packed)
      nullify (this%state)
      nullify (this%there)
   end subroutine relaxed_hessian_destroy

   pure function is_redundant(p, q, n_inactive, n_active, subspaces, held) result(redundant)
      !! Whether rotating `p` into `q` changes the wave function at all
      !!
      !! It does not if both are inactive or both virtual: the wave function is
      !! built from those sets, not from the orbitals inside them.
      !!
      !! **The active-active case depends on the space.** A complete active
      !! space distributes its electrons over its orbitals in every way there
      !! is, so mixing two of them reaches nothing new and the rotation is
      !! redundant. Restrict the occupations and that stops being true the
      !! moment the two orbitals fall in different subspaces -- the wave
      !! function then does distinguish them, and the rotation is a real
      !! parameter with a real gradient. Two orbitals *within* one subspace are
      !! redundant again, because a subspace is complete in itself. And a
      !! subspace whose window holds it full is inactive in all but name, as one
      !! held empty is virtual.
      !!
      !! Getting this wrong is not loud: treat a real parameter as redundant and
      !! the optimiser stops somewhere that is not a stationary point, and treat
      !! a redundant one as real and the Hessian acquires a null direction.
      ! Rotating a frozen lone pair into the core changes nothing, and left as a
      ! parameter it mixes the two at random.
      integer, intent(in) :: p, q, n_inactive, n_active
      integer, intent(in), optional :: subspaces(:)
         !! Active orbital each subspace starts at, ascending, as
         !! `keywords.mcscf.ormas.subspaces` gives it. Absent is one subspace
         !! covering everything.
      integer, intent(in), optional :: held(:)
         !! Per subspace, two where it is held doubly occupied, zero where it is
         !! held empty, and anything else where its occupation is free. Absent
         !! is free throughout.
      logical :: redundant

      integer :: class_p, class_q

      class_p = orbital_class(p, n_inactive, n_active)
      class_q = orbital_class(q, n_inactive, n_active)
      if (present(subspaces) .and. present(held)) then
         if (class_p == 2) class_p = class_when_held(held(subspace_of(p - n_inactive, subspaces)))
         if (class_q == 2) class_q = class_when_held(held(subspace_of(q - n_inactive, subspaces)))
      end if
      redundant = (class_p == class_q)

      if (redundant .and. class_p == 2 .and. present(subspaces)) then
         redundant = subspace_of(p - n_inactive, subspaces) == &
            subspace_of(q - n_inactive, subspaces)
      end if
   end function is_redundant

   pure function class_when_held(occupation) result(class_index)
      !! `orbital_class` of an active orbital by what its subspace is held at
      integer, intent(in) :: occupation
      integer :: class_index

      class_index = 2
      if (occupation == 2) class_index = 1
      if (occupation == 0) class_index = 3
   end function class_when_held

   pure function subspace_of(active_orbital, subspaces) result(which)
      !! Which subspace an active orbital belongs to, counting from 1
      !!
      !! `subspaces` is ascending and its first entry is 1, so the answer is the
      !! last entry not past the orbital.
      integer, intent(in) :: active_orbital
      integer, intent(in) :: subspaces(:)
      integer :: which

      integer :: k

      which = 1
      do k = 1, size(subspaces)
         if (subspaces(k) <= active_orbital) which = k
      end do
   end function subspace_of

   pure function orbital_class(p, n_inactive, n_active) result(class_index)
      !! 1 inactive, 2 active, 3 virtual
      integer, intent(in) :: p, n_inactive, n_active
      integer :: class_index

      if (p <= n_inactive) then
         class_index = 1
      else if (p <= n_inactive + n_active) then
         class_index = 2
      else
         class_index = 3
      end if
   end function orbital_class

   subroutine generalized_fock(mol, orbitals, n_inactive, n_active, dm1, dm2, &
                               fock, error)
      !! Build `F_mn`, and the inactive and active Fock matrices with it
      ! TODO(mqc): calls `mol%eris_packed` for its (n u|v w) block and makes two
      ! direct AO Fock builds. A caller that also needs the orbital Hessian
      ! should use `mo_integral_blocks` and `fock_from_blocks` instead, as
      ! `run_czt_casscf` does.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: orbitals(:, :)      !! (n_ao, n_mo)
      integer, intent(in) :: n_inactive, n_active
      real(dp), intent(in) :: dm1(:, :)           !! Active one-particle density
      real(dp), intent(in) :: dm2(:, :, :, :)     !! Active two-particle density
      type(mcscf_fock_t), intent(out) :: fock
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: h_ao(:, :), bounds(:, :)
      real(dp), allocatable :: d_inactive(:, :), d_active(:, :)
      real(dp), allocatable :: f_inactive_ao(:, :), f_active_ao(:, :), zero_h(:, :)
      real(dp), allocatable :: c_inactive(:, :), c_active(:, :), work(:, :)
      real(dp), allocatable :: eri_gaaa(:, :, :, :), eri_packed(:, :)
      type(direct_stats_t) :: stats
      real(dp) :: accumulated
      integer :: n_ao, n_mo, i, t, u, v, w, n

      if (error%has_error()) return
      n_ao = size(orbitals, 1)
      n_mo = size(orbitals, 2)

      if (n_inactive + n_active > n_mo) then
         call error%set(ERROR_VALIDATION, to_char(n_inactive)//" inactive plus "// &
                        to_char(n_active)//" active orbitals is more than the "// &
                        to_char(n_mo)//" available.")
         return
      end if

      allocate (c_active(n_ao, n_active))
      c_active = orbitals(:, n_inactive + 1:n_inactive + n_active)

      call mol%core_hamiltonian(h_ao)
      call schwarz_bounds(mol, bounds, error)
      if (error%has_error()) return

      ! The inactive Fock: the closed-shell Fock of the doubly occupied
      ! orbitals, which `build_fock_direct` computes as H + J - K/2.
      allocate (d_inactive(n_ao, n_ao), f_inactive_ao(n_ao, n_ao))
      d_inactive = 0.0_dp
      if (n_inactive > 0) then
         allocate (c_inactive(n_ao, n_inactive))
         c_inactive = orbitals(:, 1:n_inactive)
         call pic_gemm(c_inactive, c_inactive, d_inactive, transb="T", &
                       alpha=2.0_dp, beta=0.0_dp)
         deallocate (c_inactive)
      end if
      call build_fock_direct(mol, h_ao, d_inactive, bounds, f_inactive_ao, stats, error)
      if (error%has_error()) return

      ! The active mean field: the same J - K/2 built from the active density
      ! and with no one-electron part, which is what the zero core Hamiltonian
      ! leaves out.
      allocate (d_active(n_ao, n_ao), f_active_ao(n_ao, n_ao), zero_h(n_ao, n_ao))
      allocate (work(n_ao, n_active))
      call pic_gemm(c_active, dm1, work)
      call pic_gemm(work, c_active, d_active, transb="T")
      zero_h = 0.0_dp
      call build_fock_direct(mol, zero_h, d_active, bounds, f_active_ao, stats, error)
      if (error%has_error()) return
      deallocate (work)

      ! Both into the molecular orbital basis, over every orbital: the gradient
      ! couples occupied orbitals to virtual ones, so the virtual columns are
      ! needed even though virtual rows are zero.
      allocate (fock%inactive(n_mo, n_mo), fock%active(n_mo, n_mo))
      allocate (work(n_ao, n_mo))
      call pic_gemm(f_inactive_ao, orbitals, work)
      call pic_gemm(orbitals, work, fock%inactive, transa="T")
      call pic_gemm(f_active_ao, orbitals, work)
      call pic_gemm(orbitals, work, fock%active, transa="T")
      deallocate (work)

      ! (nu|vw): one general index, three active.
      call mol%eris_packed(eri_packed)
      call transform_block(eri_packed, orbitals, c_active, c_active, c_active, eri_gaaa)

      allocate (fock%general(n_mo, n_mo), fock%occupation(n_mo))
      fock%general = 0.0_dp
      fock%occupation = 0.0_dp

      do i = 1, n_inactive
         fock%occupation(i) = 2.0_dp
         do n = 1, n_mo
            fock%general(i, n) = 2.0_dp*(fock%inactive(n, i) + fock%active(n, i))
         end do
      end do

      do t = 1, n_active
         fock%occupation(n_inactive + t) = dm1(t, t)
         do n = 1, n_mo
            accumulated = 0.0_dp
            do u = 1, n_active
               accumulated = accumulated + dm1(t, u)*fock%inactive(n, n_inactive + u)
            end do
            do w = 1, n_active
               do v = 1, n_active
                  do u = 1, n_active
                     accumulated = accumulated + dm2(t, u, v, w)*eri_gaaa(n, u, v, w)
                  end do
               end do
            end do
            fock%general(n_inactive + t, n) = accumulated
         end do
      end do

      deallocate (h_ao, bounds, d_inactive, d_active, f_inactive_ao, f_active_ao)
      deallocate (zero_h, c_active, eri_gaaa, eri_packed)
   end subroutine generalized_fock

   subroutine orbital_gradient(fock, n_inactive, n_active, gradient, subspaces)
      !! `g_pq = 2 (F_qp - F_pq)`, zero on the redundant blocks
      !!
      !! The derivative of the energy with respect to `kappa_pq` under
      !! `C -> C exp(kappa)`. See the sign note in the module header.
      !!
      !! Antisymmetric by construction, which is what makes it a gradient with
      !! respect to an antisymmetric parametrisation: `kappa_pq` and
      !! `kappa_qp` are not independent, so the derivative cannot be either.
      type(mcscf_fock_t), intent(in) :: fock
      integer, intent(in) :: n_inactive, n_active
      real(dp), allocatable, intent(out) :: gradient(:, :)
      integer, intent(in), optional :: subspaces(:)
         !! Restricted-space partition; absent means every active-active
         !! rotation is redundant, which is the complete-space case

      integer :: n_mo, p, q

      n_mo = size(fock%general, 1)
      allocate (gradient(n_mo, n_mo))
      gradient = 0.0_dp
      do q = 1, n_mo
         do p = 1, n_mo
            if (is_redundant(p, q, n_inactive, n_active, subspaces)) cycle
            gradient(p, q) = 2.0_dp*(fock%general(q, p) - fock%general(p, q))
         end do
      end do
   end subroutine orbital_gradient

   subroutine rotation_parameters(n_mo, n_inactive, n_active, rows, cols, subspaces, held, &
                                  n_frozen)
      !! The rotations that are real parameters, as a flat list
      !!
      !! Everything second order works in this list rather than in the `n_mo` by
      !! `n_mo` matrix the gradient arrives in: carry the redundant rotations
      !! along and the Hessian is singular by construction. Only `p > q`
      !! appears, since `kappa` is antisymmetric and the two triangles are the
      !! same variable seen twice.
      integer, intent(in) :: n_mo, n_inactive, n_active
      integer, allocatable, intent(out) :: rows(:), cols(:)
         !! `(rows(k), cols(k))` is the orbital pair parameter `k` rotates
      integer, intent(in), optional :: subspaces(:)   !! As `orbital_gradient`
      integer, intent(in), optional :: held(:)        !! As `is_redundant`
      integer, intent(in), optional :: n_frozen
         !! Lowest inactive orbitals no rotation touches, none if absent

      integer :: p, q, n_param, first

      first = 1
      if (present(n_frozen)) first = n_frozen + 1
      n_param = 0
      do q = first, n_mo
         do p = q + 1, n_mo
            if (.not. is_redundant(p, q, n_inactive, n_active, subspaces, held)) then
               n_param = n_param + 1
            end if
         end do
      end do

      allocate (rows(n_param), cols(n_param))
      n_param = 0
      do q = first, n_mo
         do p = q + 1, n_mo
            if (is_redundant(p, q, n_inactive, n_active, subspaces, held)) cycle
            n_param = n_param + 1
            rows(n_param) = p
            cols(n_param) = q
         end do
      end do
   end subroutine rotation_parameters

   subroutine orbital_hessian_apply(this, x, hx, error)
      !! The orbital Hessian times one vector of rotation parameters
      class(orbital_hessian_operator_t), intent(inout) :: this
      real(dp), intent(in) :: x(:)      !! (n_param)
      real(dp), intent(out) :: hx(:)    !! (n_param)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: kappa_stack(:, :, :), fock_stack(:, :, :)
      real(dp), allocatable :: dh(:, :), deri(:, :, :, :), ddm1(:, :), ddm2(:, :, :, :)
      real(dp) :: from_response(size(x))
      integer :: n_mo, l

      if (error%has_error()) return
      n_mo = size(this%a_block, 1)
      allocate (kappa_stack(n_mo, n_mo, 1), fock_stack(n_mo, n_mo, 1))
      kappa_stack(:, :, 1) = this%kappa_of(x)
      call one_index_fock_many(this%a_block, this%b_block, this%fock, this%dm1, this%dm2, &
                               this%n_inactive, this%n_active, kappa_stack, fock_stack)
      hx = this%gradient_along([(2.0_dp*(fock_stack(this%cols(l), this%rows(l), 1) &
                                         - fock_stack(this%rows(l), this%cols(l), 1)), &
                                 l=1, size(this%rows))])
      if (allocated(this%bend)) hx = hx + matmul(this%bend, x)
      if (.not. allocated(this%response)) return

      ! The rotation changes the active Hamiltonian, the vector follows it, and
      ! the densities' change has a gradient of its own.
      call this%integral_change(x, dh, deri)
      call this%response%respond(dh, deri, ddm1, ddm2, error, this%response_tolerance)
      if (error%has_error()) return
      call this%density_gradient(ddm1, ddm2, from_response)
      hx = hx + from_response
   end subroutine orbital_hessian_apply

   pure function operator_n_parameters(this) result(n_param)
      !! Values in a vector
      class(orbital_hessian_operator_t), intent(in) :: this
      integer :: n_param

      n_param = size(this%rows)
      if (allocated(this%tangent)) n_param = size(this%tangent, 2)
   end function operator_n_parameters

   function operator_kappa_of(this, x) result(kappa)
      !! A vector as the matrix `rotation_matrix` exponentiates
      class(orbital_hessian_operator_t), intent(in) :: this
      real(dp), intent(in) :: x(:)      !! (n_parameters)
      real(dp), allocatable :: kappa(:, :)

      associate (n_mo => size(this%fock%general, 1))
         if (allocated(this%tangent)) then
            kappa = antisymmetric_matrix(matmul(this%tangent, x), this%rows, this%cols, n_mo)
         else
            kappa = antisymmetric_matrix(x, this%rows, this%cols, n_mo)
         end if
      end associate
   end function operator_kappa_of

   pure function operator_gradient_along(this, flat) result(gradient)
      !! Derivatives along `rows` and `cols` as those along the parameters
      class(orbital_hessian_operator_t), intent(in) :: this
      real(dp), intent(in) :: flat(:)   !! (size(rows))
      real(dp), allocatable :: gradient(:)

      if (allocated(this%tangent)) then
         gradient = matmul(flat, this%tangent)
      else
         gradient = flat
      end if
   end function operator_gradient_along

   subroutine operator_at_fixed_ci(this, hessian)
      !! The orbital Hessian at a fixed CI vector, whole
      class(orbital_hessian_operator_t), intent(in) :: this
      real(dp), allocatable, intent(out) :: hessian(:, :)   !! (n_parameters, n_parameters)

      real(dp), allocatable :: every(:, :), half(:, :)

      call orbital_hessian_from_blocks(this%a_block, this%b_block, &
                                       orbital_counts_t(this%n_inactive, this%n_active), &
                                       this%dm1, this%dm2, this%fock, this%rows, this%cols, &
                                       hessian, this%most_threads)
      if (.not. allocated(this%tangent)) return
      call move_alloc(hessian, every)
      allocate (half(size(every, 1), size(this%tangent, 2)))
      hessian = this%bend
      call pic_gemm(every, this%tangent, half)
      call pic_gemm(this%tangent, half, hessian, transa="T", alpha=1.0_dp, beta=1.0_dp)
   end subroutine operator_at_fixed_ci

   subroutine operator_integral_change(this, rotation, dh1e, deri)
      !! The active integrals differentiated along a rotation
      class(orbital_hessian_operator_t), intent(in) :: this
      real(dp), intent(in) :: rotation(:)   !! (n_param)
      real(dp), allocatable, intent(out) :: dh1e(:, :), deri(:, :, :, :)

      call one_index_active_integrals(this%a_block, this%b_block, this%fock%inactive, &
                                      this%n_inactive, this%n_active, &
                                      this%kappa_of(rotation), dh1e, deri)
   end subroutine operator_integral_change

   subroutine operator_density_gradient(this, ddm1, ddm2, gradient)
      !! The orbital gradient a change of the active densities adds
      class(orbital_hessian_operator_t), intent(in) :: this
      real(dp), intent(in) :: ddm1(:, :), ddm2(:, :, :, :)
      real(dp), intent(out) :: gradient(:)   !! (n_param)

      real(dp), allocatable :: general(:, :)
      integer :: l

      call general_fock_from_blocks(this%a_block, this%b_block, this%fock%inactive, &
                                    this%n_inactive, this%n_active, ddm1, ddm2, .true., &
                                    general)
      gradient = this%gradient_along([(2.0_dp*(general(this%cols(l), this%rows(l)) &
                                               - general(this%rows(l), this%cols(l))), &
                                       l=1, size(this%rows))])
   end subroutine operator_density_gradient

   function operator_active_pairs(this) result(pairs)
      !! The two active orbitals each rotation mixes, zeros where it does not
      class(orbital_hessian_operator_t), intent(in) :: this
      integer, allocatable :: pairs(:, :)   !! (2, n_param)

      integer :: l

      allocate (pairs(2, size(this%rows)), source=0)
      do l = 1, size(this%rows)
         if (min(this%rows(l), this%cols(l)) <= this%n_inactive) cycle
         if (max(this%rows(l), this%cols(l)) > this%n_inactive + this%n_active) cycle
         pairs(:, l) = [this%rows(l), this%cols(l)] - this%n_inactive
      end do
      if (.not. allocated(this%tangent)) return
      ! Each parameter is one of the rotations, and others that follow it.
      pairs = pairs(:, this%free)
   end function operator_active_pairs

   subroutine relaxed_hessian_apply(this, x, hx, error)
      !! The Hessian times one vector of rotation parameters, by differences of
      !! the gradient
      class(relaxed_hessian_t), intent(inout) :: this
      real(dp), intent(in) :: x(:)      !! (n_param)
      real(dp), intent(out) :: hx(:)    !! (n_param)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: ahead(:), behind(:)
      real(dp) :: turn, overlap
      integer(int64) :: i

      hx = 0.0_dp
      if (error%has_error()) return
      turn = DIFFERENCE/max(norm2(x), tiny(1.0_dp))
      call tall_store(this%state, this%guess(:, 1))
      call this%gradient_at(turn*x, ahead, error)
      if (error%has_error()) return
      if (this%one_way) then
         hx = (ahead - this%slope)/turn
         return
      end if
      ! To first order the vector changes by as much the other way, up to the
      ! sign its solve has left it with.
      overlap = sign(1.0_dp, tall_dot(this%state, this%guess(:, 1)))
      !$omp parallel do default(shared) schedule(static) private(i)
      do i = 1_int64, size(this%state, kind=int64)
         this%guess(i, 1) = 2.0_dp*this%state(i) - overlap*this%guess(i, 1)
      end do
      !$omp end parallel do
      call this%gradient_at(-turn*x, behind, error)
      if (error%has_error()) return
      hx = (ahead - behind)/(2.0_dp*turn)
   end subroutine relaxed_hessian_apply

   subroutine relaxed_gradient_at(this, x, slope, error)
      !! The energy's derivatives along the parameters, at orbitals turned by `x`
      class(relaxed_hessian_t), intent(inout) :: this
      real(dp), intent(in) :: x(:)                       !! (n_param), radians
      real(dp), allocatable, intent(out) :: slope(:)     !! (n_param)
      type(error_t), intent(inout) :: error

      type(casci_result_t) :: ci
      type(mcscf_fock_t) :: fock
      type(link_table_t) :: none
      real(dp), allocatable :: rotation(:, :), moved(:, :), gradient(:, :)
      real(dp), allocatable :: a_mo(:, :, :, :), b_mo(:, :, :, :), unused(:, :, :)
      logical :: have_guess
      integer :: l

      if (error%has_error()) return
      call rotation_matrix(this%there%kappa_of(x), rotation)
      allocate (moved, mold=this%orbitals)
      call pic_gemm(this%orbitals, rotation, moved)
      call this%partition%keep(moved, error)
      if (error%has_error()) return
      have_guess = .true.
      call solve_ci(this%mol, moved, this%n_inactive, this%n_active, this%n_alpha, this%n_beta, &
                    none, none, unused, have_guess, this%penalise, ci, error, this%subspaces, &
                    this%min_electrons, this%max_electrons, this%guess, &
                    eri_packed=this%eri_packed, tolerance=CI_FOR_DIFFERENCES)
      if (error%has_error()) return
      this%ci_products = this%ci_products + ci%sigma_products
      this%unsolved = this%unsolved .or. .not. ci%converged
      call mo_integral_blocks(this%mol, moved, this%n_inactive + this%n_active, a_mo, b_mo, &
                              this%eri_packed)
      call fock_from_blocks(this%mol, moved, this%n_inactive, this%n_active, ci%dm1, ci%dm2, &
                            a_mo, b_mo, fock)
      deallocate (a_mo, b_mo)
      call orbital_gradient(fock, this%n_inactive, this%n_active, gradient, this%subspaces)
      gradient(1:this%n_frozen, :) = 0.0_dp
      gradient(:, 1:this%n_frozen) = 0.0_dp
      associate (rows => this%there%rows, cols => this%there%cols)
         call this%partition%linearise(moved, rows, cols, gradient, error, flat=.true.)
         if (error%has_error()) return
         slope = matmul([(gradient(rows(l), cols(l)), l=1, size(rows))], this%partition%tangent)
      end associate
   end subroutine relaxed_gradient_at

   pure function antisymmetric_matrix(flat, rows, cols, n_mo) result(kappa)
      !! Rotation parameters as the matrix `rotation_matrix` exponentiates
      real(dp), intent(in) :: flat(:)          !! (n_param)
      integer, intent(in) :: rows(:), cols(:)  !! From `rotation_parameters`
      integer, intent(in) :: n_mo
      real(dp) :: kappa(n_mo, n_mo)

      integer :: l

      kappa = 0.0_dp
      do l = 1, size(rows)
         kappa(rows(l), cols(l)) = flat(l)
         kappa(cols(l), rows(l)) = -flat(l)
      end do
   end function antisymmetric_matrix

   function approximate_hessian_diagonal(fock, rows, cols) result(diagonal)
      !! The one-electron approximation to the orbital Hessian's diagonal
      !!
      !!     H_pq,pq ~ 2 (n_q f_pp + n_p f_qq) - 2 (F_pp + F_qq)
      !!
      !! with `n` the occupations, `f = FI + FA` and `F` the generalised Fock.
      !! For an inactive-virtual pair it is `4 (f_aa - f_ii)`.
      type(mcscf_fock_t), intent(in) :: fock
      integer, intent(in) :: rows(:), cols(:)
      real(dp) :: diagonal(size(rows))

      integer :: l, p, q

      do l = 1, size(rows)
         p = rows(l)
         q = cols(l)
         diagonal(l) = 2.0_dp*(fock%occupation(q)*(fock%inactive(p, p) + fock%active(p, p)) &
                               + fock%occupation(p)*(fock%inactive(q, q) + fock%active(q, q))) &
                       - 2.0_dp*(fock%general(p, p) + fock%general(q, q))
      end do
   end function approximate_hessian_diagonal

   subroutine softest_rotation(operator, length, kappa, found, error, iterative, &
                               ci_change, start)
      !! The rotation of lowest curvature, and what following it is worth
      !!
      !! Off every symmetry the orbitals have, since the rotation out of a
      !! saddle usually breaks one.
      type(orbital_hessian_operator_t), intent(inout) :: operator   !! With a `response`
      real(dp), intent(in) :: length
         !! Largest element of `kappa`, in radians
      real(dp), allocatable, intent(out) :: kappa(:, :)
      type(soft_rotation_t), intent(out) :: found
      type(error_t), intent(inout) :: error
      logical, intent(in), optional :: iterative
         !! False: build the Hessian from its products with every rotation, each
         !! with a CI response solved for it, and diagonalise that. Many times
         !! dearer, and what the search is held to in the unit tests.
      real(dp), allocatable, intent(out), optional :: ci_change(:)
         !! As `coupled_step_t`, of the search and for a rotation by `kappa`
      real(dp), intent(in), optional :: start(:, :)   !! As `coupled_softest_mode`

      type(coupled_step_t) :: mode
      real(dp), allocatable :: fixed(:, :), values(:), vectors(:, :), unit(:)
      integer :: n_mo, n_param, k, info, already
      logical :: search

      if (error%has_error()) return
      n_mo = size(operator%a_block, 1)
      n_param = operator%n_parameters()
      if (n_param == 0) then
         allocate (kappa(n_mo, n_mo), source=0.0_dp)
         if (present(ci_change)) allocate (ci_change(size(operator%response%vector, kind=int64)), &
                                           source=0.0_dp)
         found%settled = .true.
         return
      end if

      search = .true.
      if (present(iterative)) search = iterative
      already = operator%response%products
      if (search) then
         call operator%at_fixed_ci(fixed)
         call coupled_softest_mode(operator, operator%response, fixed, mode, error, start)
         if (error%has_error()) return
         found%settled = mode%settled
         found%lowest = mode%lowest
      else
         allocate (vectors(n_param, n_param), values(n_param), unit(n_param))
         do k = 1, n_param
            unit = 0.0_dp
            unit(k) = 1.0_dp
            call operator%apply(unit, vectors(:, k), error)
            if (error%has_error()) return
         end do
         vectors = 0.5_dp*(vectors + transpose(vectors))
         call pic_syev(vectors, values, jobz="V", uplo="U", info=info)
         if (info /= 0) then
            call error%set(ERROR_VALIDATION, "the orbital Hessian could not be "// &
                           "diagonalized (info = "//to_char(info)//")")
            return
         end if
         found%settled = operator%response%unsolved == 0
         found%lowest = values(1)
         mode%rotation = vectors(:, 1)
      end if
      found%products = operator%response%products - already
      associate (scale => length/maxval(abs(mode%rotation)))
         if (present(ci_change) .and. search) ci_change = scale*mode%ci_change
         mode%rotation = scale*mode%rotation
      end associate
      found%predicted = -0.5_dp*found%lowest*dot_product(mode%rotation, mode%rotation)
      kappa = operator%kappa_of(mode%rotation)
   end subroutine softest_rotation

   subroutine coupled_rotation(operator, gradient, trust, explore, step, kappa, error)
      !! The next rotation of an optimisation whose Hessian has the CI in it
      type(orbital_hessian_operator_t), intent(inout) :: operator   !! With a `response`
      real(dp), intent(in) :: gradient(:, :)   !! (n_mo, n_mo), as `orbital_gradient`
      real(dp), intent(in) :: trust
         !! Largest element a rotation may have, in radians
      integer, intent(in) :: explore   !! As `coupled_newton_step`
      type(coupled_step_t), intent(out) :: step
      real(dp), allocatable, intent(out) :: kappa(:, :)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: fixed(:, :), flat_gradient(:)
      integer :: l

      if (error%has_error()) return
      flat_gradient = operator%gradient_along( &
                      [(gradient(operator%rows(l), operator%cols(l)), l=1, size(operator%rows))])
      call operator%at_fixed_ci(fixed)
      call coupled_newton_step(operator, operator%response, fixed, flat_gradient, trust, &
                               max(TIGHTEST_TOLERANCE, &
                                   min(LOOSEST_TOLERANCE, sqrt(maxval(abs(flat_gradient))))), &
                               explore, step, error)
      if (error%has_error()) return
      kappa = operator%kappa_of(step%rotation)
   end subroutine coupled_rotation

   subroutine iterative_newton_step(operator, gradient, escape, kappa, lowest, predicted, &
                                    products, error, control)
      !! `newton_step` without building or diagonalising the Hessian
      !!
      !! `mqc_orbital_rotation`'s `subspace_newton_step` on the operator, with
      !! `approximate_hessian_diagonal` as its preconditioner, so the level
      !! shift and saddle escape are `level_shifted_step`'s on the projected
      !! Hessian. `lowest` is then an upper bound on the smallest curvature.
      type(orbital_hessian_operator_t), intent(inout) :: operator
      real(dp), intent(in) :: gradient(:, :)   !! (n_mo, n_mo), as `orbital_gradient`
      real(dp), intent(in) :: escape
         !! How far to displace a mode that has negative curvature and no
         !! gradient, in radians
      real(dp), allocatable, intent(out) :: kappa(:, :)
      real(dp), intent(out) :: lowest
      real(dp), intent(out) :: predicted
         !! What the quadratic model says the step is worth, as a positive
         !! energy decrease
      integer, intent(out) :: products
         !! Hessian-vector products spent
      type(error_t), intent(inout) :: error
      type(step_control_t), intent(in), optional :: control
         !! `ITERATIVE_SUBSPACE` and `ITERATIVE_TOLERANCE` if absent

      type(step_control_t) :: how
      real(dp), allocatable :: flat_gradient(:), step(:)
      integer :: n_mo, n_param, l

      how = step_control_t(max_subspace=ITERATIVE_SUBSPACE, tolerance=ITERATIVE_TOLERANCE)
      if (present(control)) how = control
      lowest = 0.0_dp
      predicted = 0.0_dp
      products = 0
      if (error%has_error()) return
      n_mo = size(gradient, 1)
      n_param = size(operator%rows)
      allocate (kappa(n_mo, n_mo))
      kappa = 0.0_dp
      if (n_param == 0) return

      allocate (flat_gradient(n_param))
      do l = 1, n_param
         flat_gradient(l) = gradient(operator%rows(l), operator%cols(l))
      end do
      call subspace_newton_step(operator, &
                                approximate_hessian_diagonal(operator%fock, operator%rows, &
                                                             operator%cols), &
                                flat_gradient, escape, step, lowest, predicted, products, error, how)
      if (error%has_error()) return

      do l = 1, n_param
         kappa(operator%rows(l), operator%cols(l)) = step(l)
         kappa(operator%cols(l), operator%rows(l)) = -step(l)
      end do
   end subroutine iterative_newton_step

   subroutine orbital_hessian(mol, orbitals, n_inactive, n_active, dm1, dm2, fock, &
                              rows, cols, hessian, error)
      !! The exact orbital Hessian at fixed CI, over the non-redundant rotations
      !!
      !! One column per parameter, each the differentiated Fock matrix of
      !! `one_index_fock` read through the gradient expression. Dense, because
      !! the point of building it is to *diagonalise* it: escaping a saddle
      !! needs the eigenvalues.
      !!
      !! The two integral blocks are `n_mo^2 n_occ^2` each. Everything an MCSCF
      !! Hessian needs has at most two general indices because the density
      !! matrices supply the rest, so no `n_mo^4` MO tensor is ever formed.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: orbitals(:, :)      !! (n_ao, n_mo)
      integer, intent(in) :: n_inactive, n_active
      real(dp), intent(in) :: dm1(:, :), dm2(:, :, :, :)
      type(mcscf_fock_t), intent(in) :: fock
      integer, intent(in) :: rows(:), cols(:)     !! From `rotation_parameters`
      real(dp), allocatable, intent(out) :: hessian(:, :)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: a_mo(:, :, :, :), b_mo(:, :, :, :)

      if (error%has_error()) return
      if (size(rows) == 0) then
         allocate (hessian(0, 0))
         return
      end if
      call mo_integral_blocks(mol, orbitals, n_inactive + n_active, a_mo, b_mo)
      call orbital_hessian_from_blocks(a_mo, b_mo, orbital_counts_t(n_inactive, n_active), &
                                       dm1, dm2, fock, rows, cols, hessian)
   end subroutine orbital_hessian

   pure function hessian_buffer_bytes(n_mo, n_inactive, n_active) result(bytes)
      !! What one thread of `orbital_hessian_from_blocks` allocates at its peak,
      !! the arrays of `fock_kernel` for `COLUMN_BLOCK` columns
      integer, intent(in) :: n_mo, n_inactive, n_active
      real(dp) :: bytes

      real(dp) :: n, o, a, set, throughout, mean_fields, integrals

      n = real(n_mo, dp)
      o = real(n_inactive + n_active, dp)
      a = real(n_active, dp)
      set = real(COLUMN_BLOCK, dp)
      ! The rotations, their images and the occupations.
      throughout = 2.0_dp*n*n*set + n*n
      ! Two densities and two potentials for each, and `potential_kernel`'s.
      mean_fields = 2.0_dp*set*(n*n + n*o + 6.0_dp*n*o + (n - o)*o)
      ! Two potentials, two half-transformed Fock matrices, and `(n u|v w)`.
      integrals = 2.0_dp*set*(n*o + n*n) + n*a**3*(set + 1.0_dp) + a**4 + n*(2.0_dp*o + a)
      bytes = 8.0_dp*(throughout + max(mean_fields, integrals))
   end function hessian_buffer_bytes

   pure function threads_that_fit(threads, buffer, left) result(few)
      !! How many of the threads may each hold a buffer, and one at the least
      integer, intent(in) :: threads
      real(dp), intent(in) :: buffer, left   !! Bytes of one, and bytes there are
      integer :: few

      few = threads
      if (left < real(threads, dp)*buffer) few = max(1, int(left/buffer))
   end function threads_that_fit

   subroutine orbital_hessian_from_blocks(a_block, b_block, counts, dm1, dm2, fock, rows, &
                                          cols, hessian, most_threads)
      !! `orbital_hessian`, from MO integral blocks the caller already holds
      real(dp), intent(in), contiguous :: a_block(:, :, :, :)
         !! (n_mo, n_occ, n_mo, n_occ): `(p q|r s)`, `q` and `s` occupied
      real(dp), intent(in), contiguous :: b_block(:, :, :, :)
         !! (n_mo, n_mo, n_occ, n_occ): `(p q|r s)`, `r` and `s` occupied
      type(orbital_counts_t), intent(in) :: counts
      real(dp), intent(in) :: dm1(:, :), dm2(:, :, :, :)
      type(mcscf_fock_t), intent(in) :: fock
      integer, intent(in) :: rows(:), cols(:)     !! From `rotation_parameters`
      real(dp), allocatable, intent(out) :: hessian(:, :)
      integer, intent(in), optional :: most_threads
         !! Threads that may each hold `hessian_buffer_bytes`, all if absent

      real(dp), allocatable :: kappa_block(:, :, :), transformed(:, :, :)
      integer :: n_mo, n_param, k, l, k0, k1, nk, threads

      n_mo = size(a_block, 1)
      n_param = size(rows)
      allocate (hessian(n_param, n_param))
      if (n_param == 0) return

      ! `one_index_fock_many` calls the BLAS from inside these threads, so this
      ! scales only with a sequential BLAS (AGENTS.md, "Performance"); a
      ! threaded one contends with the loop instead.
      threads = omp_get_max_threads()
      if (present(most_threads)) threads = max(1, min(threads, most_threads))
      !$omp parallel do schedule(dynamic) default(shared) num_threads(threads) &
      !$omp    private(k0, k1, nk, k, l, kappa_block, transformed)
      do k0 = 1, n_param, COLUMN_BLOCK
         k1 = min(k0 + COLUMN_BLOCK - 1, n_param)
         nk = k1 - k0 + 1
         allocate (kappa_block(n_mo, n_mo, nk), transformed(n_mo, n_mo, nk))
         kappa_block = 0.0_dp
         do k = k0, k1
            kappa_block(rows(k), cols(k), k - k0 + 1) = 1.0_dp
            kappa_block(cols(k), rows(k), k - k0 + 1) = -1.0_dp
         end do
         call one_index_fock_many(a_block, b_block, fock, dm1, dm2, &
                                  counts%n_inactive, counts%n_active, kappa_block, transformed)
         do k = k0, k1
            do l = 1, n_param
               hessian(l, k) = 2.0_dp*(transformed(cols(l), rows(l), k - k0 + 1) &
                                       - transformed(rows(l), cols(l), k - k0 + 1))
            end do
         end do
         deallocate (kappa_block, transformed)
      end do
      !$omp end parallel do

      ! Symmetric in exact arithmetic. Away from a stationary point the two
      ! triangles differ by rounding and by the antisymmetric term that
      ! distinguishes differentiating the gradient from differentiating the
      ! energy twice, which this average removes.
      hessian = 0.5_dp*(hessian + transpose(hessian))
   end subroutine orbital_hessian_from_blocks

   subroutine mo_integral_blocks(mol, orbitals, n_occ, a_block, b_block, eri_packed)
      !! The two MO integral blocks the orbital Hessian and the generalised
      !! Fock matrix are built from, from one pass over the AO integrals
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: orbitals(:, :)      !! (n_ao, n_mo)
      integer, intent(in) :: n_occ
      real(dp), allocatable, intent(out) :: a_block(:, :, :, :)
         !! (n_mo, n_occ, n_mo, n_occ): `(p q|r s)`, `q` and `s` occupied
      real(dp), allocatable, intent(out) :: b_block(:, :, :, :)
         !! (n_mo, n_mo, n_occ, n_occ): `(p q|r s)`, `r` and `s` occupied
      real(dp), intent(in), optional :: eri_packed(:, :)
         !! `mol%eris_packed`, when the caller already holds it

      real(dp), allocatable :: own(:, :), occ_first(:, :, :, :)
      integer :: n_mo

      n_mo = size(orbitals, 2)
      ! Each transform takes its occupied indices first: the first half's
      ! cost scales with the first pair's width, and n_occ is well below n_mo.
      if (present(eri_packed)) then
         call transform_block(eri_packed, orbitals(:, 1:n_occ), orbitals, &
                              orbitals(:, 1:n_occ), orbitals, occ_first)
      else
         call mol%eris_packed(own)
         call transform_block(own, orbitals(:, 1:n_occ), orbitals, &
                              orbitals(:, 1:n_occ), orbitals, occ_first)
      end if
      a_block = reshape(occ_first, [n_mo, n_occ, n_mo, n_occ], order=[2, 1, 4, 3])
      deallocate (occ_first)
      if (present(eri_packed)) then
         call transform_block(eri_packed, orbitals(:, 1:n_occ), orbitals(:, 1:n_occ), &
                              orbitals, orbitals, occ_first)
      else
         call transform_block(own, orbitals(:, 1:n_occ), orbitals(:, 1:n_occ), &
                              orbitals, orbitals, occ_first)
      end if
      b_block = reshape(occ_first, [n_mo, n_mo, n_occ, n_occ], order=[3, 4, 1, 2])
   end subroutine mo_integral_blocks

   subroutine fock_from_blocks(mol, orbitals, n_inactive, n_active, dm1, dm2, a_block, &
                               b_block, fock)
      !! `generalized_fock`, from the MO integral blocks instead of direct AO
      !! Fock builds
      !!
      !! `FI = h + sum_i [2 (pq|ii) - (pi|qi)]` and
      !! `FA = sum_tu D_tu [(pq|tu) - (pt|qu)/2]` over every orbital pair, and
      !! `(n u|v w)` is a slice of `a_block`.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: orbitals(:, :)      !! (n_ao, n_mo)
      integer, intent(in) :: n_inactive, n_active
      real(dp), intent(in) :: dm1(:, :)           !! Active one-particle density
      real(dp), intent(in) :: dm2(:, :, :, :)     !! Active two-particle density
      real(dp), intent(in) :: a_block(:, :, :, :)
         !! (n_mo, n_occ, n_mo, n_occ): `(p q|r s)`, `q` and `s` occupied
      real(dp), intent(in) :: b_block(:, :, :, :)
         !! (n_mo, n_mo, n_occ, n_occ): `(p q|r s)`, `r` and `s` occupied
      type(mcscf_fock_t), intent(out) :: fock

      real(dp), allocatable :: h_ao(:, :), work(:, :)
      real(dp) :: accumulated
      integer :: n_ao, n_mo, n_occ, i, t, u, v, w, n, ta, ua

      n_ao = size(orbitals, 1)
      n_mo = size(orbitals, 2)
      n_occ = n_inactive + n_active

      call mol%core_hamiltonian(h_ao)
      allocate (fock%inactive(n_mo, n_mo), fock%active(n_mo, n_mo), work(n_ao, n_mo))
      call pic_gemm(h_ao, orbitals, work)
      call pic_gemm(orbitals, work, fock%inactive, transa="T")
      do i = 1, n_inactive
         fock%inactive = fock%inactive + 2.0_dp*b_block(:, :, i, i) - a_block(:, i, :, i)
      end do

      fock%active = 0.0_dp
      do u = 1, n_active
         ua = n_inactive + u
         do t = 1, n_active
            ta = n_inactive + t
            fock%active = fock%active + dm1(t, u)*(b_block(:, :, ta, ua) &
                                                   - 0.5_dp*a_block(:, ta, :, ua))
         end do
      end do

      allocate (fock%general(n_mo, n_mo), fock%occupation(n_mo))
      fock%general = 0.0_dp
      fock%occupation = 0.0_dp

      do i = 1, n_inactive
         fock%occupation(i) = 2.0_dp
         do n = 1, n_mo
            fock%general(i, n) = 2.0_dp*(fock%inactive(n, i) + fock%active(n, i))
         end do
      end do

      do t = 1, n_active
         fock%occupation(n_inactive + t) = dm1(t, t)
         do n = 1, n_mo
            accumulated = 0.0_dp
            do u = 1, n_active
               accumulated = accumulated + dm1(t, u)*fock%inactive(n, n_inactive + u)
            end do
            do w = 1, n_active
               do v = 1, n_active
                  do u = 1, n_active
                     accumulated = accumulated + dm2(t, u, v, w)* &
                                   a_block(n, n_inactive + u, n_inactive + v, n_inactive + w)
                  end do
               end do
            end do
            fock%general(n_inactive + t, n) = accumulated
         end do
      end do
   end subroutine fock_from_blocks

   subroutine one_index_fock(a_block, b_block, fock, dm1, dm2, n_inactive, n_active, &
                             kappa, transformed)
      !! The generalised Fock matrix differentiated along one orbital rotation
      !!
      !!     (H kappa)_pq = 2 (Ft_qp - Ft_pq)
      !!
      !! with `Ft` built exactly as `generalized_fock` builds `F`, but with each
      !! orbital in turn replaced by `C kappa`. `one_index_fock_many` for one
      !! rotation.
      !!
      !! The density matrices are the ones the CI produced and are held fixed:
      !! this is the orbital-orbital block at fixed CI, not the full second
      !! derivative of the two-step energy. The difference is a Schur complement
      !! that only makes eigenvalues smaller, so a negative direction found here
      !! is a genuine one.
      real(dp), intent(in), contiguous :: a_block(:, :, :, :)
         !! `(p q|r s)`, `q` and `s` occupied
      real(dp), intent(in), contiguous :: b_block(:, :, :, :)
         !! `(p q|r s)`, `r` and `s` occupied
      type(mcscf_fock_t), intent(in) :: fock
      real(dp), intent(in) :: dm1(:, :), dm2(:, :, :, :)
      integer, intent(in) :: n_inactive, n_active
      real(dp), intent(in) :: kappa(:, :)           !! (n_mo, n_mo), antisymmetric
      real(dp), intent(out) :: transformed(:, :)    !! (n_mo, n_mo)

      real(dp), allocatable :: kappa_stack(:, :, :), fock_stack(:, :, :)
      integer :: n_mo

      n_mo = size(kappa, 1)
      allocate (kappa_stack(n_mo, n_mo, 1), fock_stack(n_mo, n_mo, 1))
      kappa_stack(:, :, 1) = kappa
      call one_index_fock_many(a_block, b_block, fock, dm1, dm2, n_inactive, n_active, &
                               kappa_stack, fock_stack)
      transformed = fock_stack(:, :, 1)
   end subroutine one_index_fock

   subroutine one_index_fock_many(a_block, b_block, fock, dm1, dm2, n_inactive, n_active, &
                                  kappas, transformed)
      !! `one_index_fock` for a stack of rotations, with the integral
      !! contractions done as matrix products over the whole stack
      !!
      !! Uses that each `kappa` is antisymmetric and that the Fock and
      !! occupation matrices are symmetric, so `kappa M = -(M kappa)^T`.
      real(dp), intent(in), contiguous :: a_block(:, :, :, :)
         !! `(p q|r s)`, `q` and `s` occupied
      real(dp), intent(in), contiguous :: b_block(:, :, :, :)
         !! `(p q|r s)`, `r` and `s` occupied
      type(mcscf_fock_t), intent(in) :: fock
      real(dp), intent(in) :: dm1(:, :), dm2(:, :, :, :)
      integer, intent(in) :: n_inactive, n_active
      real(dp), intent(in), contiguous :: kappas(:, :, :)
         !! (n_mo, n_mo, n_set), each antisymmetric
      real(dp), intent(out), contiguous :: transformed(:, :, :)    !! (n_mo, n_mo, n_set)

      call fock_kernel(size(kappas, 1), n_inactive, n_active, size(kappas, 3), a_block, &
                       b_block, fock, dm1, dm2, kappas, transformed)
   end subroutine one_index_fock_many

   subroutine fock_kernel(n_mo, n_inactive, n_active, n_set, a_block, b_block, fock, dm1, &
                          dm2, kappas, transformed)
      !! `one_index_fock_many`, with explicit shapes so that slices of the
      !! integral blocks go to BLAS as an element and a leading dimension
      integer, intent(in) :: n_mo, n_inactive, n_active, n_set
      real(dp), intent(in) :: a_block(n_mo, n_inactive + n_active, n_mo, n_inactive + n_active)
      real(dp), intent(in) :: b_block(n_mo, n_mo, n_inactive + n_active, n_inactive + n_active)
      type(mcscf_fock_t), intent(in) :: fock
      real(dp), intent(in) :: dm1(n_active, n_active)
      real(dp), intent(in) :: dm2(n_active, n_active, n_active, n_active)
      real(dp), intent(in) :: kappas(n_mo, n_mo, n_set)
      real(dp), intent(out) :: transformed(n_mo, n_mo, n_set)

      real(dp), allocatable :: occupations(:, :), product(:, :)
      real(dp), allocatable :: rotated_densities(:, :, :), rotated_potentials(:, :, :)
      real(dp), allocatable :: fi_kappa(:, :), fa_kappa(:, :)
      real(dp), allocatable :: f_inactive(:, :), f_active(:, :)
      real(dp), allocatable :: a_gaaa(:, :), eri_gaaa(:, :, :, :, :)
      real(dp), allocatable :: active_rows(:, :), dm2_rows(:, :)
      integer :: n_occ, n_act3, k, i, u, v, w, lo, hi, ia

      n_occ = n_inactive + n_active
      n_act3 = n_active**3
      ia = n_inactive + 1

      ! The inactive density is C_i C_i^T, so its derivative replaces one factor
      ! at a time and is non-zero only where exactly one index is inactive --
      ! which is also why a rotation between two inactive orbitals moves
      ! nothing. The active one is `kappa D - D kappa`.
      allocate (occupations(n_mo, n_mo), product(n_mo, n_mo*n_set))
      occupations = 0.0_dp
      occupations(n_inactive + 1:n_occ, n_inactive + 1:n_occ) = dm1
      call pic_dgemm_x("N", "N", n_mo, n_mo*n_set, n_mo, 1.0_dp, occupations, n_mo, &
                       kappas, n_mo, 0.0_dp, product, n_mo)
      allocate (rotated_densities(n_mo, n_mo, 2*n_set))
      do k = 1, n_set
         lo = (k - 1)*n_mo + 1
         hi = k*n_mo
         rotated_densities(:, :, 2*k - 1) = 0.0_dp
         rotated_densities(:, 1:n_inactive, 2*k - 1) = 2.0_dp*kappas(:, 1:n_inactive, k)
         rotated_densities(1:n_inactive, :, 2*k - 1) = rotated_densities(1:n_inactive, :, 2*k - 1) &
                                                       - 2.0_dp*kappas(1:n_inactive, :, k)
         rotated_densities(:, :, 2*k) = -transpose(product(:, lo:hi)) - product(:, lo:hi)
      end do
      deallocate (product)

      allocate (rotated_potentials(n_mo, n_occ, 2*n_set))
      call potential_kernel(n_mo, n_occ, 2*n_set, a_block, b_block, rotated_densities, rotated_potentials)
      deallocate (rotated_densities)

      ! Two contributions to each Fock matrix: the orbitals it is expressed in,
      ! which give a commutator, and the orbitals its density was built from,
      ! which give the potential above.
      allocate (fi_kappa(n_mo, n_mo*n_set), fa_kappa(n_mo, n_mo*n_set))
      call pic_dgemm_x("N", "N", n_mo, n_mo*n_set, n_mo, 1.0_dp, fock%inactive, n_mo, &
                       kappas, n_mo, 0.0_dp, fi_kappa, n_mo)
      call pic_dgemm_x("N", "N", n_mo, n_mo*n_set, n_mo, 1.0_dp, fock%active, n_mo, &
                       kappas, n_mo, 0.0_dp, fa_kappa, n_mo)

      ! (nu|vw) has four orbitals in it and so four terms, one per index, each
      ! a product of `kappa` with a slice of an integral block written straight
      ! into a strided view of `eri_gaaa(n, u, v, w, k)`.
      allocate (a_gaaa(n_mo, n_act3), eri_gaaa(n_mo, n_active, n_active, n_active, n_set))
      a_gaaa = reshape(a_block(:, ia:n_occ, ia:n_occ, ia:n_occ), [n_mo, n_act3])
      do k = 1, n_set
         ! sum_m kappa_mn (m u|v w): the first index transformed
         call pic_dgemm_x("T", "N", n_mo, n_act3, n_mo, 1.0_dp, kappas(1, 1, k), n_mo, &
                          a_gaaa, n_mo, 0.0_dp, eri_gaaa(1, 1, 1, 1, k), n_mo)
         do w = 1, n_active
            do v = 1, n_active
               ! sum_m (n m|v w) kappa_mu: the second index
               call pic_dgemm_x("N", "N", n_mo, n_active, n_mo, 1.0_dp, &
                                b_block(1, 1, n_inactive + v, n_inactive + w), n_mo, &
                                kappas(1, ia, k), n_mo, 1.0_dp, eri_gaaa(1, 1, v, w, k), n_mo)
            end do
         end do
         do w = 1, n_active
            do u = 1, n_active
               ! sum_m (n u|m w) kappa_mv: the third index
               call pic_dgemm_x("N", "N", n_mo, n_active, n_mo, 1.0_dp, &
                                a_block(1, n_inactive + u, 1, n_inactive + w), n_mo*n_occ, &
                                kappas(1, ia, k), n_mo, 1.0_dp, eri_gaaa(1, u, 1, w, k), &
                                n_mo*n_active)
            end do
         end do
         do v = 1, n_active
            do u = 1, n_active
               ! sum_m (n u|v m) kappa_mw = sum_m (n u|m v) kappa_mw: the fourth
               call pic_dgemm_x("N", "N", n_mo, n_active, n_mo, 1.0_dp, &
                                a_block(1, n_inactive + u, 1, n_inactive + v), n_mo*n_occ, &
                                kappas(1, ia, k), n_mo, 1.0_dp, eri_gaaa(1, u, v, 1, k), &
                                n_mo*n_active*n_active)
            end do
         end do
      end do
      deallocate (a_gaaa)

      ! The rows, assembled exactly as `generalized_fock` assembles them. The
      ! virtual rows stay zero because the density is, and the density is not
      ! what is being differentiated.
      allocate (f_inactive(n_mo, n_occ), f_active(n_mo, n_occ))
      allocate (active_rows(n_mo, n_active), dm2_rows(n_active, n_act3))
      dm2_rows = reshape(dm2, [n_active, n_act3])
      do k = 1, n_set
         lo = (k - 1)*n_mo + 1
         hi = k*n_mo
         f_inactive = fi_kappa(:, lo:lo + n_occ - 1) &
                      + transpose(fi_kappa(1:n_occ, lo:hi)) + rotated_potentials(:, :, 2*k - 1)
         f_active = fa_kappa(:, lo:lo + n_occ - 1) &
                    + transpose(fa_kappa(1:n_occ, lo:hi)) + rotated_potentials(:, :, 2*k)

         transformed(:, :, k) = 0.0_dp
         do i = 1, n_inactive
            transformed(i, :, k) = 2.0_dp*(f_inactive(:, i) + f_active(:, i))
         end do
         if (n_active > 0) then
            call pic_gemm(f_inactive(:, n_inactive + 1:n_occ), dm1, active_rows, transb="T")
            call pic_dgemm_x("N", "T", n_mo, n_active, n_act3, 1.0_dp, eri_gaaa(1, 1, 1, 1, k), &
                             n_mo, dm2_rows, n_active, 1.0_dp, active_rows, n_mo)
            transformed(n_inactive + 1:n_occ, :, k) = transpose(active_rows)
         end if
      end do

      deallocate (occupations, rotated_potentials, fi_kappa, fa_kappa, f_inactive, f_active)
      deallocate (eri_gaaa, active_rows, dm2_rows)
   end subroutine fock_kernel

   subroutine general_fock_from_blocks(a_block, b_block, inactive_fock, n_inactive, n_active, &
                                       dm1, dm2, delta_only, general)
      !! `mcscf_fock_t%general` of any active densities, from the integral blocks
      !! and the inactive Fock matrix alone
      real(dp), intent(in), contiguous :: a_block(:, :, :, :)
         !! `(p q|r s)`, `q` and `s` occupied
      real(dp), intent(in), contiguous :: b_block(:, :, :, :)
         !! `(p q|r s)`, `r` and `s` occupied
      real(dp), intent(in) :: inactive_fock(:, :)    !! (n_mo, n_mo)
      integer, intent(in) :: n_inactive, n_active
      real(dp), intent(in) :: dm1(:, :), dm2(:, :, :, :)
      logical, intent(in) :: delta_only
         !! The densities are a change of a state's, so the `2 FI` of the
         !! inactive rows, which does not depend on them, is left out
      real(dp), allocatable, intent(out) :: general(:, :)   !! (n_mo, n_mo)

      real(dp), allocatable :: occupations(:, :), potential(:, :)
      real(dp) :: accumulated
      integer :: n_mo, n_occ, i, t, u, v, w, n

      n_mo = size(inactive_fock, 1)
      n_occ = n_inactive + n_active
      allocate (occupations(n_mo, n_mo), potential(n_mo, n_occ), general(n_mo, n_mo))
      occupations = 0.0_dp
      occupations(n_inactive + 1:n_occ, n_inactive + 1:n_occ) = dm1
      call transformed_potential(a_block, b_block, n_occ, occupations, potential)

      general = 0.0_dp
      do i = 1, n_inactive
         do n = 1, n_mo
            general(i, n) = 2.0_dp*potential(n, i)
            if (.not. delta_only) general(i, n) = general(i, n) + 2.0_dp*inactive_fock(n, i)
         end do
      end do
      do t = 1, n_active
         do n = 1, n_mo
            accumulated = 0.0_dp
            do u = 1, n_active
               accumulated = accumulated + dm1(t, u)*inactive_fock(n, n_inactive + u)
            end do
            do w = 1, n_active
               do v = 1, n_active
                  do u = 1, n_active
                     accumulated = accumulated + dm2(t, u, v, w)* &
                                   a_block(n, n_inactive + u, n_inactive + v, n_inactive + w)
                  end do
               end do
            end do
            general(n_inactive + t, n) = accumulated
         end do
      end do
   end subroutine general_fock_from_blocks

   subroutine one_index_active_integrals(a_block, b_block, inactive_fock, n_inactive, &
                                         n_active, kappa, dh_eff, deri_act)
      !! The active space's integrals differentiated along one orbital rotation
      real(dp), intent(in), contiguous :: a_block(:, :, :, :)
         !! `(p q|r s)`, `q` and `s` occupied
      real(dp), intent(in), contiguous :: b_block(:, :, :, :)
         !! `(p q|r s)`, `r` and `s` occupied
      real(dp), intent(in) :: inactive_fock(:, :)    !! (n_mo, n_mo)
      integer, intent(in) :: n_inactive, n_active
      real(dp), intent(in) :: kappa(:, :)            !! (n_mo, n_mo), antisymmetric
      real(dp), allocatable, intent(out) :: dh_eff(:, :)          !! (n_active, n_active)
      real(dp), allocatable, intent(out) :: deri_act(:, :, :, :)  !! (n_active^4)

      real(dp), allocatable :: d_inactive(:, :), v_inactive(:, :)
      real(dp), allocatable :: left(:, :), right(:, :), comm_fi(:, :)
      integer :: n_mo, n_occ, t, u, v, w, ta, ua, va, wa

      n_mo = size(inactive_fock, 1)
      n_occ = n_inactive + n_active

      ! The inactive density's own one-index transform, verbatim from
      ! `one_index_fock`: non-zero only where exactly one index is inactive.
      allocate (d_inactive(n_mo, n_mo))
      d_inactive = 0.0_dp
      d_inactive(:, 1:n_inactive) = 2.0_dp*kappa(:, 1:n_inactive)
      d_inactive(1:n_inactive, :) = d_inactive(1:n_inactive, :) - 2.0_dp*kappa(1:n_inactive, :)

      allocate (v_inactive(n_mo, n_occ))
      call transformed_potential(a_block, b_block, n_occ, d_inactive, v_inactive)

      allocate (left(n_mo, n_mo), right(n_mo, n_mo))
      call pic_gemm(inactive_fock, kappa, left)
      call pic_gemm(kappa, inactive_fock, right)
      allocate (comm_fi(n_mo, n_occ))
      comm_fi = left(:, 1:n_occ) - right(:, 1:n_occ) + v_inactive

      allocate (dh_eff(n_active, n_active))
      do u = 1, n_active
         ua = n_inactive + u
         do t = 1, n_active
            ta = n_inactive + t
            dh_eff(t, u) = comm_fi(ta, ua)
         end do
      end do

      allocate (deri_act(n_active, n_active, n_active, n_active))
      do w = 1, n_active
         wa = n_inactive + w
         do v = 1, n_active
            va = n_inactive + v
            do u = 1, n_active
               ua = n_inactive + u
               do t = 1, n_active
                  ta = n_inactive + t
                  deri_act(t, u, v, w) = &
                     dot_product(kappa(:, ta), a_block(:, ua, va, wa)) &
                     + dot_product(kappa(:, ua), b_block(ta, :, va, wa)) &
                     + dot_product(kappa(:, va), a_block(ta, ua, :, wa)) &
                     + dot_product(kappa(:, wa), a_block(ta, ua, :, va))
               end do
            end do
         end do
      end do

      deallocate (d_inactive, v_inactive, left, right, comm_fi)
   end subroutine one_index_active_integrals

   subroutine transformed_potential(a_block, b_block, n_occ, density, potential)
      !! `J - K/2` of a differentiated density, in the MO basis
      !!
      !! Only the occupied columns are produced, because those are the only ones
      !! the generalised Fock reads: its virtual rows are zero, so nothing ever
      !! asks what the potential does between two empty orbitals.
      !!
      !! **The density must vanish on the virtual-virtual block**, which is what
      !! makes the two integral blocks sufficient. Both densities this is used
      !! for are one-index transforms of a density carried by occupied orbitals,
      !! so one index is always occupied. A density without that structure would
      !! need `(virtual virtual|virtual virtual)` integrals, which are not here.
      real(dp), intent(in), contiguous :: a_block(:, :, :, :)
         !! `(p q|r s)`, `q` and `s` occupied
      real(dp), intent(in), contiguous :: b_block(:, :, :, :)
         !! `(p q|r s)`, `r` and `s` occupied
      integer, intent(in) :: n_occ
      real(dp), intent(in) :: density(:, :)         !! (n_mo, n_mo), symmetric
      real(dp), intent(out) :: potential(:, :)      !! (n_mo, n_occ)

      real(dp), allocatable :: density_stack(:, :, :), potential_stack(:, :, :)
      integer :: n_mo

      n_mo = size(density, 1)
      allocate (density_stack(n_mo, n_mo, 1), potential_stack(n_mo, n_occ, 1))
      density_stack(:, :, 1) = density
      call transformed_potential_many(a_block, b_block, n_occ, density_stack, potential_stack)
      potential = potential_stack(:, :, 1)
   end subroutine transformed_potential

   subroutine transformed_potential_many(a_block, b_block, n_occ, densities, potentials)
      !! `transformed_potential` for a stack of densities, as matrix products
      !! over the whole stack
      real(dp), intent(in), contiguous :: a_block(:, :, :, :)
         !! (n_mo, n_occ, n_mo, n_occ): `(p q|r s)`, `q` and `s` occupied
      real(dp), intent(in), contiguous :: b_block(:, :, :, :)
         !! (n_mo, n_mo, n_occ, n_occ): `(p q|r s)`, `r` and `s` occupied
      integer, intent(in) :: n_occ
      real(dp), intent(in), contiguous :: densities(:, :, :)
         !! (n_mo, n_mo, n_set), each symmetric
      real(dp), intent(out), contiguous :: potentials(:, :, :)   !! (n_mo, n_occ, n_set)

      call potential_kernel(size(densities, 1), n_occ, size(densities, 3), a_block, b_block, &
                            densities, potentials)
   end subroutine transformed_potential_many

   subroutine potential_kernel(n_mo, n_occ, n_set, a_block, b_block, densities, potentials)
      !! `transformed_potential_many`, with explicit shapes so that slices of
      !! the integral blocks go to BLAS as an element and a leading dimension
      integer, intent(in) :: n_mo, n_occ, n_set
      real(dp), intent(in) :: a_block(n_mo, n_occ, n_mo, n_occ)
      real(dp), intent(in) :: b_block(n_mo, n_mo, n_occ, n_occ)
      real(dp), intent(in) :: densities(n_mo, n_mo, n_set)
      real(dp), intent(out) :: potentials(n_mo, n_occ, n_set)

      real(dp), allocatable :: occupied(:, :), weight(:, :), coulomb(:, :)
      real(dp), allocatable :: exchange(:, :, :), virtual(:, :, :), product(:, :)
      real(dp), allocatable :: mine(:, :, :)
      integer :: m, n_virt, k, q, r, s, p, row0, rows

      integer, parameter :: ROW_BLOCK = 512
         !! Rows of the Coulomb product per thread chunk

      m = n_mo*n_occ
      n_virt = n_mo - n_occ

      ! Coulomb. As a matrix, `a_block` is `(p q|r s)` with rows `(p q)` and
      ! columns `(r s)`. The block has only the second density index occupied;
      ! a pair with the first index occupied is the same integral read the
      ! other way round, so doubling the rows that are not occupied covers both.
      allocate (occupied(m, n_set), weight(m, n_set), coulomb(m, n_set))
      do k = 1, n_set
         occupied(:, k) = reshape(densities(:, 1:n_occ, k), [m])
         weight(:, k) = occupied(:, k)
         do s = 1, n_occ
            weight((s - 1)*n_mo + n_occ + 1:s*n_mo, k) = &
               2.0_dp*weight((s - 1)*n_mo + n_occ + 1:s*n_mo, k)
         end do
      end do
      ! Threaded over row blocks with sequential BLAS. Called from inside the
      ! orbital Hessian's own parallel loop, these regions run on one thread.
      !$omp parallel do schedule(static) default(shared) private(row0, rows)
      do row0 = 1, m, ROW_BLOCK
         rows = min(ROW_BLOCK, m - row0 + 1)
         call pic_dgemm_x("N", "N", rows, n_set, m, 1.0_dp, a_block(row0, 1, 1, 1), m, &
                          weight, m, 0.0_dp, coulomb(row0, 1), m)
      end do
      !$omp end parallel do

      ! Exchange, the half with both density indices in the occupied columns:
      ! `b_block(:, :, :, q)` is `(p r|s q)` with columns `(r s)`.
      allocate (exchange(n_mo, n_occ, n_set))
      !$omp parallel do schedule(static) default(shared)
      do q = 1, n_occ
         call pic_dgemm_x("N", "N", n_mo, n_set, m, 1.0_dp, b_block(1, 1, 1, q), n_mo, &
                          occupied, m, 0.0_dp, exchange(1, q, 1), n_mo*n_occ)
      end do
      !$omp end parallel do

      ! Exchange, the half with a virtual second density index. Swapping the
      ! density indices moves them to different slots of the integral, so it
      ! comes from the other block: sum over occupied r and virtual s of
      ! D_rs (s q|p r). The virtual rows of `a_block(:, :, :, r)` are a matrix
      ! over `(q p)` with leading dimension `n_mo`.
      if (n_virt > 0) then
         allocate (virtual(n_virt, n_set, n_occ))
         do r = 1, n_occ
            do k = 1, n_set
               virtual(:, k, r) = densities(r, n_occ + 1:n_mo, k)
            end do
         end do
         !$omp parallel default(shared) private(r, k, p, product, mine)
         allocate (product(m, n_set), mine(n_mo, n_occ, n_set))
         mine = 0.0_dp
         !$omp do schedule(static)
         do r = 1, n_occ
            call pic_dgemm_x("T", "N", m, n_set, n_virt, 1.0_dp, a_block(n_occ + 1, 1, 1, r), &
                             n_mo, virtual(1, 1, r), n_virt, 0.0_dp, product, m)
            do k = 1, n_set
               do p = 1, n_mo
                  mine(p, :, k) = mine(p, :, k) + product((p - 1)*n_occ + 1:p*n_occ, k)
               end do
            end do
         end do
         !$omp end do
         !$omp critical
         exchange = exchange + mine
         !$omp end critical
         deallocate (product, mine)
         !$omp end parallel
         deallocate (virtual)
      end if

      do k = 1, n_set
         potentials(:, :, k) = reshape(coulomb(:, k), [n_mo, n_occ]) - 0.5_dp*exchange(:, :, k)
      end do
      deallocate (occupied, weight, coulomb, exchange)
   end subroutine potential_kernel

   subroutine newton_step(hessian, gradient, rows, cols, escape, kappa, lowest, &
                          predicted, error)
      !! The Newton step for an MCSCF, as an antisymmetric `kappa`
      !!
      !! The step itself is `mqc_orbital_rotation`'s `level_shifted_step` --
      !! level shifting, the saddle escape and the predicted gain all live
      !! there, shared with the second-order SCF. What is left here is the only
      !! part that is MCSCF's: `(rows, cols)` says which orbital pair each
      !! parameter rotates, so the gradient is gathered out of the `n_mo` by
      !! `n_mo` matrix `orbital_gradient` produces and the step scattered back
      !! into an antisymmetric matrix `rotation_matrix` can exponentiate.
      real(dp), intent(in) :: hessian(:, :)
      real(dp), intent(in) :: gradient(:, :)   !! (n_mo, n_mo), as `orbital_gradient`
      integer, intent(in) :: rows(:), cols(:)  !! From `rotation_parameters`
      real(dp), intent(in) :: escape
         !! How far to displace a mode that has negative curvature and no
         !! gradient, in radians
      real(dp), allocatable, intent(out) :: kappa(:, :)
      real(dp), intent(out) :: lowest
         !! Smallest Hessian eigenvalue. Negative means the point the step was
         !! taken from is not a minimum, whatever the gradient says.
      real(dp), intent(out) :: predicted
         !! What the quadratic model says the step is worth, as a positive
         !! energy decrease.
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: flat_gradient(:), step(:)
      integer :: n_mo, n_param, l

      lowest = 0.0_dp
      predicted = 0.0_dp
      if (error%has_error()) return
      n_mo = size(gradient, 1)
      n_param = size(rows)
      allocate (kappa(n_mo, n_mo))
      kappa = 0.0_dp
      if (n_param == 0) return

      allocate (flat_gradient(n_param))
      do l = 1, n_param
         flat_gradient(l) = gradient(rows(l), cols(l))
      end do

      call level_shifted_step(hessian, flat_gradient, escape, step, lowest, &
                              predicted, error)
      if (error%has_error()) return

      do l = 1, n_param
         kappa(rows(l), cols(l)) = step(l)
         kappa(cols(l), rows(l)) = -step(l)
      end do

      deallocate (flat_gradient, step)
   end subroutine newton_step

   subroutine run_czt_casscf(mol, orbitals, n_inactive, n_active, n_alpha, n_beta, &
                             result, error, max_iterations, gradient_tol, verbose, checkpoint, &
                             subspaces, min_electrons, max_electrons, n_states, weights, &
                             iterative_hessian, n_frozen, partition, coupled_steps)
      !! Two-step CASSCF: solve the CI, move the orbitals, repeat
      !!
      !! Each macro-iteration solves the CI problem exactly at the current
      !! orbitals, builds the density matrices from it, and takes one Newton
      !! step on the orbitals. The CI is re-solved from the previous vector,
      !! which after the first few iterations is nearly the answer already.
      !!
      !! Two-step, so the orbital step ignores the coupling between orbital
      !! rotations and the CI coefficients. That costs iterations near the
      !! solution and nothing else, because the neglected block only makes the
      !! true curvature smaller than the one used here.
      !!
      !! **Except for a restricted space whose windows let electrons change
      !! subspace**, where it is most of the curvature. The step then minimises
      !! over the orbitals and the CI vector together, to second order and in a
      !! trust region (`mqc_ormas_coupled`), and a minimum is called one by the
      !! lowest curvature of the energy with its CI solved again.
      !!
      !! **Convergence means a small gradient *and* no negative curvature.** An
      !! optimiser built from the gradient alone stops wherever it vanishes,
      !! which on a symmetric starting guess can be a saddle: the rotations that
      !! would break the symmetry have exactly zero gradient and keep it. So the
      !! Hessian is built and diagonalised even on the iteration that looks
      !! converged.
      !!
      !! **With lone pairs held to their atoms** a run whose coupled steps do not
      !! fit in its memory steps the orbitals at a fixed CI vector instead. It
      !! ends in more iterations on a gradient that is zero for the same reason,
      !! and its curvature is then found with the CI solved again as well, from
      !! gradients a little to either side (`relaxed_hessian_t`).
      !!
      !! With those lone pairs convergence is not of the energy alone: which hybrids of
      !! an atom they are is set by a rule and not by the energy, so no curvature
      !! says whether they would stay. `partition`'s are turned a little once all
      !! else is converged, and the state is one if they come back to it.
      !!
      !! There is no extrapolation. Against a Newton step DIIS was measured
      !! worth one iteration either way, for an extra CI solve per iteration.
      ! TODO(mqc): `max_iterations = 0` skips the loop, leaving `largest`
      ! undefined and `dm1`/`dm2` unallocated where the assignments below read
      ! all three.
      type(czt_molecule_t), intent(in), target :: mol
      real(dp), intent(in) :: orbitals(:, :)
      integer, intent(in) :: n_inactive, n_active, n_alpha, n_beta
      type(casscf_result_t), intent(out) :: result
      type(error_t), intent(inout) :: error
      integer, intent(in), optional :: max_iterations
      real(dp), intent(in), optional :: gradient_tol
      logical, intent(in), optional :: verbose
      character(len=*), intent(in), optional :: checkpoint
         !! File the orbitals are written to at every macro-iteration
      integer, intent(in), optional :: subspaces(:), min_electrons(:), max_electrons(:)
         !! An occupation-restricted space, as `keywords.mcscf.ormas` gives it.
         !! Absent is a complete active space. All three or none.
      integer, intent(in), optional :: n_states
         !! State-averaged CASSCF over this many roots when greater than 1:
         !! the orbitals minimise `E_SA = sum_J w_J E_J`, and the orbital
         !! gradient and Hessian are built from the weighted densities. Needs
         !! `weights` and a complete active space. With `n_alpha == n_beta` the
         !! roots are singlets. **With any other spin they are the lowest roots
         !! of that `M_S`, whatever their spin**: `result%spins` says what they
         !! were, and the caller has to look.
      real(dp), intent(in), optional :: weights(:)
         !! One weight per state, summing to one
      logical, intent(in), optional :: iterative_hessian
         !! Take each Newton step iteratively (`iterative_newton_step`) instead
         !! of building and diagonalising the orbital Hessian. Absent, it is
         !! iterative above `ITERATIVE_HESSIAN_ABOVE` rotations. A restricted
         !! space with a window open always is.
      integer, intent(in), optional :: n_frozen
         !! Lowest inactive orbitals to leave as they come, none if absent. No
         !! rotation of one is a parameter, with an active or a virtual orbital
         !! or with another inactive one, and convergence is of the rest.
      type(atomic_partition_t), intent(inout), optional :: partition
         !! Hold the first of two subspaces to orbitals of single atoms. `atoms`
         !! and the counts set, the rest unset. The gradient and the curvature
         !! are then those under that constraint, at the hybrids it chooses, and
         !! the state handed out is one those hybrids come back to.
      logical, intent(in), optional :: coupled_steps
         !! With a `partition` whose lone pairs may have a hole: false steps the
         !! orbitals at a fixed CI vector, for far fewer CI vectors and more
         !! iterations. True, or absent, does that only where the vectors of
         !! coupled steps do not fit.
      ! All of a frozen orbital's rotations or none: with those among core
      ! and lone pairs alone left out, the ones between core and bonds and
      ! between bonds and lone pairs combine to the same thing.

      type(ormas_space_t) :: space
      type(ormas_memory_t) :: memory
      integer :: at_rest_held   !! CI vectors held to go back to, `HELD_AT_REST` or none
      integer :: accepted_held  !! And by steps at a fixed one, `HELD_BY_STEPS` or none
      character(len=:), allocatable :: why   !! What has the run take those
      real(dp) :: buffer, left  !! Bytes a thread needs for the orbital Hessian, and there are
      integer :: threads, held_then   !! That build it, and CI vectors there are then
      integer :: frozen
      logical :: restricted
      type(casci_result_t), target :: ci
      type(casci_result_t) :: trial_ci
      type(mcscf_fock_t) :: fock
      type(link_table_t) :: alpha, beta
      real(dp), allocatable, target :: a_mo(:, :, :, :), b_mo(:, :, :, :)
      integer :: hessian_products
      integer :: ci_products, density_builds   !! Over a restricted space, so far
      type(orbital_hessian_operator_t), target :: hessian_operator
      logical :: iterative
      logical :: coupled   !! Whether the Hessian carries the CI vector's response
      logical :: steps     !! Whether it is, and has a rotation to be stepped along
      logical :: apart     !! Steps at a fixed CI vector where a window is open
      type(relaxed_hessian_t) :: relaxed
      type(curvature_t) :: curvature
      type(lowering_t) :: lowering
      real(dp), allocatable :: taken(:)
         !! The last step taken apart, over the parameters; allocated until the
         !! gradient after it is known
      real(dp) :: taken_longest   !! Its largest element as a rotation, radians
      real(dp), allocatable :: slope(:), slope_before(:), expected(:)
         !! The gradient along the parameters now and before that step, and the
         !! change the Hessian at the fixed CI vector said there would be
      real(dp), allocatable, target :: current(:, :)
      real(dp), allocatable :: updated(:, :)
      real(dp), allocatable :: dm1(:, :), dm2(:, :, :, :)
      real(dp), allocatable :: gradient(:, :), hessian(:, :), kappa(:, :), rotation(:, :)
      real(dp), allocatable :: fixed(:, :)   !! `hessian` at the fixed CI vector
      real(dp), allocatable :: step_matrix(:, :), flat_step(:)
      real(dp), allocatable :: hybrid_turn(:, :)   !! As `asked_turn` gives it
      real(dp), allocatable :: guess(:, :, :)
      real(dp), allocatable :: flat_guess(:, :)
      real(dp), allocatable :: ci_change(:)
         !! First-order change of the CI vector along `kappa`, if `steps`
      type(coupled_step_t) :: step
      type(soft_rotation_t) :: softest
      real(dp), allocatable :: soft_modes(:, :)
         !! (n_param, 3) the softest of the last coupled step's
      real(dp), allocatable, target :: eri_packed(:, :)
      integer, allocatable :: rows(:), cols(:), held(:)
      character(len=160) :: line
      real(dp) :: tol, largest, previous, trust, scaling, lowest, predicted
      real(dp) :: energy, trial_energy, energy_gain
      real(dp) :: noise    !! See `energy_noise`
      real(dp) :: ci_residual   !! Residual norm the last CI was asked for
      real(dp) :: hybrids_off   !! What the lone pairs lack of being natural, radians
      integer :: cycles, iteration, n_ao, n_mo, trial, n_roots, j
      real(dp) :: spin_wanted
      logical :: loud, have_guess, accepted, saddle, averaged, penalise
      logical :: constrained   !! To lone pairs on single atoms
      logical :: natural   !! Those are the fullest natural orbitals there
      logical :: at_rest   !! Nothing is left to do but to try the hybrids
      logical :: trying    !! The hybrids were turned away from `rest`
      integer :: verdict   !! What became of them, from `end_of_trial`
      type(resting_point_t) :: rest
      real(dp) :: moved    !! How far the hybrids are from `rest`, radians
      real(dp) :: nudged   !! Largest angle the hybrids are tried with
      real(dp) :: slack    !! See `LESS_SLACK`
      real(dp) :: last_off   !! `hybrids_off` when the hybrids were turned last
      real(dp) :: gap      !! As `asked_turn` gives it
      logical :: flat   !! See `FLAT_CURVATURE`
      logical :: both_ways   !! The step is along a mode that has no gradient
      logical :: curvature_known   !! Whether `lowest` can say this is a minimum
      logical :: other_spin_below
         !! The CI or its response has needed the penalty on other spins

      integer, parameter :: MAX_BACKTRACKS = 12

      if (error%has_error()) return

      n_roots = 1
      if (present(n_states)) n_roots = n_states
      averaged = n_roots > 1
      if (averaged) then
         if (.not. present(weights)) then
            call error%set(ERROR_VALIDATION, "mcscf: n_states > 1 needs weights")
            return
         end if
         if (size(weights) /= n_roots) then
            call error%set(ERROR_VALIDATION, "mcscf: "//to_char(size(weights))// &
                           " weights for "//to_char(n_roots)//" states")
            return
         end if
         if (present(subspaces)) then
            call error%set(ERROR_VALIDATION, "mcscf: state averaging over an "// &
                           "occupation-restricted (ORMAS) space is not implemented")
            return
         end if
      end if

      frozen = 0
      if (present(n_frozen)) frozen = n_frozen
      if (frozen < 0 .or. frozen > n_inactive) then
         call error%set(ERROR_VALIDATION, "mcscf: "//to_char(frozen)//" frozen orbitals of "// &
                        to_char(n_inactive)//" inactive ones")
         return
      end if

      cycles = 50
      if (present(max_iterations)) cycles = max_iterations
      ! `keywords.mcscf.max_macro_iter` reaches here unchecked -- the schema
      ! allow-lists the key without a range -- and a zero skips the macro loop
      ! entirely, leaving `largest` undefined and `dm1`/`dm2` unallocated for
      ! the assembly below to read. Refusing beats reporting a gradient norm
      ! that was never computed.
      if (cycles < 1) then
         call error%set(ERROR_VALIDATION, "mcscf: max_macro_iter must be at least 1; "// &
                        "a run with no macro-iterations has no orbitals to report")
         return
      end if
      tol = 1.0e-6_dp
      if (present(gradient_tol)) tol = gradient_tol
      loud = .false.
      if (present(verbose)) loud = verbose

      n_ao = size(orbitals, 1)
      n_mo = size(orbitals, 2)
      allocate (current(n_ao, n_mo), updated(n_ao, n_mo), step_matrix(n_mo, n_mo))
      current = orbitals
      constrained = present(partition)
      if (constrained) then
         if (.not. present(subspaces)) then
            call error%set(ERROR_VALIDATION, "mcscf: lone pairs can be held to their atoms "// &
                           "only where a subspace sets them apart")
         else if (size(subspaces) /= 2 .or. subspaces(size(subspaces)) /= &
                  partition%n_lone + 1) then
            call error%set(ERROR_VALIDATION, "mcscf: the lone pairs held to their atoms are "// &
                           "not the first of two subspaces")
         end if
         call partition%seat(current, error)
      end if
      if (error%has_error()) return

      restricted = present(subspaces)
      if (restricted) then
         call build_ormas_space(subspaces, n_active, n_alpha, n_beta, min_electrons, &
                                max_electrons, space, error)
         if (error%has_error()) return
      end if

      ! The complete space's strings, which a restricted CI has its own tables
      ! instead of.
      if (.not. restricted) then
         call build_link_table(n_active, n_alpha, alpha, error)
         call build_link_table(n_active, n_beta, beta, error)
         if (error%has_error()) return
      end if

      ! Which rotations are real parameters does not change as the orbitals
      ! move, so the list is built once.
      if (restricted) then
         held = [(-1, j=1, space%n_subspaces)]
         where (space%min_electrons == 2*space%n_orbitals) held = 2
         where (space%max_electrons == 0) held = 0
         call rotation_parameters(n_mo, n_inactive, n_active, rows, cols, subspaces, held, &
                                  n_frozen=frozen)
      else
         call rotation_parameters(n_mo, n_inactive, n_active, rows, cols, n_frozen=frozen)
      end if

      iterative = size(rows) > ITERATIVE_HESSIAN_ABOVE
      if (present(iterative_hessian)) iterative = iterative_hessian
      ! Where a window lets electrons change subspace, the excitations it allows
      ! do nearly what rotating the subspaces into one another does. The energy
      ! with its CI solved again has another curvature along those rotations than
      ! the one at fixed CI, down to the sign, and a Newton step without the
      ! response creeps along them for thousands of iterations.
      coupled = .false.
      if (restricted) coupled = any(space%min_electrons < space%max_electrons)
      ! Lone pairs on their atoms leave no rotation within the active space to
      ! the energy, and in a minimal basis with its core held there is no other.
      steps = coupled .and. size(rows) > 0
      if (steps .and. constrained) steps = partition%n_parameters(rows, cols) > 0
      at_rest_held = 0
      if (constrained) then
         if (partition%natural_hybrids .and. partition%n_choices() > 0) then
            at_rest_held = HELD_AT_REST
         end if
      end if
      ! Before the first vector, and in force for every CI solve below, which
      ! are not to plan again out of what this run has left free. With no
      ! rotation to make there is no step, and the run is a series of CI solves.
      call drop_ormas_plan()
      apart = .false.
      if (restricted) then
         if (steps .and. constrained .and. present(coupled_steps)) apart = .not. coupled_steps
         why = "keywords.mcscf.ormas.coupled_steps is false"
         if (steps .and. .not. apart) then
            call plan_ormas_memory(space, .true., memory, error, beside=at_rest_held)
            if (error%has_error() .and. constrained) then
               why = "coupled steps need "//gigabytes(memory%least)//" of the "// &
                     gigabytes(memory%budget)//" there are"
               call error%clear()
               apart = .true.
            end if
         end if
         if (apart .or. .not. steps) then
            accepted_held = 0
            if (apart .or. .not. coupled) accepted_held = HELD_BY_STEPS
            call plan_ormas_memory(space, .false., memory, error, &
                                   beside=at_rest_held + accepted_held)
         end if
         if (error%has_error()) return
         call keep_ormas_plan(memory)
         if (apart) then
            coupled = .false.
            steps = .false.
         end if
         ! Between two solves, when their vectors are gone, but each thread has
         ! buffers that can be more: 1.36 GB in 6-311++G(3df,3pd) for C2F4.
         if (steps .or. constrained) then
            threads = min(omp_get_max_threads(), (size(rows) + COLUMN_BLOCK - 1)/COLUMN_BLOCK)
            buffer = hessian_buffer_bytes(n_mo, n_inactive, n_active)
            held_then = at_rest_held + merge(AT_THE_HESSIAN, AT_THE_HESSIAN_APART, steps)
            left = memory%budget - real(held_then, dp)*memory%vector
            hessian_operator%most_threads = threads_that_fit(threads, buffer, left)
            result%hessian_threads = hessian_operator%most_threads
            if (hessian_operator%most_threads < threads) then
               call logger%info("  the orbital Hessian is built on "// &
                                to_char(hessian_operator%most_threads)//" of "// &
                                to_char(threads)//" threads: each needs "//gigabytes(buffer)// &
                                " for it beside "//to_char(held_then)//" CI vectors")
            end if
            if (left < buffer) then
               call logger%warning("  even one thread's share of the orbital Hessian, "// &
                                   gigabytes(buffer)//", does not fit in the "// &
                                   gigabytes(memory%budget)//" there are by "//memory%source)
            end if
         end if
      end if
      if (coupled .or. apart) then
         iterative = coupled
         if (steps) allocate (hessian_operator%response)
         ! A search for the softest modes adds fixed directions to them, which
         ! are other directions in orbitals of the other sign.
         associate (moving => current(:, frozen + 1:))
            call settle_vectors(moving, [(real(j, dp), j=1, size(moving, 2))], 0.0_dp)
         end associate
      end if
      if (constrained .and. .not. coupled) iterative = .false.
      if (iterative .or. constrained) then
         hessian_operator%n_inactive = n_inactive
         hessian_operator%n_active = n_active
         hessian_operator%rows = rows
         hessian_operator%cols = cols
      end if

      result%apart = apart
      result%lone_pairs_held = constrained
      if (loud) then
         call logger%info("")
         if (restricted) then
            call logger%info("  occupation-restricted active space SCF")
            call memory%report(space)
         else if (averaged) then
            call logger%info("  state-averaged complete active space SCF, "// &
                             to_char(n_roots)//" states")
         else
            call logger%info("  complete active space SCF")
         end if
         if (apart) then
            call logger%info("    the orbitals are stepped at a fixed CI vector and not together "// &
                             "with it: "//why)
            call logger%info("    That takes more iterations to the same place, whose "// &
                             "curvature is found by")
            call logger%info("    differences of the gradient, with the CI solved again")
         end if
         if (frozen > 0) then
            call logger%info("    frozen core: the lowest "//to_char(frozen)//" of "// &
                             to_char(n_inactive)//" inactive orbitals stay as the "// &
                             "reference SCF made them")
         end if
         if (constrained) then
            call logger%info("    lone pairs held to single atoms: each is made of its "// &
                             "atom's quasi-atomic orbitals,")
            if (partition%natural_hybrids) then
               call logger%info("    and an atom's are the fullest natural orbitals of its "// &
                                "density")
            else
               call logger%info("    and which of them the energy decides, no lone pair "// &
                                "having a hole")
            end if
         end if
         call logger%info("    iter            energy          change      max gradient"// &
                          "       trust    curvature")
      end if

      have_guess = .false.
      penalise = .false.
      other_spin_below = .false.
      trust = MAX_ROTATION
      hybrids_off = 0.0_dp
      gap = huge(1.0_dp)
      nudged = NUDGE
      slack = 1.0_dp
      last_off = huge(1.0_dp)
      trying = .false.
      natural = .false.
      if (constrained) natural = partition%natural_hybrids

      ! Every macro-iteration's MO blocks and every CASCI read the same AO
      ! integrals, which the MO transform needs in memory anyway: build once.
      call mol%eris_packed(eri_packed)

      ! The starting point, so the first step has something to improve on.
      if (restricted) then
         call solve_ci(mol, current, n_inactive, n_active, n_alpha, n_beta, alpha, beta, &
                       guess, have_guess, penalise, ci, error, subspaces, min_electrons, &
                       max_electrons, flat_guess, eri_packed=eri_packed)
      else
         call solve_ci(mol, current, n_inactive, n_active, n_alpha, n_beta, alpha, beta, &
                       guess, have_guess, penalise, ci, error, n_roots=n_roots, &
                       eri_packed=eri_packed)
      end if
      if (error%has_error()) return
      ci_products = ci%sigma_products
      density_builds = 0
      ci_residual = CI_TOLERANCE
      energy = ci%energy
      if (averaged) energy = weighted_sum(ci%energies, weights)
      previous = energy

      do iteration = 1, cycles
         result%iterations = iteration
         ! Not while hybrids are tried: those orbitals were turned away from the
         ! ones the file holds, which are what the run will hand out.
         if (present(checkpoint) .and. .not. trying) then
            call keep_orbitals()
         end if

         ! One AO integral pass per macro-iteration: the generalised Fock
         ! matrix and the Hessian are both read out of these blocks.
         call mo_integral_blocks(mol, current, n_inactive + n_active, a_mo, b_mo, eri_packed)
         do
            if (allocated(dm1)) deallocate (dm1)
            if (allocated(dm2)) deallocate (dm2)
            if (restricted) then
               call move_alloc(ci%dm1, dm1)
               call move_alloc(ci%dm2, dm2)
            else if (averaged) then
               call sa_density_matrices(ci%vectors, weights, alpha, beta, dm1, dm2, error)
            else
               call active_space_rdms(ci%ci_vector, alpha, beta, dm1, dm2, error)
            end if
            if (error%has_error()) return
            call fock_from_blocks(mol, current, n_inactive, n_active, dm1, dm2, a_mo, b_mo, &
                                  fock)
            if (allocated(gradient)) deallocate (gradient)
            if (restricted) then
               call orbital_gradient(fock, n_inactive, n_active, gradient, subspaces)
            else
               call orbital_gradient(fock, n_inactive, n_active, gradient)
            end if
            gradient(1:frozen, :) = 0.0_dp
            gradient(:, 1:frozen) = 0.0_dp
            largest = maxval(abs(gradient))
            if (constrained) then
               if (natural) then
                  call partition%asked_turn(dm1, hybrid_turn, hybrids_off, gap, error)
               end if
               call partition%linearise(current, rows, cols, gradient, error)
               if (error%has_error()) return
               hessian_operator%tangent = partition%tangent
               hessian_operator%bend = partition%bend
               hessian_operator%free = partition%free
               slope = hessian_operator%gradient_along([(gradient(rows(j), cols(j)), &
                                                         j=1, size(rows))])
               largest = max(0.0_dp, maxval(abs(slope)))
            end if

            ! What converges is the gradient of a CI solved all the way.
            if (largest >= tol .or. ci_residual <= CI_TOLERANCE) exit
            if (hybrids_off >= max(tol, HYBRIDS_OVER_CI*ci_residual/slack)) exit
            ci_residual = CI_TOLERANCE
            call solve_ci(mol, current, n_inactive, n_active, n_alpha, n_beta, alpha, beta, &
                          guess, have_guess, penalise, ci, error, subspaces, min_electrons, &
                          max_electrons, flat_guess, eri_packed=eri_packed)
            if (error%has_error()) return
            ci_products = ci_products + ci%sigma_products
            energy = ci%energy
         end do

         if (allocated(taken)) then
            call lowering%remember(taken, expected - (slope - slope_before), taken_longest)
            deallocate (taken)
         end if

         ! The hybrids follow the density, by a rule of their own that may raise
         ! the energy, so between steps of it and not as part of one.
         if (natural) then
            if (trying .and. largest <= max(tol, GRADIENT_SHARE_OF_HYBRIDS*slack*hybrids_off)) then
               moved = norm2(partition%shadow(current) - partition%shadow(rest%orbitals))/ &
                       sqrt(2.0_dp)
               verdict = end_of_trial(hybrids_off, moved, energy - rest%energy, nudged)
               if (verdict == CAME_HOME .or. verdict == TURNED_ABOUT) then
                  line = "    and they came back"
                  if (verdict == TURNED_ABOUT) line = trim(line)//", up to a rotation"
                  if (loud) call logger%info(trim(line))
                  trying = .false.
                  result%converged = .true.
                  exit
               end if
               if (verdict == STAYED_THERE .or. verdict == LEFT_FOR_GOOD) then
                  line = "    and they went on: that was no place to rest"
                  if (verdict == STAYED_THERE) then
                     line = "    and they stayed where turned: that is no place to rest"
                  end if
                  if (loud) call logger%info(trim(line))
                  if (verdict == STAYED_THERE) then
                     nudged = min(MOST_NUDGED, 5.0_dp*nudged)
                  else
                     slack = 1.0_dp
                  end if
                  trying = .false.
                  call rest%destroy()
               end if
            end if
            if ((trying .or. hybrids_off >= tol) .and. &
                largest <= max(tol, GRADIENT_SHARE_OF_HYBRIDS*slack*hybrids_off)) then
               deallocate (a_mo, b_mo)
               call partition%turn_hybrids(current, hybrid_turn, error)
               if (hybrids_off > 0.5_dp*last_off .and. &
                   (slack > LESS_SLACK .or. .not. partition%leaving)) then
                  slack = max(LEAST_SLACK, LESS_SLACK*slack)
               end if
               last_off = hybrids_off
               if (error%has_error()) return
               ci_residual = max(CI_TOLERANCE, min(LOOSEST_CI, CI_SHARE_OF_GRADIENT*slack* &
                                                   hybrids_off))
               call solve_ci(mol, current, n_inactive, n_active, n_alpha, n_beta, alpha, beta, &
                             guess, have_guess, penalise, ci, error, subspaces, min_electrons, &
                             max_electrons, flat_guess, eri_packed=eri_packed, &
                             tolerance=ci_residual)
               if (error%has_error()) return
               ci_products = ci_products + ci%sigma_products
               energy = ci%energy
               if (loud) then
                  write (line, "(a,i4,f20.12,2es16.4,a,es9.2)") "    ", iteration, &
                     energy, energy - previous, largest, "   lone pairs turned, off by", hybrids_off
                  call logger%info(trim(line))
               end if
               previous = energy
               cycle
            end if
         end if

         ! Built before the convergence test rather than after it, because the
         ! test needs the smallest eigenvalue: a zero gradient at a saddle is
         ! still a zero gradient.
         if (allocated(hessian)) deallocate (hessian)
         if (allocated(kappa)) deallocate (kappa)
         curvature_known = .true.
         if (iterative .or. constrained) then
            hessian_operator%a_block => a_mo
            hessian_operator%b_block => b_mo
            hessian_operator%fock = fock
            hessian_operator%dm1 = dm1
            hessian_operator%dm2 = dm2
            if (steps) then
               other_spin_below = other_spin_below .or. penalise
               associate (first => n_inactive + 1, last => n_inactive + n_active)
                  call hessian_operator%response%prepare(space, fock%inactive(first:last, first:last), &
                                                         a_mo(first:last, first:last, &
                                                              first:last, first:last), &
                                                         ci%ci_flat, dm1, error, &
                                                         spin_penalty=other_spin_below)
               end associate
            end if
            if (coupled .and. .not. steps) then
               ! Nothing for the energy to be stationary or curved in, so
               ! nothing is made of the CI vector to judge it by.
               allocate (kappa(n_mo, n_mo), source=0.0_dp)
               lowest = 0.0_dp
               predicted = 0.0_dp
            else if (coupled .and. largest < tol) then
               if (allocated(step%model%modes)) then
                  soft_modes = step%model%modes(:, 1:min(hessian_operator%n_parameters(), 3))
               end if
               call step%destroy()
               call softest_rotation(hessian_operator, MAX_ROTATION, kappa, softest, error, &
                                     ci_change=ci_change, start=soft_modes)
               lowest = softest%lowest
               predicted = softest%predicted
               curvature_known = softest%settled
            else if (coupled) then
               call coupled_rotation(hessian_operator, gradient, trust, &
                                     merge(EXPLORE_FIRST, EXPLORE_LATER, iteration == 1), &
                                     step, kappa, error)
               lowest = step%lowest
               predicted = step%predicted
               if (allocated(step%ci_change)) call move_alloc(step%ci_change, ci_change)
               if (constrained .and. .not. error%has_error()) then
                  call follow_with_ci(partition, hessian_operator%response, step%rotation, ci_change)
               end if
            else if (constrained) then
               call hessian_operator%at_fixed_ci(hessian)
               if (.not. apart .or. largest >= tol) then
                  fixed = hessian
                  if (apart) call lowering%lower(hessian, error)
                  ! What the steps say of a negative curvature is a guess and not
                  ! followed out of its way. The search at the end is for that.
                  call level_shifted_step(hessian, slope, merge(0.0_dp, MAX_ROTATION, lowering%n > 0), &
                                          flat_step, lowest, predicted, error)
                  if (error%has_error()) return
                  kappa = hessian_operator%kappa_of(flat_step)
               end if
            else
               call iterative_newton_step(hessian_operator, gradient, MAX_ROTATION, kappa, &
                                          lowest, predicted, hessian_products, error)
            end if
            if (steps) then
               other_spin_below = hessian_operator%response%penalised
               ci_products = ci_products + hessian_operator%response%products
               density_builds = density_builds + hessian_operator%response%density_builds
            end if
            nullify (hessian_operator%a_block, hessian_operator%b_block)
            deallocate (a_mo, b_mo)
            if (apart .and. largest < tol) call look_for_a_way_down()
         else
            call orbital_hessian_from_blocks(a_mo, b_mo, orbital_counts_t(n_inactive, n_active), &
                                             dm1, dm2, fock, rows, cols, hessian)
            deallocate (a_mo, b_mo)
            call newton_step(hessian, gradient, rows, cols, MAX_ROTATION, kappa, &
                             lowest, predicted, error)
         end if
         if (error%has_error()) return

         if (loud) then
            write (line, "(a,i4,f20.12,2es16.4,2es12.2)") "    ", iteration, &
               energy, energy - previous, largest, trust, lowest
            call logger%info(trim(line))
            if (coupled) then
               write (line, "(a,i0,a,i0,a)") "           ", ci_products, " CI products and ", &
                  density_builds, " transition densities so far"
               call logger%verbose(trim(line))
            else if (apart) then
               write (line, "(a,i0,a)") "           ", ci_products, " CI products so far"
               call logger%verbose(trim(line))
            end if
         end if
         previous = energy

         result%lowest_curvature = lowest
         ! TODO(mqc): over a complete space, or with fixed windows, this is the
         ! orbitals' curvature at a fixed CI vector. The coupling to the CI only
         ! lowers it, so a saddle whose way down turns both passes for a
         ! minimum. C2 at 8 bohr converges on one.
         saddle = lowest < SADDLE_CURVATURE
         flat = .false.
         at_rest = .false.
         if (largest < tol) then
            flat = (coupled .or. apart) .and. curvature_known .and. .not. saddle .and. &
                   lowest < FLAT_CURVATURE
            if (.not. saddle .and. .not. flat) then
               ! Without the lowest curvature this is a stationary point of
               ! unknown kind, and no step is better than another: say so and
               ! hand back what there is.
               result%curvature_unknown = .not. curvature_known
               if (result%curvature_unknown) exit
               at_rest = .true.
            end if
            ! Leaving a saddle is a fresh direction, so it gets a fresh trust
            ! radius: the old one records how the previous direction behaved and
            ! is usually small by the time a run has settled.
            trust = MAX_ROTATION
            if (saddle) result%saddles = result%saddles + 1
            if (at_rest) then
               continue
            else if (loud .and. saddle) then
               call logger%info("    the gradient has vanished at a saddle "// &
                                "point; following the negative curvature out")
            else if (loud) then
               call logger%info("    the gradient has vanished on a flat mode; looking "// &
                                "for lower energies along it")
            end if
         end if

         ! The trust region is what makes this converge rather than oscillate:
         ! an exact Hessian still describes the surface only near the point it
         ! was built at, and early steps are not near it. It is also what picks
         ! the sign of a saddle escape, where the second-order model is
         ! indifferent between the two directions.
         accepted = .false.
         noise = energy_noise(energy)
         if (constrained) noise = energy_noise(energy, held_slope(partition, rows, cols, gradient))
         result%energy_known_to = noise

         ! ---- take it, backtracking until it descends ----------------------
         both_ways = (coupled .or. apart) .and. largest < tol
         do trial = 1, merge(2, 1, both_ways)*MAX_BACKTRACKS
            if (accepted .or. at_rest) exit
            scaling = maxval(abs(kappa))
            if (scaling > trust) then
               step_matrix = kappa*(trust/scaling)
            else
               step_matrix = kappa
            end if

            if (allocated(rotation)) deallocate (rotation)
            call rotation_matrix(step_matrix, rotation)
            call pic_gemm(current, rotation, updated)
            if (constrained) call partition%keep(updated, error)
            if (error%has_error()) return
            if (coupled) then
               ! From where the step says the vector goes, and no further than
               ! the step can use.
               flat_guess(:, 1) = hessian_operator%response%moved_state( &
                                  ci_change, min(1.0_dp, trust/max(scaling, tiny(1.0_dp))))
            end if
            if (coupled .or. apart) then
               ci_residual = min(LOOSEST_CI, CI_SHARE_OF_STEP*sqrt(max(predicted, 0.0_dp)))
               if (largest >= tol) ci_residual = min(ci_residual, CI_SHARE_OF_GRADIENT*largest)
               ci_residual = max(CI_TOLERANCE, ci_residual)
            end if

            if (restricted) then
               call solve_ci(mol, updated, n_inactive, n_active, n_alpha, n_beta, &
                             alpha, beta, guess, have_guess, penalise, trial_ci, error, &
                             subspaces, min_electrons, max_electrons, flat_guess, &
                             eri_packed=eri_packed, tolerance=ci_residual)
               ci_products = ci_products + trial_ci%sigma_products
            else
               call solve_ci(mol, updated, n_inactive, n_active, n_alpha, n_beta, &
                             alpha, beta, guess, have_guess, penalise, trial_ci, error, &
                             n_roots=n_roots, eri_packed=eri_packed)
            end if
            if (error%has_error()) return
            trial_energy = trial_ci%energy
            if (averaged) trial_energy = weighted_sum(trial_ci%energies, weights)

            accepted = goes_down(energy, trial_energy, predicted, noise)
            ! TODO(mqc): the two exits below judge a fall without `noise`. With lone
            ! pairs held, a step halved until it gains less than that can be taken
            ! or refused by chance, and costs iterations. Not seen to change where
            ! a run ends.
            if (both_ways) accepted = trial_energy < energy
            if (flat) accepted = energy - trial_energy > 0.1_dp*predicted
            if (accepted) then
               current = updated
               ci = trial_ci
               if (apart .and. largest >= tol) then
                  taken_longest = min(scaling, trust)
                  taken = min(1.0_dp, trust/max(scaling, tiny(1.0_dp)))*flat_step
                  slope_before = slope
                  expected = matmul(fixed, taken)
               end if
               energy_gain = energy - trial_energy
               energy = trial_energy
               if (coupled) then
                  trust = next_trust(trust, scaling, energy_gain, predicted, noise)
               else
                  trust = min(MAX_ROTATION, trust*TRUST_GROWTH)
               end if
               exit
            end if
            if (flat .and. trial == FLAT_TRIALS) exit
            if (both_ways) then
               ! Down to second order either way, and not to third.
               kappa = -kappa
               if (coupled) ci_change = -ci_change
               if (modulo(trial, 2) == 1) cycle
               predicted = 0.25_dp*predicted
            end if
            if (apart .and. .not. both_ways) then
               if (lowering%n > 0) then
                  ! First without what earlier steps have said.
                  call lowering%step_anew(fixed, slope, MAX_ROTATION, flat_step, lowest, &
                                          predicted, error)
                  if (error%has_error()) return
                  kappa = hessian_operator%kappa_of(flat_step)
                  cycle
               end if
               trust = min(trust, scaling)
            end if
            trust = 0.5_dp*trust
            if (coupled .and. allocated(step%model%modes)) then
               ! The step for the smaller region, on the model there is.
               trust = 0.5_dp*min(2.0_dp*trust, scaling)
               call step%restrict(trust)
               kappa = hessian_operator%kappa_of(step%rotation)
               predicted = step%predicted
               ci_change = 0.0_dp
            end if
            if (trust < MIN_ROTATION) exit
         end do

         if (flat .and. .not. accepted) at_rest = .true.
         if (at_rest) then
            if (gap < LEAST_GAP) then
               call error%set(ERROR_VALIDATION, "mcscf: an atom's density does not tell its "// &
                              "lone pairs from its bonding orbitals: two of them hold the "// &
                              "same number of electrons, so that no choice of them is its own")
               return
            end if
            ! Not one expression: without a partition there is none to ask.
            result%converged = .not. natural
            if (natural) result%converged = partition%n_choices() == 0
            if (result%converged) exit
            ! The curvature is of the energy and leaves out the turns the energy
            ! does not decide. Hybrids can ask for nothing and be where the rule
            ! leads away from, by symmetry most often: a pi orbital for the
            ! bonding one of a stretched F2's one atom. So turn them a little,
            ! and see whether what they ask for then dies out or grows.
            call move_alloc(dm1, rest%dm1)
            call move_alloc(dm2, rest%dm2)
            call move_alloc(gradient, rest%gradient)
            call move_state(ci, rest%ci)
            rest%fock = fock
            rest%orbitals = current
            rest%energy = energy
            rest%largest = largest
            rest%lowest = lowest
            rest%hybrids_off = hybrids_off
            trying = .true.
            slack = min(slack, LESS_SLACK)
            last_off = huge(1.0_dp)
            ! TODO(mqc): the way back from a fixed point the nudge shows to be a
            ! false one is slow, and its length turns on the last digits.
            ! Stretched F2 at 2.55 A took 61 to 128 macro-iterations over lengths
            ! 1e-7 A apart, its energy rising and falling on the way. Such a run
            ! can need more than the 100 a deck has by default, and says so.
            call partition%nudge_hybrids(current, rest%dm1, nudged, error)
            if (error%has_error()) return
            ci_residual = LOOSEST_CI*LESS_SLACK
            call solve_ci(mol, current, n_inactive, n_active, n_alpha, n_beta, alpha, beta, &
                          guess, have_guess, penalise, ci, error, subspaces, min_electrons, &
                          max_electrons, flat_guess, eri_packed=eri_packed, &
                          tolerance=ci_residual)
            if (error%has_error()) return
            ci_products = ci_products + ci%sigma_products
            energy = ci%energy
            if (loud) then
               write (line, "(a,i4,f20.12,a)") "    ", iteration, energy, &
                  "   lone pairs turned a little, to see whether they come back"
               call logger%info(trim(line))
            end if
            previous = energy
            cycle
         end if
         if (.not. accepted) then
            result%stalled = .true.
            call logger%warning("    no step downhill was found; stopping")
            exit
         end if
      end do

      ! What is handed out is the state that was tried and not where the trial
      ! ended.
      if (allocated(rest%orbitals)) then
         result%hybrids_untried = trying
         call move_state(rest%ci, ci)
         fock = rest%fock
         call move_alloc(rest%orbitals, current)
         call move_alloc(rest%dm1, dm1)
         call move_alloc(rest%dm2, dm2)
         if (allocated(gradient)) deallocate (gradient)
         call move_alloc(rest%gradient, gradient)
         energy = rest%energy
         largest = rest%largest
         result%lowest_curvature = rest%lowest
         hybrids_off = rest%hybrids_off
         call rest%destroy()
      end if

      ! A CI that stopped short on the way is only a poorer step. The one whose
      ! energy and densities are handed out has to have converged.
      if (result%converged .and. .not. ci%converged) then
         call error%set(ERROR_VALIDATION, "the orbitals of the active space SCF converged "// &
                        "and its CI did not, in "//to_char(ci%iterations)//" iterations, so "// &
                        "the energy is not reported.")
         return
      end if
      if (result%converged .and. restricted) then
         call canonicalize_closed(fock, n_inactive, n_active, frozen, held, subspaces, &
                                  current, error)
         if (error%has_error()) return
      end if

      result%energy = energy
      result%core_energy = ci%core_energy
      result%active_energy = ci%active_energy
      if (averaged) result%active_energy = energy - ci%core_energy
      result%gradient_norm = largest
      result%hybrids_off = hybrids_off
      if (restricted) result%ci_products = ci_products
      ! An error returns without this. It ends the run, and the next one starts
      ! by dropping what this one left.
      call drop_ormas_plan()
      result%n_determinants = ci%n_determinants
      result%orbitals = current
      if (present(checkpoint)) then
         call keep_orbitals()
      end if
      ! Whichever of the two the CI actually produced. A restricted space fills
      ! the flat one and leaves the rectangle unallocated, and copying an
      ! unallocated allocatable is undefined rather than empty.
      if (allocated(ci%ci_vector)) result%ci_vector = ci%ci_vector
      if (allocated(ci%ci_flat)) then
         result%ci_flat = ci%ci_flat
         result%ormas = ci%ormas
      end if
      result%dm1 = dm1
      result%dm2 = dm2
      if (averaged) then
         allocate (result%energies(n_roots), result%spins(n_roots))
         result%energies = ci%energies(1:n_roots)
         result%ci_vectors = ci%vectors(:, :, 1:n_roots)
         do j = 1, n_roots
            result%spins(j) = spin_squared(n_active, n_alpha, n_beta, ci%vectors(:, :, j), &
                                           error)
            if (error%has_error()) return
         end do
      end if

      if (.not. averaged) result%spin_square = ci%spin_square

      if (loud) then
         if (result%converged) then
            write (line, "(a,f22.12)") "    converged energy        ", result%energy
         else
            write (line, "(a,f22.12)") "    energy, NOT converged   ", result%energy
         end if
         call logger%info(trim(line))
         if (constrained) then
            write (line, "(a,es10.2,a)") "    lone pairs held: the energy still changes by up "// &
               "to", excluded_gradient(partition, rows, cols, gradient), " hartree per radian"
            call logger%info(trim(line))
            call logger%info("    as one turns into a bonding orbital. Gradient, curvature and "// &
                             "convergence are of the")
            call logger%info("    other rotations: this is not a minimum of the active "// &
                             "space's energy")
         end if
         if (coupled) then
            write (line, "(a,i0,a,i0,a)") "    spent                     ", ci_products, &
               " products of the CI Hamiltonian, ", density_builds, " transition densities"
            call logger%info(trim(line))
         else if (apart) then
            write (line, "(a,i0,a,i0,a)") "    spent                     ", ci_products, &
               " products of the CI Hamiltonian, ", relaxed%ci_products, " of them on the curvature"
            call logger%info(trim(line))
         end if
         if (.not. averaged) then
            call report_spin_square(result%spin_square)
            if (penalise) call logger%info("    the CI was solved with a penalty on spin: "// &
                                           "without one its root had another")
         end if
         if (averaged) then
            do j = 1, n_roots
               write (line, "(a,i0,a,f20.12,a,f8.4)") "      state ", j, "  E = ", &
                  result%energies(j), "   <S^2> = ", result%spins(j)
               call logger%info(trim(line))
            end do
         end if
      end if

      ! TODO(mqc): a state average keeps the `n_roots` lowest roots it finds.
      ! Symmetrisation keeps triplets out of an average of singlets and lets
      ! quintets in, and any other `M_S` averages every spin it holds. Said
      ! here; choosing roots by spin would change which states an existing
      ! deck averages.
      if (averaged) then
         spin_wanted = 0.5_dp*real(abs(n_alpha - n_beta), dp)
         spin_wanted = spin_wanted*(spin_wanted + 1.0_dp)
         do j = 1, n_roots
            if (abs(result%spins(j) - spin_wanted) <= SPIN_TOL) cycle
            write (line, "(a,i0,a,f8.4,a,f8.4)") "    state ", j, &
               " of the average has <S^2> = ", result%spins(j), " and not ", spin_wanted
            call logger%warning(trim(line))
         end do
      end if

      ! Outside the `loud` block on purpose: a warning says the answer may be
      ! wrong, and that is not a thing a verbosity choice should be able to
      ! withhold. It was inside, so an MCSCF that never reached its gradient
      ! threshold said so only when someone had already asked for detail.
      if (.not. result%converged) call logger%warning("    "//casscf_shortfall(result, tol))

      call alpha%destroy()
      call beta%destroy()
      call relaxed%destroy()
      call curvature%destroy()
      call lowering%destroy()
      call step%destroy()

   contains

      subroutine look_for_a_way_down()
         !! The softest rotation with the CI solved again, for a run whose steps
         !! are taken at a fixed CI vector: `kappa`, `lowest`, `predicted` and
         !! `curvature_known` from `hessian`, the one at that vector
         integer :: before

         relaxed%mol => mol
         relaxed%orbitals => current
         relaxed%eri_packed => eri_packed
         relaxed%state => ci%ci_flat
         relaxed%there => hessian_operator
         relaxed%partition = partition
         relaxed%n_inactive = n_inactive
         relaxed%n_active = n_active
         relaxed%n_alpha = n_alpha
         relaxed%n_beta = n_beta
         relaxed%n_frozen = frozen
         relaxed%subspaces = subspaces
         relaxed%min_electrons = min_electrons
         relaxed%max_electrons = max_electrons
         relaxed%penalise = penalise
         before = relaxed%ci_products
         ! The solves' vector is the run's own, and what the last trial left
         ! behind goes, so that no more is held than beside any other solve.
         call move_alloc(flat_guess, relaxed%guess)
         if (allocated(trial_ci%ci_flat)) deallocate (trial_ci%ci_flat)

         relaxed%slope = slope
         call softest_by_turns(relaxed, hessian, curvature, curvature_known, error)

         call move_alloc(relaxed%guess, flat_guess)
         penalise = relaxed%penalise
         ci_products = ci_products + relaxed%ci_products - before
         if (error%has_error()) return
         call tall_store(ci%ci_flat, flat_guess(:, 1))
         lowest = curvature%lowest
         associate (mode => curvature%mode)
            if (sum(mode*[(real(j, dp), j=1, size(mode))]) < 0.0_dp) mode = -mode
            kappa = hessian_operator%kappa_of(mode)
            scaling = MAX_ROTATION/max(maxval(abs(kappa)), tiny(1.0_dp))
            kappa = scaling*kappa
            predicted = -0.5_dp*lowest*scaling**2*dot_product(mode, mode)
         end associate
      end subroutine look_for_a_way_down

      subroutine keep_orbitals()
         !! Write the orbitals to `checkpoint`, with how they are divided
         logical :: written
         integer, allocatable :: division(:, :)   !! Unallocated is an absent argument

         if (restricted) then
            division = reshape([(subspaces(j), min_electrons(j), max_electrons(j), &
                                 j=1, size(subspaces))], [3, size(subspaces)])
         end if
         call write_orbital_file(checkpoint, current, [n_inactive, n_active, n_alpha, n_beta], &
                                 result%iterations, energy, written, division, &
                                 atomic=constrained)
         if (written) result%checkpoints = result%checkpoints + 1
      end subroutine keep_orbitals

   end subroutine run_czt_casscf

   subroutine resting_point_destroy(this)
      !! Give back what a tried state took
      class(resting_point_t), intent(inout) :: this

      type(casci_result_t) :: no_ci
      type(mcscf_fock_t) :: no_fock

      this%ci = no_ci
      this%fock = no_fock
      if (allocated(this%orbitals)) deallocate (this%orbitals)
      if (allocated(this%dm1)) deallocate (this%dm1)
      if (allocated(this%dm2)) deallocate (this%dm2)
      if (allocated(this%gradient)) deallocate (this%gradient)
   end subroutine resting_point_destroy

   subroutine move_state(from, to)
      !! A CI in another variable, its vector moved and not copied
      type(casci_result_t), intent(inout) :: from
      type(casci_result_t), intent(inout) :: to

      real(dp), allocatable :: vector(:)

      call move_alloc(from%ci_flat, vector)
      to = from
      call move_alloc(vector, to%ci_flat)
   end subroutine move_state

   subroutine follow_with_ci(partition, response, step, ci_change)
      !! Add to a change of the CI vector what the rotations within subspaces
      !! that go with a step make of it
      type(atomic_partition_t), intent(in) :: partition
      type(ormas_response_t), intent(in) :: response
      real(dp), intent(in) :: step(:)
      real(dp), intent(inout) :: ci_change(:)

      real(dp), allocatable :: kappa(:, :), image(:)
      integer :: k

      allocate (kappa(partition%n_active, partition%n_active), source=0.0_dp)
      allocate (image(size(ci_change, kind=int64)))
      do k = 1, size(step)
         kappa = kappa + step(k)*partition%follow(:, :, k)
      end do
      call response%rotated_state(kappa, image)
      ci_change = ci_change - image
   end subroutine follow_with_ci

   pure function energy_noise(energy, held) result(noise)
      !! How far a molecule's energy may be from the one its orbitals should have,
      !! in hartree
      ! `ENERGY_RESOLUTION` is about fifteen units in the last place of a small
      ! molecule's, and too few for a large one. Gallium's, near 1900 hartree,
      ! has units ten times as large. C2F4's in cc-pVDZ, -474, refused a step
      ! worth 28 of its units on rounding, and the run stopped at a gradient of
      ! 3e-7.
      real(dp), intent(in) :: energy
      real(dp), intent(in), optional :: held
         !! `held_slope`, where lone pairs are held to their atoms: that they are
         !! is only as good as the angles they are turned there by, which end at
         !! `REFINE_ANGLE_TOL`
      real(dp) :: noise

      noise = max(ENERGY_RESOLUTION, NOISE_UNITS*spacing(energy))
      ! As if every angle were off by all of that, the same way downhill. The most
      ! an energy near convergence was off by is 0.17 of it, FCN with one hole.
      if (present(held)) noise = max(noise, REFINE_ANGLE_TOL*held)
   end function energy_noise

   pure function goes_down(energy, trial, predicted, noise) result(down)
      !! Whether a step is taken: the energy fell, or the step was to gain so
      !! little that noise decides and the energy is the same but for that
      !!
      !! An energy that rose by more than the noise is never taken, however little
      !! the step was to gain.
      real(dp), intent(in) :: energy, trial   !! Before the step and after it
      real(dp), intent(in) :: predicted       !! What it was to gain, positive
      real(dp), intent(in) :: noise           !! As `energy_noise`
      logical :: down

      down = trial < energy .or. (predicted < LOST_IN_NOISE*noise .and. trial - energy <= noise)
   end function goes_down

   pure function next_trust(trust, length, gained, predicted, noise) result(next)
      !! The trust radius after a step that went down, by how well the model
      !! foresaw it
      real(dp), intent(in) :: trust       !! What the step was held to, radians
      real(dp), intent(in) :: length      !! Its largest element
      real(dp), intent(in) :: gained, predicted   !! Hartree, both positive downhill
      real(dp), intent(in) :: noise       !! As `energy_noise`: less says nothing
      real(dp) :: next

      next = trust
      if (predicted < noise .or. gained > 0.75_dp*predicted) then
         next = min(MAX_ROTATION, 2.0_dp*trust)
      else if (gained < 0.25_dp*predicted) then
         next = max(MIN_ROTATION, 0.5_dp*min(trust, length))
      end if
   end function next_trust

   pure function end_of_trial(asked, moved, rise, nudged) result(verdict)
      !! What has become of lone pairs that were turned away from where they
      !! rested, once the other orbitals have followed
      real(dp), intent(in) :: asked    !! Largest angle they ask to be turned by now
      real(dp), intent(in) :: moved    !! How far they are from there, radians
      real(dp), intent(in) :: rise     !! The energy, less the one there
      real(dp), intent(in) :: nudged   !! Largest angle they were turned by
      integer :: verdict

      verdict = STILL_GOING
      if (asked <= SETTLED .and. moved <= CAME_BACK) then
         verdict = CAME_HOME
      else if (asked <= min(SETTLED, STAYED*moved)) then
         ! Some ask for nothing wherever they are turned to. A rotation of the
         ! whole about an axis is of that kind and leaves the energy as it is: F2
         ! at 2.6 Angstrom has its bonding orbitals tilted off the axis, to no
         ! side in particular. Another is a slope, not a place of rest.
         verdict = merge(TURNED_ABOUT, STAYED_THERE, abs(rise) < SAME_ENERGY)
      else if (asked > WENT_AWAY*nudged) then
         verdict = LEFT_FOR_GOOD
      end if
   end function end_of_trial

   function casscf_shortfall(result, gradient_tol) result(reason)
      !! Why an orbital optimisation is not converged, as a sentence for the
      !! user; empty for one that is
      type(casscf_result_t), intent(in) :: result
      real(dp), intent(in) :: gradient_tol   !! What the run was asked for
      character(len=:), allocatable :: reason

      character(len=12) :: reached, asked, curvature
      character(len=24) :: energy

      reason = ""
      if (result%converged) return
      write (reached, "(es12.2)") result%gradient_norm
      write (asked, "(es12.2)") gradient_tol
      write (curvature, "(es12.2)") result%lowest_curvature
      write (energy, "(f24.12)") result%energy

      if (result%hybrids_off >= gradient_tol .and. .not. result%stalled) then
         write (reached, "(es12.2)") result%hybrids_off
         reason = "the lone pairs held to their atoms did not settle in "// &
                  to_char(result%iterations)//" macro-iterations: they stopped "// &
                  trim(adjustl(reached))//" radians from being their atoms' fullest "// &
                  "natural orbitals, short of the "//trim(adjustl(asked))//" asked for. "// &
                  "Raise keywords.mcscf.max_macro_iter, or ask for a looser "// &
                  "keywords.mcscf.orbital_convergence if that does not bring them closer."
         return
      end if
      if (result%hybrids_untried) then
         reason = "the orbitals and the lone pairs held to their atoms are stationary, at "// &
                  "an energy of "//trim(adjustl(energy))//" hartree, but its "// &
                  to_char(result%iterations)//" macro-iterations ended before it was known "// &
                  "whether the lone pairs come back there when they are turned a little. "// &
                  "Raise keywords.mcscf.max_macro_iter."
         return
      end if

      if (result%gradient_norm >= gradient_tol) then
         if (result%stalled .and. result%lone_pairs_held) then
            reason = "the orbital optimisation stopped improving at a gradient of "// &
                     trim(adjustl(reached))//", short of the "//trim(adjustl(asked))// &
                     " asked for, after "//to_char(result%iterations)// &
                     " macro-iterations: no step downhill could be found. "
            if (result%checkpoints > 0) then
               reason = reason//"Run the deck again: it goes on from the orbitals of "// &
                        "keywords.mcscf.checkpoint, with a step of any length allowed. "
            else
               reason = reason//"With keywords.mcscf.checkpoint set, a run of the same deck "// &
                        "goes on from where the last one stopped. "
            end if
            reason = reason//"Do not loosen keywords.mcscf.orbital_convergence for it: a "// &
                     "table is first order in what is left of the gradient."
         else if (result%stalled) then
            reason = "the orbital optimisation stopped improving at a gradient of "// &
                     trim(adjustl(reached))//", short of the "//trim(adjustl(asked))// &
                     " asked for, after "//to_char(result%iterations)// &
                     " macro-iterations. More iterations will not help -- no step "// &
                     "downhill could be found. Ask for a looser "// &
                     "keywords.mcscf.orbital_convergence; on a flat surface the energy "// &
                     "is converged well before the gradient is."
         else
            reason = "the orbital optimisation did not reach an orbital gradient of "// &
                     trim(adjustl(asked))//" in "//to_char(result%iterations)// &
                     " macro-iterations (it stopped at "//trim(adjustl(reached))// &
                     "). Raise keywords.mcscf.max_macro_iter."
         end if
         return
      end if

      reason = "the orbital optimisation reached a gradient of "//trim(adjustl(reached))// &
               ", within the "//trim(adjustl(asked))//" asked for, "
      if (result%curvature_unknown) then
         reason = reason//"but the lowest curvature there could not be established, so "// &
                  "whether the orbitals are at a minimum or at a saddle point is not "// &
                  "known. The last estimate is "//trim(adjustl(curvature))// &
                  " hartree per radian squared, at an energy of "//trim(adjustl(energy))// &
                  " hartree."
      else if (result%stalled) then
         reason = reason//"but at a saddle point (lowest curvature "// &
                  trim(adjustl(curvature))//"), and no step downhill from it could be "// &
                  "found. More iterations will not help."
      else
         reason = reason//"but at a saddle point (lowest curvature "// &
                  trim(adjustl(curvature))//"), and its "//to_char(result%iterations)// &
                  " macro-iterations ended before it had left that for a minimum. Raise "// &
                  "keywords.mcscf.max_macro_iter."
      end if
   end function casscf_shortfall

   subroutine canonicalize_closed(fock, n_inactive, n_active, n_frozen, held, subspaces, &
                                  orbitals, error)
      !! Tell the inactive orbitals from those of the subspaces held full
      !!
      !! The eigenvectors of their Fock matrix are taken: the lowest
      !! `n_inactive` are the inactive ones, as a closed-shell reference has
      !! them. The CI vector and both density matrices are over closed shells
      !! and do not change.
      ! Both are doubly occupied in every determinant, so nothing in the energy
      ! says which is which, and where the optimisation leaves them depends on
      ! the path it took. The Fock matrix makes the choice definite.
      type(mcscf_fock_t), intent(in) :: fock   !! At `orbitals`
      integer, intent(in) :: n_inactive, n_active
      integer, intent(in) :: n_frozen   !! Of the inactive, left as they are
      integer, intent(in) :: held(:), subspaces(:)   !! As `is_redundant`
      real(dp), intent(inout) :: orbitals(:, :)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: block(:, :), values(:), rotated(:, :)
      integer, allocatable :: closed(:)
      integer :: p, info

      closed = pack([(p, p=1, n_inactive + n_active)], &
                    [(p > n_frozen, p=1, n_inactive), &
                     (held(subspace_of(p, subspaces)) == 2, p=1, n_active)])
      if (n_inactive == n_frozen .or. size(closed) == n_inactive - n_frozen) return

      block = fock%general(closed, closed)
      allocate (values(size(closed)))
      call pic_syev(block, values, jobz="V", uplo="U", info=info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "the Fock matrix of the closed orbitals "// &
                        "could not be diagonalized (info = "//to_char(info)//")")
         return
      end if
      allocate (rotated(size(orbitals, 1), size(closed)))
      call pic_gemm(orbitals(:, closed), block, rotated)
      orbitals(:, closed) = rotated
   end subroutine canonicalize_closed

   pure function weighted_sum(energies, weights) result(total)
      !! `sum_J weights(J) * energies(J)`, e.g. `E_SA` from every root's energy
      real(dp), intent(in) :: energies(:), weights(:)
      real(dp) :: total

      integer :: j

      total = 0.0_dp
      do j = 1, size(weights)
         total = total + weights(j)*energies(j)
      end do
   end function weighted_sum

   subroutine sa_density_matrices(vectors, weights, alpha, beta, dm1, dm2, error)
      !! `D_SA = sum_J w_J D_J`, `d_SA = sum_J w_J d_J`, one `active_space_rdms`
      !! call per state
      real(dp), intent(in) :: vectors(:, :, :)  !! (n_alpha_str, n_beta_str, n_states)
      real(dp), intent(in) :: weights(:)
      type(link_table_t), intent(in) :: alpha, beta
      real(dp), allocatable, intent(out) :: dm1(:, :)
      real(dp), allocatable, intent(out) :: dm2(:, :, :, :)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: dm1_j(:, :), dm2_j(:, :, :, :)
      integer :: j, n_states

      if (error%has_error()) return
      n_states = size(weights)
      do j = 1, n_states
         call active_space_rdms(vectors(:, :, j), alpha, beta, dm1_j, dm2_j, error)
         if (error%has_error()) return
         if (j == 1) then
            dm1 = weights(1)*dm1_j
            dm2 = weights(1)*dm2_j
         else
            dm1 = dm1 + weights(j)*dm1_j
            dm2 = dm2 + weights(j)*dm2_j
         end if
      end do
   end subroutine sa_density_matrices

   subroutine natural_orbitals(orbitals, n_inactive, n_active, dm1, natural, &
                               occupations, error)
      !! The orbitals that diagonalise the one-particle density, and their occupations
      !!
      !! An MCSCF wave function has no "occupied orbitals" in the sense a
      !! Hartree-Fock one does: the active orbitals carry fractional occupation
      !! and the optimised orbitals are not ordered by it at all. The natural
      !! orbitals are the closest thing -- the basis in which the density is
      !! diagonal -- and sorting them by occupation is what lets anything
      !! written for a reference determinant be pointed at a correlated one.
      !!
      !! The density is block diagonal (two on the inactive diagonal, the active
      !! block, zero on the virtual), so the inactive and virtual orbitals come
      !! through untouched, first and last. Only the active block is
      !! diagonalised: an active orbital a restricted space holds full is
      !! occupied by two as well, and would come back mixed with the core.
      real(dp), intent(in) :: orbitals(:, :)      !! (n_ao, n_mo)
      integer, intent(in) :: n_inactive, n_active
      real(dp), intent(in) :: dm1(:, :)           !! Active one-particle density
      real(dp), allocatable, intent(out) :: natural(:, :)
      real(dp), allocatable, intent(out) :: occupations(:)
         !! Two on the inactive orbitals, then the active ones descending, so
         !! the leading columns are the most occupied
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: density(:, :), values(:), ordered(:, :), rotated(:, :)
      integer :: n_ao, n_mo, i, info

      if (error%has_error()) return
      n_ao = size(orbitals, 1)
      n_mo = size(orbitals, 2)

      allocate (natural(n_ao, n_mo), occupations(n_mo))
      natural = orbitals
      occupations = 0.0_dp
      occupations(1:n_inactive) = 2.0_dp
      if (n_active == 0) return

      allocate (values(n_active))
      density = dm1
      call pic_syev(density, values, jobz="V", uplo="U", info=info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "the one-particle density could not be "// &
                        "diagonalized (info = "//to_char(info)//")")
         return
      end if

      ! `pic_syev` returns ascending; occupations want the opposite.
      allocate (ordered(n_active, n_active), rotated(n_ao, n_active))
      do i = 1, n_active
         occupations(n_inactive + i) = values(n_active - i + 1)
         ordered(:, i) = density(:, n_active - i + 1)
      end do
      call pic_gemm(orbitals(:, n_inactive + 1:n_inactive + n_active), ordered, rotated)
      natural(:, n_inactive + 1:n_inactive + n_active) = rotated

      deallocate (density, values, ordered, rotated)
   end subroutine natural_orbitals

   subroutine solve_ci(mol, orbitals, n_inactive, n_active, n_alpha, n_beta, &
                       alpha, beta, guess, have_guess, penalise, ci, error, &
                       subspaces, min_electrons, max_electrons, flat_guess, n_roots, &
                       eri_packed, tolerance)
      !! One CASCI, started from the previous vector when there is one
      !!
      !! After the first couple of macro-iterations the orbitals barely move, so
      !! the previous CI vector is very nearly the answer and the Davidson
      !! converges in a handful of products. A trust-region backtrack re-solves
      !! the CI at a rejected geometry, so a cheap re-solve is what makes
      !! rejecting a step affordable.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: orbitals(:, :)
      integer, intent(in) :: n_inactive, n_active, n_alpha, n_beta
      type(link_table_t), intent(in) :: alpha, beta
      real(dp), allocatable, intent(inout) :: guess(:, :, :)
      logical, intent(inout) :: have_guess
      logical, intent(inout) :: penalise
         !! A solve of this run has needed the spin penalty, so every later
         !! one starts with it. Set here, for one root.
      type(casci_result_t), intent(out) :: ci
      type(error_t), intent(inout) :: error
      integer, intent(in), optional :: subspaces(:), min_electrons(:), max_electrons(:)
      real(dp), allocatable, intent(inout), optional :: flat_guess(:, :)
      integer, intent(in), optional :: n_roots
         !! More than one: that many roots (state averaging), each kept as the
         !! next call's guess, singlets where `n_alpha == n_beta`. Complete
         !! active space only.
      real(dp), intent(in), optional :: eri_packed(:, :)
         !! `mol%eris_packed`, when the caller already holds it
      real(dp), intent(in), optional :: tolerance
         !! Residual norm of a restricted CI that has a guess, `CI_TOLERANCE` if
         !! absent. Every other solve goes to that.

      real(dp) :: wanted

      ! A restricted space has no alpha-by-beta rectangle to keep a guess in, so
      ! it carries the flat vector instead.
      if (present(subspaces)) then
         wanted = CI_TOLERANCE
         if (present(tolerance)) wanted = tolerance
         if (have_guess .and. present(flat_guess)) then
            call run_czt_ormas_ci(mol, orbitals, n_inactive, n_active, n_alpha, &
                                  n_beta, subspaces, min_electrons, max_electrons, &
                                  ci, error, tolerance=wanted, guess=flat_guess, &
                                  eri_packed=eri_packed, spin_penalty=penalise)
         else
            call run_czt_ormas_ci(mol, orbitals, n_inactive, n_active, n_alpha, &
                                  n_beta, subspaces, min_electrons, max_electrons, &
                                  ci, error, tolerance=CI_TOLERANCE, eri_packed=eri_packed)
         end if
         if (error%has_error()) return
         if (present(flat_guess)) then
            if (allocated(flat_guess)) deallocate (flat_guess)
            allocate (flat_guess(size(ci%ci_flat, kind=int64), 1))
            call tall_store(ci%ci_flat, flat_guess(:, 1))
            have_guess = .true.
         end if
         penalise = penalise .or. ci%spin_penalised
         return
      end if

      if (present(n_roots)) then
         if (n_roots > 1) then
            if (have_guess) then
               call run_czt_casci(mol, orbitals, n_inactive, n_active, n_alpha, n_beta, &
                                  ci, error, n_roots=n_roots, tolerance=CI_TOLERANCE, &
                                  guess=guess, symmetrize_singlet=(n_alpha == n_beta), &
                                  eri_packed=eri_packed)
            else
               call run_czt_casci(mol, orbitals, n_inactive, n_active, n_alpha, n_beta, &
                                  ci, error, n_roots=n_roots, tolerance=CI_TOLERANCE, &
                                  symmetrize_singlet=(n_alpha == n_beta), eri_packed=eri_packed)
            end if
            if (error%has_error()) return
            guess = ci%vectors
            have_guess = .true.
            return
         end if
      end if

      ! The state is chosen by the first solve, at the starting orbitals: the
      ! lowest of the spin asked for. Later ones follow that state, so one that
      ! only drops below it as the orbitals move is not seen.
      if (have_guess) then
         call run_czt_casci(mol, orbitals, n_inactive, n_active, n_alpha, n_beta, &
                            ci, error, tolerance=CI_TOLERANCE, guess=guess, &
                            eri_packed=eri_packed, spin_penalty=penalise)
      else
         call run_czt_casci(mol, orbitals, n_inactive, n_active, n_alpha, n_beta, &
                            ci, error, tolerance=CI_TOLERANCE, eri_packed=eri_packed)
      end if
      if (error%has_error()) return
      penalise = penalise .or. ci%spin_penalised

      if (allocated(guess)) deallocate (guess)
      allocate (guess(alpha%n_strings, beta%n_strings, 1))
      guess(:, :, 1) = ci%ci_vector
      have_guess = .true.
   end subroutine solve_ci

end module mqc_czt_mcscf
