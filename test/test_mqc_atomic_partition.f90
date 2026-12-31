!! Lone pairs held to single atoms while the orbitals are optimised
module test_mqc_atomic_partition
   !! `keywords.mcscf.ormas.lone_pair_partition: "atomic"`: the constraint's
   !! derivatives against finite differences, the energy against
   !! `tools/ormas_reference/ormas_scf_reference.py`, and what the option is
   !! for: a bonding analysis confined to the subspaces that is the one
   !! localized freely.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use pic_lapack_interfaces, only: pic_syev
   use mqc_error, only: error_t
   use mqc_memory, only: set_memory_budget
   use omp_lib, only: omp_get_max_threads, omp_set_num_threads
   use mqc_ormas_space, only: ormas_space_t, build_ormas_space
   use mqc_ormas_product, only: ormas_workspace_bytes
   use mqc_physical_fragment, only: physical_fragment_t, to_bohr
   use mqc_czt_integrals, only: czt_molecule_t, build_czt_molecule
   use mqc_czt_rhf, only: rhf_result_t, run_czt_rhf
   use mqc_czt_avas, only: avas_result_t, valence_select, lone_pair_partition, &
                           partition_windows_t
   use mqc_czt_casci, only: casci_result_t, run_czt_ormas_ci
   use mqc_czt_atomic_partition, only: atomic_partition_t, open_atomic_partition
   use mqc_czt_mcscf, only: casscf_result_t, run_czt_casscf, orbital_hessian_operator_t, &
                            rotation_parameters, rotation_matrix, mo_integral_blocks, &
                            fock_from_blocks, orbital_gradient, casscf_shortfall, &
                            hessian_buffer_bytes, end_of_trial, STILL_GOING, CAME_HOME, TURNED_ABOUT, &
                            STAYED_THERE, LEFT_FOR_GOOD
   use mqc_czt_orbital_file, only: read_orbital_file, write_orbital_file
   use mqc_czt_quao, only: quasi_atomic_orbitals, quao_result_t
   use mqc_czt_lone_pair_space, only: settle_partition, settled_partition_t, &
                                      rests_on_convergence
   use mqc_czt_bridge, only: run_czt_mcscf
   use mqc_cuest_iface, only: cuest_scf_settings_t
   use mqc_ieda_formation_types, only: ieda_formation_t
   use mqc_result_types, only: calculation_result_t
   implicit none
   private

   public :: collect_mqc_atomic_partition_tests

   integer, parameter :: WATER_Z(3) = [8, 1, 1]
   character(len=2), parameter :: WATER_SYM(3) = ["O ", "H ", "H "]
   real(dp), parameter :: WATER(3, 3) = reshape( &
                          [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.43_dp, 1.11_dp, &
                           0.0_dp, -1.43_dp, 1.11_dp], [3, 3])

   real(dp), parameter :: WATER_REFERENCE(0:1) = [-76.031821541276_dp, -76.036484630879_dp]
      !! 6-31G, no hole in the lone pairs and one, `ormas_scf_reference.py`

   ! H2O2, whose two oxygens and two hydrogens a twofold axis exchanges.
   integer, parameter :: PEROXIDE_Z(4) = [8, 8, 1, 1]
   character(len=2), parameter :: PEROXIDE_SYM(4) = ["O ", "O ", "H ", "H "]
   real(dp), parameter :: PEROXIDE(3, 4) = reshape( &
                          [0.0_dp, 1.39367_dp, -0.09978_dp, &
                           0.0_dp, -1.39367_dp, -0.09978_dp, &
                           1.54769_dp, 1.54391_dp, 0.79746_dp, &
                           -1.54769_dp, -1.54391_dp, 0.79746_dp], [3, 4])

   type :: case_t
      !! A molecule, its full valence space cut in lone pairs and bonds
      type(czt_molecule_t) :: mol
      type(avas_result_t) :: space
      type(atomic_partition_t) :: partition
      integer, allocatable :: first(:), low(:), high(:)
      integer :: n_pairs = 0   !! Active electrons over two
   end type case_t

contains

   subroutine collect_mqc_atomic_partition_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("water_matches_the_reference", water_matches_the_reference), &
                  new_unittest("lone_pairs_lie_on_their_atoms", lone_pairs_lie_on_their_atoms), &
                  new_unittest("turned_lone_pairs_are_natural", turned_lone_pairs_are_natural), &
                  new_unittest("a_swapped_pair_is_turned_back", a_swapped_pair_is_turned_back), &
                  new_unittest("stretched_fluorine_is_stable", stretched_fluorine_is_stable), &
                  new_unittest("lone_pairs_converge_as_asked", lone_pairs_converge_as_asked), &
                  new_unittest("too_few_iterations_are_no_result", &
                               too_few_iterations_are_no_result), &
                  new_unittest("parameters_are_counted_as_found", &
                               parameters_are_counted_as_found), &
                  new_unittest("a_run_keeps_to_its_memory", a_run_keeps_to_its_memory), &
                  new_unittest("a_hessian_has_the_threads_that_fit", &
                               a_hessian_has_the_threads_that_fit), &
                  new_unittest("steps_at_a_fixed_vector_agree", &
                               steps_at_a_fixed_vector_agree), &
                  new_unittest("steps_at_a_fixed_vector_leave_a_saddle", &
                               steps_at_a_fixed_vector_leave_a_saddle), &
                  new_unittest("a_step_lost_in_the_angles_ends_no_run", &
                               a_step_lost_in_the_angles_ends_no_run), &
                  new_unittest("a_file_holds_no_tried_state", a_file_holds_no_tried_state), &
                  new_unittest("a_trial_ends_on_three_numbers", a_trial_ends_on_three_numbers), &
                  new_unittest("every_pair_is_nudged_by_its_own_angle", &
                               every_pair_is_nudged_by_its_own_angle), &
                  new_unittest("the_bridge_counts_a_files_lone_pairs", &
                               the_bridge_counts_a_files_lone_pairs), &
                  new_unittest("spread_lone_pairs_are_refused", &
                               spread_lone_pairs_are_refused), &
                  new_unittest("the_bridge_passes_the_holes_on", &
                               the_bridge_passes_the_holes_on), &
                  new_unittest("equivalent_atoms_stay_equivalent", &
                               equivalent_atoms_stay_equivalent), &
                  new_unittest("derivatives_against_finite_differences", &
                               derivatives_against_finite_differences), &
                  new_unittest("confined_analysis_is_the_free_one", &
                               confined_analysis_is_the_free_one), &
                  new_unittest("what_is_not_implemented_is_refused", &
                               what_is_not_implemented_is_refused) &
                  ]
   end subroutine collect_mqc_atomic_partition_tests

   subroutine set_up(this, atomic_numbers, symbols, coordinates, basis, holes, err, &
                     lone_pairs)
      type(case_t), intent(out) :: this
      integer, intent(in) :: atomic_numbers(:)
      character(len=*), intent(in) :: symbols(:), basis
      real(dp), intent(in) :: coordinates(:, :)
      integer, intent(in) :: holes
      type(error_t), intent(inout) :: err
      integer, intent(in), optional :: lone_pairs(:)
         !! How many each atom has; absent is found from the orbitals

      type(rhf_result_t) :: scf
      type(partition_windows_t) :: windows
      integer :: n_electrons

      n_electrons = sum(atomic_numbers)
      call build_czt_molecule(atomic_numbers, symbols, coordinates, basis, this%mol, err)
      call run_czt_rhf(this%mol, n_electrons, 300, 1.0e-13_dp, 1.0e-10_dp, .false., scf, err)
      if (err%has_error()) return
      call valence_select(this%mol, atomic_numbers, symbols, coordinates, scf%orbitals, &
                          n_electrons, this%space, err)
      call lone_pair_partition(this%mol, atomic_numbers, symbols, coordinates, holes, &
                               this%space, windows, err, lone_pairs=lone_pairs)
      if (err%has_error()) return
      this%first = windows%first_orbital
      this%low = windows%min_electrons
      this%high = windows%max_electrons
      this%n_pairs = this%space%n_active_electrons/2
      call open_atomic_partition(this%partition, this%mol, atomic_numbers, symbols, &
                                 coordinates, this%space%n_inactive, this%space%n_active, &
                                 this%first(2) - 1, holes > 0, err)
   end subroutine set_up

   subroutine optimise(this, held, result, err, tol, cycles, checkpoint, coupled)
      !! The energy's lone pairs, or those held to their atoms
      type(case_t), intent(inout) :: this
      logical, intent(in) :: held
      type(casscf_result_t), intent(out) :: result
      type(error_t), intent(inout) :: err
      real(dp), intent(in), optional :: tol     !! 1e-8 if absent
      integer, intent(in), optional :: cycles   !! 100 if absent
      character(len=*), intent(in), optional :: checkpoint   !! Of the held ones
      logical, intent(in), optional :: coupled
         !! False: steps at a fixed CI vector, for the held ones

      real(dp) :: threshold
      integer :: most

      threshold = 1.0e-8_dp
      if (present(tol)) threshold = tol
      most = 100
      if (present(cycles)) most = cycles
      associate (core => this%space%n_inactive)
         if (held) then
            call run_czt_casscf(this%mol, this%space%orbitals, core, this%space%n_active, &
                                this%n_pairs, this%n_pairs, result, err, max_iterations=most, &
                                gradient_tol=threshold, subspaces=this%first, &
                                min_electrons=this%low, max_electrons=this%high, &
                                n_frozen=core, partition=this%partition, &
                                checkpoint=checkpoint, coupled_steps=coupled)
         else
            call run_czt_casscf(this%mol, this%space%orbitals, core, this%space%n_active, &
                                this%n_pairs, this%n_pairs, result, err, max_iterations=most, &
                                gradient_tol=threshold, subspaces=this%first, &
                                min_electrons=this%low, max_electrons=this%high, &
                                n_frozen=core)
         end if
      end associate
   end subroutine optimise

   subroutine water_matches_the_reference(error)
      !! One hole, where an atom's density chooses its lone pairs, and none,
      !! where the energy does; and what holding them costs
      type(error_type), allocatable, intent(out) :: error

      type(case_t) :: this
      type(casscf_result_t) :: held, let_go
      type(error_t) :: err
      integer :: holes

      do holes = 0, 1
         call set_up(this, WATER_Z, WATER_SYM, WATER, "6-31g", holes, err)
         call optimise(this, .true., held, err)
         call check(error,.not. err%has_error() .and. held%converged, &
                    "water should converge: "//err%get_message())
         if (allocated(error)) return
         call check(error, held%energy, WATER_REFERENCE(holes), thr=1.0e-9_dp, &
                    message="water, its lone pairs on the oxygen")
         if (allocated(error)) return

         call optimise(this, .false., let_go, err)
         call check(error,.not. err%has_error() .and. let_go%converged, &
                    "water should converge without the constraint: "//err%get_message())
         if (allocated(error)) return
         call check(error, let_go%energy < held%energy - 1.0e-3_dp, &
                    "let go, the energy should be lower")
         if (allocated(error)) return
         call this%mol%destroy()
      end do
   end subroutine water_matches_the_reference

   subroutine lone_pairs_lie_on_their_atoms(error)
      !! At convergence every lone pair is made of its atom's quasi-atomic
      !! orbitals, found here from the converged valence space, and each atom's
      !! are natural orbitals of its density. The energy's own are neither.
      type(error_type), allocatable, intent(out) :: error

      type(case_t) :: this
      type(casscf_result_t) :: held, let_go
      type(error_t) :: err
      integer :: i, j

      call set_up(this, WATER_Z, WATER_SYM, WATER, "6-31g", 1, err)
      call optimise(this, .true., held, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, off_the_atoms(this, held), 0.0_dp, thr=1.0e-9_dp, &
                 more="part of a lone pair on other atoms")
      if (allocated(error)) return
      do j = 1, this%partition%n_lone
         do i = this%partition%n_lone + 1, this%partition%n_active
            if (this%partition%home(i) /= this%partition%home(j)) cycle
            call check(error, held%dm1(i, j), 0.0_dp, thr=1.0e-7_dp, &
                       more="a lone pair shares density with a bonding orbital of its atom")
            if (allocated(error)) return
         end do
      end do
      call check(error, count(this%partition%home(:this%partition%n_lone) == 1), 2, &
                 "both lone pairs are the oxygen's")
      if (allocated(error)) return

      call optimise(this, .false., let_go, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, off_the_atoms(this, let_go) > 1.0e-3_dp, &
                 "the lone pairs the energy chooses should spread over other atoms")
      call this%mol%destroy()
   end subroutine lone_pairs_lie_on_their_atoms

   function off_the_atoms(this, result) result(lost)
      !! Most any lone pair has on other atoms than the one with the most of it
      type(case_t), intent(in) :: this
      type(casscf_result_t), intent(in) :: result
      real(dp) :: lost

      type(quao_result_t) :: quao
      type(error_t) :: err
      real(dp) :: most
      integer :: i, a

      associate (first => this%space%n_inactive + 1, p => this%partition)
         call quasi_atomic_orbitals(p%atoms%atomic_numbers, &
                                    result%orbitals(:, first:first + p%n_active - 1), p%n_lone, &
                                    p%atoms%mixed, p%atoms%offset, p%atoms%count, quao, err)
      end associate
      lost = huge(1.0_dp)
      if (err%has_error()) return
      lost = 0.0_dp
      do i = 1, this%partition%n_lone
         most = 0.0_dp
         do a = 1, size(this%partition%atoms%atomic_numbers)
            most = max(most, sum(quao%to_valence_internal(i, :)**2, mask=quao%atom_of == a))
         end do
         lost = max(lost, 1.0_dp - most)
      end do
   end function off_the_atoms

   subroutine turned_lone_pairs_are_natural(error)
      !! CF2, whose carbon has one lone pair and three bonding orbitals and whose
      !! fluorines have three and one: turned as asked, no lone pair shares
      !! density with a bonding orbital of its atom and each is fuller than any.
      !! Counted, since carbon's has a share of 0.893 and is not found.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: CF2(3, 3) = reshape( &
                             [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.95_dp, 1.51_dp, &
                              0.0_dp, -1.95_dp, 1.51_dp], [3, 3])
      type(case_t) :: this
      type(error_t) :: err
      real(dp), allocatable :: density(:, :), turn(:, :), rotation(:, :), orbitals(:, :)
      real(dp) :: largest, again, gap
      integer :: i, j, n

      call set_up(this, [6, 9, 9], ["C ", "F ", "F "], CF2, "sto-3g", 2, err, &
                  lone_pairs=[1, 3, 3])
      orbitals = this%space%orbitals
      call this%partition%seat(orbitals, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      n = this%partition%n_active
      call check(error, all([(count(this%partition%home(:this%partition%n_lone) == i), &
                              i=1, 3)] == [1, 3, 3]), "lone pairs of the three atoms")
      if (allocated(error)) return

      ! Lone pairs about full, the rest about half full, and all coupled.
      allocate (density(n, n))
      do j = 1, n
         do i = 1, n
            density(i, j) = 0.1_dp*sin(real(3*i*j + i + j, dp))
         end do
         density(j, j) = density(j, j) + merge(1.8_dp, 0.9_dp, j <= this%partition%n_lone)
      end do
      call this%partition%asked_turn(density, turn, largest, gap, err)
      call check(error, largest > 0.01_dp .and. .not. err%has_error(), &
                 "there should be something to turn")
      if (allocated(error)) return
      call rotation_matrix(turn, rotation)
      density = matmul(transpose(rotation), matmul(density, rotation))
      do j = 1, this%partition%n_lone
         do i = this%partition%n_lone + 1, n
            if (this%partition%home(i) /= this%partition%home(j)) cycle
            call check(error, density(i, j), 0.0_dp, thr=1.0e-12_dp, &
                       more="density a turned lone pair shares with its atom's bonds")
            if (allocated(error)) return
            call check(error, density(j, j) > density(i, i), &
                       "a turned lone pair is less full than a bonding orbital")
            if (allocated(error)) return
         end do
      end do
      call this%partition%asked_turn(density, turn, again, gap, err)
      call check(error, again, 0.0_dp, thr=1.0e-12_dp, more="something is left to turn")
      call this%mol%destroy()
   end subroutine turned_lone_pairs_are_natural

   subroutine a_swapped_pair_is_turned_back(error)
      !! A lone pair and a bonding orbital that have changed places share no
      !! density, and yet have a right angle to turn by
      type(error_type), allocatable, intent(out) :: error

      type(case_t) :: this
      type(error_t) :: err
      real(dp), allocatable :: density(:, :), turn(:, :), rotation(:, :), orbitals(:, :)
      real(dp) :: largest, gap
      integer :: i, j, n

      call set_up(this, WATER_Z, WATER_SYM, WATER, "6-31g", 1, err)
      orbitals = this%space%orbitals
      call this%partition%seat(orbitals, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      n = this%partition%n_active
      allocate (density(n, n), source=0.0_dp)
      do i = 1, n
         density(i, i) = merge(1.99_dp, 0.9_dp + 0.01_dp*real(i, dp), i <= this%partition%n_lone)
      end do
      ! The oxygen's second lone pair is the least full of its four orbitals.
      j = this%partition%n_lone
      density(j, j) = 0.8_dp
      call this%partition%asked_turn(density, turn, largest, gap, err)
      call check(error, norm2(turn(:, j)), 2.0_dp*atan(1.0_dp), thr=1.0e-10_dp, &
                 more="a right angle")
      if (allocated(error)) return
      call rotation_matrix(turn, rotation)
      density = matmul(transpose(rotation), matmul(density, rotation))
      do i = this%partition%n_lone + 1, n
         if (this%partition%home(i) /= this%partition%home(j)) cycle
         call check(error, density(j, j) > density(i, i), "the emptier is still the lone pair")
         if (allocated(error)) return
      end do
      call this%mol%destroy()
   end subroutine a_swapped_pair_is_turned_back

   subroutine stretched_fluorine(this, distance, err)
      !! F2 in 6-31G with one hole, `distance` in Angstrom
      type(case_t), intent(out) :: this
      real(dp), intent(in) :: distance
      type(error_t), intent(inout) :: err

      real(dp) :: coordinates(3, 2)

      coordinates = 0.0_dp
      coordinates(3, 2) = to_bohr(distance)
      call set_up(this, [9, 9], ["F ", "F "], coordinates, "6-31g", 1, err)
   end subroutine stretched_fluorine

   subroutine stretched_fluorine_is_stable(error)
      !! F2 stretched has a stationary state with the bonding orbital of one
      !! fluorine a pi orbital, 2 to 25 millihartree above the one with both
      !! along the axis. Its curvature is positive and its hybrids are natural,
      !! by symmetry alone: the smallest turn of them grows. The thresholds and
      !! distances are ones at which it was reported as converged, or nothing
      !! was. `ormas_scf_reference.py` ends on the other from both.
      !!
      !! Leaving that state and coming back to the other is slow, and how slow
      !! turns on the last digits. Over 41 lengths 1e-7 Angstrom apart at 2.55
      !! it took 61 to 88 macro-iterations stepped with the CI vector and 68 to
      !! 128 at a fixed one, every one ending on the right state; on four
      !! threads one length took 65, 67, 68 and 87. Under the 100 that `optimise`
      !! allows, two runs of five on other machines ended unsettled, so these
      !! have 300. A failure says which run it was and where it stopped.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: MOST_CYCLES = 300
      real(dp), parameter :: DISTANCE(4) = [2.35_dp, 2.4_dp, 1.95_dp, 2.55_dp]
      real(dp), parameter :: THRESHOLD(4) = [1.0e-6_dp, 1.0e-5_dp, 1.0e-8_dp, 1.0e-6_dp]
      real(dp), parameter :: REFERENCE(4) = [-198.722254159081_dp, -198.721878889136_dp, &
                                             -198.729447342596_dp, -198.721126325147_dp]
      type(case_t) :: this
      type(casscf_result_t) :: held
      type(settled_partition_t) :: settled
      type(error_t) :: err
      real(dp) :: population(2)
      integer :: k, a, i, trial
      character(len=200) :: which   !! The run, and where it stopped

      ! Stepped with the CI vector, and then at a fixed one.
      do trial = 1, 2*size(DISTANCE)
         k = modulo(trial - 1, size(DISTANCE)) + 1
         call stretched_fluorine(this, DISTANCE(k), err)
         call optimise(this, .true., held, err, tol=THRESHOLD(k), cycles=MOST_CYCLES, &
                       coupled=trial == k)
         write (which, "(a,f5.2,a,es8.1,a,i0,a,f18.12,a,es9.2,a)") "F2 at ", DISTANCE(k), &
            " A to ", THRESHOLD(k), trim(merge(", stepped with the CI vector", &
                                               ", stepped at a fixed vector ", trial == k))// &
            ": stopped after ", held%iterations, " macro-iterations at ", held%energy, &
            " hartree, its lone pairs ", held%hybrids_off, " radians off"
         call check(error, held%apart .neqv. trial == k, &
                    "the other kind of step was taken: "//trim(which))
         if (allocated(error)) return
         call check(error,.not. err%has_error() .and. held%converged, &
                    "stretched F2 should converge. "//trim(which)//". "//err%get_message())
         if (allocated(error)) return
         call check(error, held%energy, REFERENCE(k), thr=2.0e-9_dp, &
                    message="stretched F2, its lone pairs on the fluorines. "//trim(which))
         if (allocated(error)) return
         do a = 1, 2
            population(a) = sum([(held%dm1(i, i), i=1, size(held%dm1, 1))], &
                                mask=this%partition%home == a)
         end do
         call check(error, population(1), population(2), thr=1.0e-5_dp, &
                    more="electrons on the two fluorines")
         if (allocated(error)) return

         ! Its table is the free one, which rests on no family of partitions,
         ! though it is near enough to a second for another to.
         associate (core => this%space%n_inactive, n => this%space%n_active)
            call settle_partition(held%ormas, held%ci_flat, held%orbitals(:, core + 1:core + n), &
                                  this%partition%atoms, settled, err)
         end associate
         call check(error,.not. err%has_error() .and. settled%holds_free, &
                    "atomic lone pairs should hold the free orbitals: "//err%get_message())
         if (allocated(error)) return
         call check(error,.not. rests_on_convergence(settled, .true.), &
                    "warned where the table is the free one")
         if (allocated(error)) return
         if (k == 1) then
            call check(error, rests_on_convergence(settled, .false.), &
                       "holding the free orbitals is no reason to be quiet where the lone "// &
                       "pairs were not held to them")
            if (allocated(error)) return
         end if
         call this%partition%destroy()
         call this%mol%destroy()
      end do
   end subroutine stretched_fluorine_is_stable

   subroutine lone_pairs_converge_as_asked(error)
      !! At every threshold the lone pairs are natural orbitals of the density
      !! handed out to within it, asked here of the result and not of the run
      type(error_type), allocatable, intent(out) :: error

      type(case_t) :: this
      type(casscf_result_t) :: held
      type(error_t) :: err
      real(dp), allocatable :: turn(:, :)
      real(dp) :: largest, gap, tol
      integer :: k

      do k = 4, 8
         tol = 10.0_dp**(-k)
         call set_up(this, WATER_Z, WATER_SYM, WATER, "6-31g", 1, err)
         call optimise(this, .true., held, err, tol=tol)
         call check(error,.not. err%has_error() .and. held%converged, err%get_message())
         if (allocated(error)) return
         call this%partition%asked_turn(held%dm1, turn, largest, gap, err)
         call check(error, largest < tol, "the lone pairs are not as natural as was asked")
         if (allocated(error)) return
         call check(error, held%hybrids_off, largest, thr=1.0e-12_dp, &
                    more="what the result says of them")
         if (allocated(error)) return
         call check(error, held%gradient_norm < tol, "the gradient is not as was asked")
         if (allocated(error)) return
         call this%mol%destroy()
      end do
   end subroutine lone_pairs_converge_as_asked

   subroutine too_few_iterations_are_no_result(error)
      !! However few iterations F2 at 2.4 Angstrom is given, it converges on the
      !! right state or says why it did not: the lone pairs still turning, or
      !! settled and not yet tried
      type(error_type), allocatable, intent(out) :: error

      type(case_t) :: this
      type(casscf_result_t) :: held
      type(error_t) :: err
      character(len=:), allocatable :: reason
      logical :: untried, unsettled
      integer :: cycles

      untried = .false.
      unsettled = .false.
      do cycles = 3, 63, 4
         call stretched_fluorine(this, 2.4_dp, err)
         call optimise(this, .true., held, err, tol=1.0e-5_dp, cycles=cycles)
         call check(error,.not. err%has_error(), err%get_message())
         if (allocated(error)) return
         if (held%converged) exit
         reason = casscf_shortfall(held, 1.0e-5_dp)
         call check(error, index(reason, "saddle") == 0 .or. held%lowest_curvature < 0.0_dp, &
                    "a positive curvature is no saddle point: "//reason)
         if (allocated(error)) return
         if (held%hybrids_untried) then
            untried = .true.
            call check(error, index(reason, "come back") > 0, reason)
         else if (held%hybrids_off >= 1.0e-5_dp) then
            unsettled = .true.
            call check(error, index(reason, "did not settle") > 0, reason)
         end if
         if (allocated(error)) return
         call this%mol%destroy()
      end do
      call check(error, held%converged .and. untried .and. unsettled, &
                 "both ways to fall short should have been met on the way to converging")
      if (allocated(error)) return
      call check(error, held%energy, -198.721878889136_dp, thr=2.0e-9_dp, message="F2 at 2.4")
   end subroutine too_few_iterations_are_no_result

   subroutine parameters_are_counted_as_found(error)
      !! How many rotations the energy decides, which is asked before the first
      !! CI and says whether a run is to have coupled steps, against what
      !! `linearise` makes of them
      !!
      !! With a hole, those out of the active space: none in STO-3G, though there
      !! are rotations between lone pairs and bonds, and six to each of 6-31G's
      !! six virtual orbitals. Without one, oxygen's two lone pairs by its own
      !! two bonding orbitals as well.
      type(error_type), allocatable, intent(out) :: error

      character(len=6), parameter :: BASIS(4) = ["sto-3g", "sto-3g", "6-31g ", "6-31g "]
      integer, parameter :: HOLES(4) = [1, 0, 1, 0], EXPECTED(4) = [0, 4, 36, 40]
      type(case_t) :: this
      type(error_t) :: err
      real(dp), allocatable :: gradient(:, :)
      integer, allocatable :: rows(:), cols(:)
      integer :: k

      do k = 1, size(HOLES)
         call set_up(this, WATER_Z, WATER_SYM, WATER, trim(BASIS(k)), HOLES(k), err)
         call this%partition%seat(this%space%orbitals, err)
         associate (n_mo => size(this%space%orbitals, 2))
            call rotation_parameters(n_mo, 1, 6, rows, cols, this%first, [-1, -1], n_frozen=1)
            allocate (gradient(n_mo, n_mo), source=0.0_dp)
         end associate
         call this%partition%linearise(this%space%orbitals, rows, cols, gradient, err)
         call check(error,.not. err%has_error(), err%get_message())
         if (allocated(error)) return
         call check(error, size(rows) >= 8, "rotations between lone pairs and bonds are left out")
         if (allocated(error)) return
         call check(error, this%partition%n_parameters(rows, cols), EXPECTED(k), &
                    "parameters counted beforehand")
         if (allocated(error)) return
         call check(error, size(this%partition%free), EXPECTED(k), "parameters found")
         if (allocated(error)) return
         deallocate (gradient)
         call this%mol%destroy()
      end do
   end subroutine parameters_are_counted_as_found

   subroutine a_run_keeps_to_its_memory(error)
      !! What a run is let begin with is what its plan counts, to a vector
      !!
      !! In STO-3G no rotation is a parameter, so it is a series of CI solves:
      !! twice the smallest subspace of six, five beside it, and the state gone
      !! back to after the lone pairs are tried, 18. In 6-31G it has steps.
      !! Coupled ones need twice twelve, twenty, and the same one, 45. With one
      !! byte less it takes them at a fixed CI vector and says so, and that is
      !! refused under 19: the 18 and the vector of the last accepted orbitals.
      type(error_type), allocatable, intent(out) :: error

      character(len=6), parameter :: BASIS(2) = ["sto-3g", "6-31g "]
      integer, parameter :: VECTORS(4) = [18, 45, 45, 19]
      logical, parameter :: ENOUGH(4) = [.true., .true., .false., .true.]
         !! That number is there, or eight bytes less
      logical, parameter :: APART(4) = [.false., .false., .true., .true.]
      type(case_t) :: this
      type(casscf_result_t) :: held
      type(ormas_space_t) :: space
      type(error_t) :: err
      real(dp) :: needed, energy
      integer :: k, j

      do k = 1, size(BASIS)
         call set_up(this, WATER_Z, WATER_SYM, WATER, trim(BASIS(k)), 1, err)
         call optimise(this, .true., held, err)
         energy = held%energy
         call check(error,.not. held%apart, "steps are coupled where they fit")
         if (allocated(error)) return
         call build_ormas_space(this%first, this%space%n_active, this%n_pairs, this%n_pairs, &
                                this%low, this%high, space, err)
         call check(error,.not. err%has_error(), err%get_message())
         if (allocated(error)) return
         do j = 1, size(VECTORS)
            if ((j == 1) .neqv. (k == 1)) cycle
            needed = ormas_workspace_bytes(space) + &
                     8.0_dp*real(space%n_determinants, dp)*real(VECTORS(j), dp)

            call set_memory_budget((needed + merge(8.0_dp, -8.0_dp, ENOUGH(j)))*1.0e-9_dp)
            call optimise(this, .true., held, err)
            call set_memory_budget(-1.0_dp)
            call check(error,.not. err%has_error() .and. held%converged, &
                       "what was counted was not enough: "//err%get_message())
            if (allocated(error)) return
            call check(error, held%apart .eqv. APART(j), "the other kind of step was taken")
            if (allocated(error)) return
            call check(error, held%energy, energy, thr=1.0e-10_dp, more="in little memory")
            if (allocated(error)) return
         end do

         call set_memory_budget((needed - 8.0_dp)*1.0e-9_dp)
         call optimise(this, .true., held, err)
         call set_memory_budget(-1.0_dp)
         call check(error, index(err%get_message(), "needs at least") > 0, &
                    "a run was let begin with less than its plan: "//err%get_message())
         if (allocated(error)) return
         call err%clear()
         call space%destroy()
         call this%mol%destroy()
      end do
   end subroutine a_run_keeps_to_its_memory

   subroutine a_hessian_has_the_threads_that_fit(error)
      !! In memory for one thread's share of the orbital Hessian and a half, one
      !! thread builds it, and the run ends where it did
      type(error_type), allocatable, intent(out) :: error

      type(case_t) :: this
      type(casscf_result_t) :: at_ease, held
      type(error_t) :: err
      real(dp) :: buffer
      integer :: threads
      integer :: to_be_had   !! Two, or one in a build without threads

      threads = omp_get_max_threads()
      call set_up(this, PEROXIDE_Z, PEROXIDE_SYM, PEROXIDE, "6-31g", 1, err)
      call omp_set_num_threads(2)
      to_be_had = min(2, omp_get_max_threads())
      call optimise(this, .true., at_ease, err)
      buffer = hessian_buffer_bytes(size(this%space%orbitals, 2), this%space%n_inactive, &
                                    this%space%n_active)
      call set_memory_budget(1.5_dp*buffer*1.0e-9_dp)
      call optimise(this, .true., held, err)
      call set_memory_budget(-1.0_dp)
      call omp_set_num_threads(threads)
      call check(error,.not. err%has_error() .and. held%converged, err%get_message())
      if (allocated(error)) return
      call check(error, at_ease%hessian_threads, to_be_had, &
                 "every thread to be had where there is memory")
      if (allocated(error)) return
      call check(error, held%hessian_threads, 1, "one where there is for no more")
      if (allocated(error)) return
      call check(error, held%energy, at_ease%energy, thr=1.0e-10_dp, more="on one thread")
      call this%mol%destroy()
   end subroutine a_hessian_has_the_threads_that_fit

   subroutine steps_at_a_fixed_vector_agree(error)
      !! Steps coupled to the CI vector and steps at a fixed one end in one place,
      !! with one curvature there
      !!
      !! Two holes in 6-31G. The curvatures come by two ways that share nothing
      !! but the Hessian at a fixed CI vector: a response solved in the CI space,
      !! and the gradient at orbitals turned a little. At the fixed vector it is
      !! 0.09 in water, for 0.040.
      type(error_type), allocatable, intent(out) :: error

      type(case_t) :: this
      type(casscf_result_t) :: together, by_turns
      type(error_t) :: err
      integer :: k

      do k = 1, 2
         if (k == 1) then
            call set_up(this, WATER_Z, WATER_SYM, WATER, "6-31g", 2, err)
         else
            call set_up(this, PEROXIDE_Z, PEROXIDE_SYM, PEROXIDE, "6-31g", 2, err)
         end if
         call optimise(this, .true., together, err)
         call optimise(this, .true., by_turns, err, coupled=.false.)
         call check(error,.not. err%has_error() .and. together%converged .and. &
                    by_turns%converged, err%get_message())
         if (allocated(error)) return
         call check(error, by_turns%apart .and. .not. together%apart, &
                    "the steps were to be of two kinds")
         if (allocated(error)) return
         call check(error, by_turns%energy, together%energy, thr=1.0e-10_dp, more="two holes")
         if (allocated(error)) return
         call check(error, by_turns%lowest_curvature, together%lowest_curvature, &
                    thr=0.02_dp*together%lowest_curvature, more="the lowest curvature")
         if (allocated(error)) return
         call check(error, maxval(abs(natural_occupations(by_turns%dm1) - &
                                      natural_occupations(together%dm1))), 0.0_dp, &
                    thr=1.0e-7_dp, more="the occupations")
         if (allocated(error)) return
         call this%partition%destroy()
         call this%mol%destroy()
      end do
   end subroutine steps_at_a_fixed_vector_agree

   function natural_occupations(dm1) result(occupations)
      !! Ascending
      real(dp), intent(in) :: dm1(:, :)
      real(dp) :: occupations(size(dm1, 1))

      real(dp), allocatable :: vectors(:, :)
      integer :: info

      vectors = dm1
      call pic_syev(vectors, occupations, jobz="N", uplo="U", info=info)
      if (info /= 0) occupations = huge(1.0_dp)
   end function natural_occupations

   subroutine steps_at_a_fixed_vector_leave_a_saddle(error)
      !! Formaldehyde with two holes has a stationary point of its own symmetry
      !! at which the Hessian at a fixed CI vector says minimum, +0.04, and that
      !! of the energy with its CI solved again does not
      !!
      !! Steps at a fixed vector keep the symmetry they start with, so they end
      !! there, and only the second curvature gets them off. In
      !! 6-311++G(2d,2p) it is -0.0196 and the point 1.8 millihartree up.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: Z(4) = [6, 8, 1, 1]
      character(len=2), parameter :: SYMBOLS(4) = ["C ", "O ", "H ", "H "]
      real(dp), parameter :: ANGSTROM(3, 4) = reshape( &
                             [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.21_dp, &
                              0.94_dp, 0.0_dp, -0.58_dp, -0.94_dp, 0.0_dp, -0.58_dp], [3, 4])
      type(case_t) :: this
      type(casscf_result_t) :: together, by_turns
      type(error_t) :: err

      call set_up(this, Z, SYMBOLS, to_bohr(ANGSTROM), "cc-pvdz", 2, err)
      call optimise(this, .true., together, err, tol=1.0e-6_dp)
      call optimise(this, .true., by_turns, err, tol=1.0e-6_dp, coupled=.false.)
      call check(error,.not. err%has_error() .and. together%converged .and. &
                 by_turns%converged, err%get_message())
      if (allocated(error)) return
      call check(error, by_turns%energy, together%energy, thr=2.0e-8_dp, &
                 more="stopped on the saddle")
      if (allocated(error)) return
      call check(error, by_turns%lowest_curvature > 0.0_dp, "ended where there is a way down")
      if (allocated(error)) return
      ! The first step off it goes up either way. Tried one way alone, the run is
      ! back at the saddle before it leaves.
      call check(error, by_turns%saddles, 1, "the saddle was not left the first time")
      call this%mol%destroy()
   end subroutine steps_at_a_fixed_vector_leave_a_saddle

   subroutine a_step_lost_in_the_angles_ends_no_run(error)
      !! FCN with its F-C stretched by a tenth and one hole, to a gradient of 1e-9
      !!
      !! Its last steps gain less than the energy is uncertain by, since the angles
      !! that hold its lone pairs are found to 1e-10 radian and no better: a few
      !! 1e-11 hartree, where 64 units in the last place are 2e-12. Whether one was
      !! then refused was a matter of the last bits. One run of this molecule ended
      !! so, at 3.5e-7, and others did not, so what steps are judged by is looked
      !! at too.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: Z(3) = [9, 6, 7]
      character(len=2), parameter :: SYMBOLS(3) = ["F ", "C ", "N "]
      real(dp), parameter :: ANGSTROM(3, 3) = reshape( &
                             [0.0_dp, 0.0_dp, -1.3882_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                              0.0_dp, 0.0_dp, 1.159_dp], [3, 3])
      real(dp), parameter :: REFERENCE = -191.771892528495_dp   !! `ormas_scf_reference.py`
      type(case_t) :: this
      type(casscf_result_t) :: held
      type(error_t) :: err

      call set_up(this, Z, SYMBOLS, to_bohr(ANGSTROM), "6-31g", 1, err)
      call optimise(this, .true., held, err, tol=1.0e-9_dp, coupled=.false.)
      call check(error,.not. err%has_error() .and. held%converged, &
                 err%get_message()//casscf_shortfall(held, 1.0e-9_dp))
      if (allocated(error)) return
      call check(error, held%energy_known_to > 1.0e-11_dp .and. &
                 held%energy_known_to < 1.0e-9_dp, "steps were judged by another uncertainty")
      if (allocated(error)) return
      call check(error, held%energy, REFERENCE, thr=1.0e-9_dp, more="FCN with one hole")
      call this%mol%destroy()
   end subroutine a_step_lost_in_the_angles_ends_no_run

   subroutine a_file_holds_no_tried_state(error)
      !! While the hybrids are tried the file of a checkpoint stays what it was
      !!
      !! Two runs of the same water, to the end and stopped during the trial: the
      !! second's last iterations wrote nothing, and its file has the orbitals
      !! the first one hands out. The file says what kind of run it is from, and
      !! a run of the other kind may start from it.
      type(error_type), allocatable, intent(out) :: error

      character(len=*), parameter :: PATH = "test_atomic_scratch.orb"
      type(case_t) :: this
      type(casscf_result_t) :: held, stopped
      type(error_t) :: err
      real(dp), allocatable :: overlap(:, :), kept(:, :)
      character(len=80) :: line
      integer :: unit, k, stat
      logical :: found

      call set_up(this, WATER_Z, WATER_SYM, WATER, "6-31g", 1, err)
      call optimise(this, .true., held, err, checkpoint=PATH)
      call check(error,.not. err%has_error() .and. held%converged, err%get_message())
      if (allocated(error)) return
      call check(error, held%checkpoints < held%iterations, &
                 "a file was written of lone pairs that were being tried")
      if (allocated(error)) return

      call optimise(this, .true., stopped, err, cycles=held%iterations - 1, checkpoint=PATH)
      call check(error, stopped%hybrids_untried, "the run was to be stopped during the trial")
      if (allocated(error)) return
      call check(error, stopped%checkpoints, held%checkpoints, "files written before the trial")
      if (allocated(error)) return
      allocate (overlap(this%mol%nao, this%mol%nao))
      call this%mol%overlap(overlap)
      kept = held%orbitals
      associate (division => reshape([(this%first(k), this%low(k), this%high(k), k=1, 2)], &
                                     [3, 2]))
         call read_orbital_file(PATH, overlap, [1, 6, 4, 4], 1, kept, found, err, division, &
                                atomic=.true.)
         call check(error, found .and. .not. err%has_error(), err%get_message())
         if (allocated(error)) return
         call check(error, maxval(abs(kept - held%orbitals)), 0.0_dp, thr=1.0e-10_dp, &
                    more="the file has other orbitals than the run hands out")
         if (allocated(error)) return
         call read_orbital_file(PATH, overlap, [1, 6, 4, 4], 1, kept, found, err, division)
         call check(error, found .and. .not. err%has_error(), &
                    "lone pairs the energy chooses may start from atomic ones: "// &
                    err%get_message())
         if (allocated(error)) return
      end associate

      open (newunit=unit, file=PATH, status="old", action="read")
      do
         read (unit, "(a)", iostat=stat) line
         if (stat /= 0 .or. index(line, "lone_pairs") > 0) exit
      end do
      close (unit, status="delete")
      call check(error, trim(line), "lone_pairs atomic")
      call this%mol%destroy()
   end subroutine a_file_holds_no_tried_state

   subroutine spread_lone_pairs_are_refused(error)
      !! Lone pairs of F2 mixed until one fluorine has the most of four of the
      !! six are no start for atomic ones: it has three
      !!
      !! `a`, `b` and `c` are a lone pair of each atom. Mixed evenly but for a
      !! hair the first atom has 0.52 of one of the two and 0.48 of the other;
      !! mixed again with what is left whole, it has 0.71 twice, then 0.60 twice.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: EVEN = 0.7853981633974483_dp, A_HAIR = 0.0174532925199433_dp
      type(case_t) :: this
      type(error_t) :: err
      integer :: per_atom(2)

      call stretched_fluorine(this, 1.42_dp, err)
      call this%partition%expect(this%space%orbitals, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      per_atom = this%partition%lone_per_atom
      call check(error, all(per_atom == 3), "each fluorine has three lone pairs")
      if (allocated(error)) return
      call this%partition%seat(this%space%orbitals, err)
      call check(error,.not. err%has_error(), "the reference's own: "//err%get_message())
      if (allocated(error)) return

      ! Seated, the first three are on the first atom.
      associate (c => this%space%orbitals(:, this%space%n_inactive + 1:this%space%n_inactive + 6))
         call mix(c, 2, 5, EVEN - A_HAIR)
         call mix(c, 3, 6, EVEN - A_HAIR)
         call mix(c, 1, 2, EVEN)
         call mix(c, 1, 6, EVEN)
      end associate
      call this%partition%seat(this%space%orbitals, err)
      call check(error, index(err%get_message(), "spread over several atoms") > 0, &
                 "expected a refusal and had: "//err%get_message())
      call this%mol%destroy()

   end subroutine spread_lone_pairs_are_refused

   subroutine mix(orbitals, i, j, angle)
      !! Rotate two columns into one another
      real(dp), intent(inout) :: orbitals(:, :)
      integer, intent(in) :: i, j
      real(dp), intent(in) :: angle

      real(dp) :: first(size(orbitals, 1))

      first = orbitals(:, i)
      orbitals(:, i) = cos(angle)*first + sin(angle)*orbitals(:, j)
      orbitals(:, j) = cos(angle)*orbitals(:, j) - sin(angle)*first
   end subroutine mix

   subroutine the_bridge_counts_a_files_lone_pairs(error)
      !! The file of `spread_lone_pairs_are_refused`'s orbitals, through the
      !! bridge
      !!
      !! `seat` takes them unless it was told how many each atom has, and the
      !! bridge is who knows: the reference SCF's orbitals are its. Four lone
      !! pairs fit on a fluorine, so the run would go on with them.
      type(error_type), allocatable, intent(out) :: error

      character(len=*), parameter :: PATH = "test_atomic_spread_scratch.orb"
      real(dp), parameter :: EVEN = 0.7853981633974483_dp, A_HAIR = 0.0174532925199433_dp
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result
      type(case_t) :: this
      type(error_t) :: err
      logical :: written
      integer :: k, unit

      call stretched_fluorine(this, 1.42_dp, err)
      call this%partition%expect(this%space%orbitals, err)
      call this%partition%seat(this%space%orbitals, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      associate (c => this%space%orbitals(:, this%space%n_inactive + 1:this%space%n_inactive + 6))
         call mix(c, 2, 5, EVEN - A_HAIR)
         call mix(c, 3, 6, EVEN - A_HAIR)
         call mix(c, 1, 2, EVEN)
         call mix(c, 1, 6, EVEN)
      end associate
      call write_orbital_file(PATH, this%space%orbitals, [this%space%n_inactive, &
                                                          this%space%n_active, this%n_pairs, &
                                                          this%n_pairs], 1, -198.0_dp, written, &
                              reshape([(this%first(k), this%low(k), this%high(k), k=1, 2)], &
                                      [3, 2]))
      call check(error, written, "the file could not be written")
      if (allocated(error)) return

      fragment%n_atoms = 2
      fragment%charge = 0
      fragment%multiplicity = 1
      fragment%nelec = 18
      fragment%n_caps = 0
      fragment%element_numbers = [9, 9]
      fragment%coordinates = reshape([0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                                      to_bohr(1.42_dp)], [3, 2])
      call atomic_settings(settings)
      settings%bonding_analysis = "none"
      settings%bonding_adaptation_split = .false.
      settings%bonding_restrict_localization = .false.
      settings%mcscf%ormas_lone_pair_holes = 1
      settings%mcscf%checkpoint = PATH
      call run_czt_mcscf(settings, fragment, result)
      open (newunit=unit, file=PATH, status="old")
      close (unit, status="delete")
      call check(error, index(result%error%get_message(), "spread over several atoms") > 0, &
                 "expected a refusal and had: "//result%error%get_message())
      call result%destroy()
      call this%mol%destroy()
   end subroutine the_bridge_counts_a_files_lone_pairs

   subroutine a_trial_ends_on_three_numbers(error)
      !! Lone pairs that were turned away are back where they ask for nothing
      !! *and* are close to where they were. Elsewhere they are at rest only if
      !! the energy is the same, as after a turn about an axis.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: NUDGED = 0.02_dp
      real(dp), parameter :: ASKED(6) = [1.0e-5_dp, 1.0e-5_dp, 1.0e-5_dp, 1.0e-5_dp, &
                                         1.9e-4_dp, 5.0e-2_dp]
      real(dp), parameter :: MOVED(6) = [1.0e-3_dp, 5.0e-3_dp, 5.0e-3_dp, 5.0e-3_dp, &
                                         5.0e-3_dp, 5.0e-2_dp]
      real(dp), parameter :: RISE(6) = [1.0e-6_dp, 1.0e-9_dp, 5.0e-6_dp, -5.0e-6_dp, &
                                        0.0_dp, -1.0e-4_dp]
      integer, parameter :: VERDICT(6) = [CAME_HOME, TURNED_ABOUT, STAYED_THERE, STAYED_THERE, &
                                          STILL_GOING, LEFT_FOR_GOOD]
      character(len=1) :: number
      integer :: k

      do k = 1, size(ASKED)
         write (number, "(i0)") k
         call check(error, end_of_trial(ASKED(k), MOVED(k), RISE(k), NUDGED), VERDICT(k), &
                    "trial "//number)
         if (allocated(error)) return
      end do
   end subroutine a_trial_ends_on_three_numbers

   subroutine every_pair_is_nudged_by_its_own_angle(error)
      !! The nudge has a part in every pair of a natural lone pair and a natural
      !! bond, and no two parts are alike, on one atom or on two
      !!
      !! F2 with a density that is the same on both fluorines and not diagonal in
      !! the orbitals there are. The same angle for every pair as they come keeps
      !! the atoms alike, and one angle for all of an atom's is nothing for two
      !! of the three natural pairs where those lie across it.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: LARGEST = 1.0e-3_dp
      real(dp), parameter :: T = 1.0_dp/3.0_dp
      real(dp), parameter :: NATURAL(3, 3) = reshape([2*T, -T, 2*T, 2*T, 2*T, -T, -T, 2*T, 2*T], &
                                                     [3, 3])
      real(dp), parameter :: ELECTRONS(3) = [1.90_dp, 1.95_dp, 1.99_dp]
      type(case_t) :: this
      type(error_t) :: err
      real(dp) :: density(8, 8), angles(6)
      real(dp), allocatable :: before(:, :), after(:, :), overlap(:, :), turn(:, :)
      integer :: a, i, j

      call stretched_fluorine(this, 1.42_dp, err)
      call this%partition%seat(this%space%orbitals, err)
      call check(error,.not. err%has_error() .and. this%space%n_active == 8, err%get_message())
      if (allocated(error)) return
      call check(error, all(this%partition%home == [1, 1, 1, 2, 2, 2, 1, 2]), &
                 "three lone pairs of each fluorine, then a bond of each")
      if (allocated(error)) return
      density = 0.0_dp
      do a = 0, 1
         density(3*a + 1:3*a + 3, 3*a + 1:3*a + 3) = &
            matmul(NATURAL*spread(ELECTRONS, 1, 3), transpose(NATURAL))
         density(7 + a, 7 + a) = 1.0_dp
      end do

      allocate (overlap(this%mol%nao, this%mol%nao))
      call this%mol%overlap(overlap)
      associate (first => this%space%n_inactive + 1, last => this%space%n_inactive + 8)
         before = this%space%orbitals(:, first:last)
         after = this%space%orbitals
         call this%partition%nudge_hybrids(after, density, LARGEST, err)
         turn = matmul(transpose(before), matmul(overlap, after(:, first:last)))
      end associate
      ! To first order, what each bond has of each natural lone pair now.
      do a = 0, 1
         angles(3*a + 1:3*a + 3) = abs(matmul(turn(7 + a, 3*a + 1:3*a + 3), NATURAL))
      end do
      do i = 1, 6
         call check(error, angles(i) > 0.2_dp*LARGEST .and. angles(i) < 1.01_dp*LARGEST, &
                    "a pair was not nudged, or by too much")
         if (allocated(error)) return
         do j = 1, i - 1
            call check(error, abs(angles(i) - angles(j)) > 0.03_dp*LARGEST, &
                       "two pairs were nudged alike")
            if (allocated(error)) return
         end do
      end do
      call this%mol%destroy()
   end subroutine every_pair_is_nudged_by_its_own_angle

   subroutine the_bridge_passes_the_holes_on(error)
      !! Water through the bridge with one hole and none, for which it has to
      !! say who chooses an atom's lone pairs: with none they are all full, and
      !! made natural orbitals they cost 2.5 millihartree
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result
      integer :: holes

      fragment%n_atoms = size(WATER_Z)
      fragment%charge = 0
      fragment%multiplicity = 1
      fragment%nelec = sum(WATER_Z)
      fragment%n_caps = 0
      fragment%element_numbers = WATER_Z
      fragment%coordinates = WATER
      do holes = 0, 1
         call atomic_settings(settings)
         settings%bonding_analysis = "none"
         settings%bonding_adaptation_split = .false.
         settings%bonding_restrict_localization = .false.
         settings%mcscf%orbital_convergence = 1.0e-7_dp
         settings%mcscf%ormas_lone_pair_holes = holes
         call run_czt_mcscf(settings, fragment, result)
         call check(error,.not. result%has_error, result%error%get_message())
         if (allocated(error)) return
         call check(error, result%energy%scf, WATER_REFERENCE(holes), thr=1.0e-9_dp, &
                    message="water through the bridge")
         if (allocated(error)) return
         call result%destroy()
      end do
   end subroutine the_bridge_passes_the_holes_on

   subroutine equivalent_atoms_stay_equivalent(error)
      !! H2O2 with one hole. Hybrids chosen by the energy put 8.2226 electrons
      !! on one oxygen and 8.2299 on the other, 2.9 millihartree lower.
      type(error_type), allocatable, intent(out) :: error

      type(case_t) :: this
      type(casscf_result_t) :: held
      type(error_t) :: err
      real(dp) :: population(4)
      integer :: a, i

      call set_up(this, PEROXIDE_Z, PEROXIDE_SYM, PEROXIDE, "sto-3g", 1, err)
      call optimise(this, .true., held, err)
      call check(error,.not. err%has_error() .and. held%converged, err%get_message())
      if (allocated(error)) return
      do a = 1, 4
         population(a) = sum([(held%dm1(i, i), i=1, size(held%dm1, 1))], &
                             mask=this%partition%home == a)
      end do
      call check(error, population(1), population(2), thr=1.0e-7_dp, &
                 more="electrons on the two oxygens")
      if (allocated(error)) return
      call check(error, population(3), population(4), thr=1.0e-7_dp, &
                 more="electrons on the two hydrogens")
      if (allocated(error)) return
      call check(error, sum(population), 14.0_dp, thr=1.0e-10_dp, more="electrons in all")
      call this%mol%destroy()
   end subroutine equivalent_atoms_stay_equivalent

   subroutine derivatives_against_finite_differences(error)
      !! The gradient and the curvature under the constraint, away from any
      !! stationary point
      !!
      !! The energy is that of the restricted CI solved again after a step and
      !! after the lone pairs have been moved back onto their atoms, so what
      !! follows a parameter, the constraint's multipliers and its own curvature
      !! are all in the difference. With and without the rotations within an atom.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: STEP = 2.0e-3_dp
      type(case_t) :: this
      type(error_t) :: err
      type(orbital_hessian_operator_t), target :: operator
      type(casci_result_t) :: ci
      real(dp), allocatable, target :: a_block(:, :, :, :), b_block(:, :, :, :)
      real(dp), allocatable :: here(:, :), gradient(:, :), along(:), image(:), slope(:)
      real(dp) :: energy(-2:2), first, second
      integer :: rule, j, k

      do rule = 1, 2
         call set_up(this, WATER_Z, WATER_SYM, WATER, "6-31g", 1, err)
         call check(error,.not. err%has_error(), err%get_message())
         if (allocated(error)) return
         this%partition%natural_hybrids = rule == 1
         here = this%space%orbitals
         call this%partition%seat(here, err)
         associate (core => this%space%n_inactive, n => this%space%n_active)
            if (allocated(operator%rows)) deallocate (operator%rows, operator%cols)
            call rotation_parameters(size(here, 2), core, n, operator%rows, operator%cols, &
                                     this%first, n_frozen=core)
            call solve(here, ci)
            call mo_integral_blocks(this%mol, here, core + n, a_block, b_block)
            call fock_from_blocks(this%mol, here, core, n, ci%dm1, ci%dm2, a_block, b_block, &
                                  operator%fock)
            if (allocated(gradient)) deallocate (gradient)
            call orbital_gradient(operator%fock, core, n, gradient, this%first)
            call this%partition%linearise(here, operator%rows, operator%cols, gradient, err)
            call check(error, this%partition%violation, 0.0_dp, thr=1.0e-9_dp, &
                       more="the constraint where the lone pairs were just seated")
            if (allocated(error)) return
            operator%a_block => a_block
            operator%b_block => b_block
            operator%dm1 = ci%dm1
            operator%dm2 = ci%dm2
            operator%n_inactive = core
            operator%n_active = n
            operator%tangent = this%partition%tangent
            operator%bend = this%partition%bend
            operator%free = this%partition%free
            if (allocated(operator%response)) deallocate (operator%response)
            allocate (operator%response)
            call operator%response%prepare(ci%ormas, &
                                           operator%fock%inactive(core + 1:core + n, core + 1:core + n), &
                                           a_block(core + 1:core + n, core + 1:core + n, &
                                                   core + 1:core + n, core + 1:core + n), &
                                           ci%ci_flat, ci%dm1, err)
         end associate
         slope = operator%gradient_along([(gradient(operator%rows(j), operator%cols(j)), &
                                           j=1, size(operator%rows))])
         call check(error, size(slope), merge(36, 40, rule == 1), &
                    "six valence orbitals into six others, and two lone pairs into two bonds")
         if (allocated(error)) return

         along = [(sin(1.7_dp*real(j, dp)), j=1, size(slope))]
         along = along/norm2(along)
         do k = -2, 2
            energy(k) = moved_energy(along*(STEP*real(k, dp)))
         end do
         call check(error,.not. err%has_error(), err%get_message())
         if (allocated(error)) return
         first = (8.0_dp*(energy(1) - energy(-1)) - (energy(2) - energy(-2)))/(12.0_dp*STEP)
         second = (16.0_dp*(energy(1) + energy(-1)) - (energy(2) + energy(-2)) &
                   - 30.0_dp*energy(0))/(12.0_dp*STEP**2)
         call check(error, dot_product(slope, along), first, thr=1.0e-8_dp, &
                    more="the gradient under the constraint")
         if (allocated(error)) return
         allocate (image(size(slope)))
         call operator%apply(along, image, err)
         call check(error, dot_product(along, image), second, thr=1.0e-6_dp, &
                    more="the curvature under the constraint")
         if (allocated(error)) return
         deallocate (image)
         call operator%response%destroy()
         call this%mol%destroy()
      end do

   contains

      subroutine solve(orbitals, state)
         real(dp), intent(in) :: orbitals(:, :)
         type(casci_result_t), intent(out) :: state

         call run_czt_ormas_ci(this%mol, orbitals, this%space%n_inactive, this%space%n_active, &
                               this%n_pairs, this%n_pairs, this%first, this%low, this%high, &
                               state, err, tolerance=1.0e-11_dp)
      end subroutine solve

      function moved_energy(step_taken) result(total)
         real(dp), intent(in) :: step_taken(:)
         real(dp) :: total

         type(casci_result_t) :: state
         real(dp), allocatable :: rotation(:, :), orbitals(:, :)

         call rotation_matrix(operator%kappa_of(step_taken), rotation)
         orbitals = matmul(here, rotation)
         call this%partition%keep(orbitals, err)
         call solve(orbitals, state)
         total = state%energy
      end function moved_energy

   end subroutine derivatives_against_finite_differences

   subroutine confined_analysis_is_the_free_one(error)
      !! H2O2 with one hole through the bridge, its quasi-atomic orbitals
      !! confined to the subspaces and not: `Psi0`, its norm, every row and
      !! every atom's steps are the same. For the lone pairs the energy chooses
      !! the rows are apart by up to 1.1 hartree.
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result
      type(ieda_formation_t) :: table(2)
      integer :: k

      call atomic_settings(settings)
      settings%basis_set = "sto-3g"
      call peroxide_fragment(fragment)
      do k = 1, 2
         settings%bonding_restrict_localization = k == 1
         call run_czt_mcscf(settings, fragment, result)
         call check(error,.not. result%has_error, result%error%get_message())
         if (allocated(error)) return
         call check(error, result%formation_resolution%available, "no resolution was made")
         if (allocated(error)) return
         table(k) = result%formation_resolution
         call result%destroy()
      end do
      call check(error, table(1)%energy_no_sharing, table(2)%energy_no_sharing, thr=1.0e-8_dp, &
                 more="E(Psi0)")
      if (allocated(error)) return
      call check(error, table(1)%neutral_weight, table(2)%neutral_weight, thr=1.0e-8_dp, &
                 more="the norm Psi0 keeps")
      if (allocated(error)) return
      call check(error, maxval(abs(table(1)%rows - table(2)%rows)), 0.0_dp, &
                 thr=1.0e-8_dp, more="the rows")
      if (allocated(error)) return
      call check(error, maxval(abs(table(1)%atom_steps - table(2)%atom_steps)), 0.0_dp, &
                 thr=1.0e-8_dp, more="the steps of each atom")
   end subroutine confined_analysis_is_the_free_one

   subroutine atomic_settings(settings)
      type(cuest_scf_settings_t), intent(out) :: settings

      settings%basis_set = "6-31g"
      settings%max_iter = 200
      settings%energy_tol = 1.0e-12_dp
      settings%bonding_analysis = "gms_quao"
      settings%bonding_adaptation_split = .true.
      settings%bonding_restrict_localization = .true.
      settings%mcscf%full_valence = .true.
      settings%mcscf%optimize_orbitals = .true.
      settings%mcscf%freeze_core = .true.
      settings%mcscf%ormas_lone_pair_holes = 1
      settings%mcscf%ormas_atomic_partition = .true.
   end subroutine atomic_settings

   subroutine peroxide_fragment(fragment)
      type(physical_fragment_t), intent(out) :: fragment

      fragment%n_atoms = size(PEROXIDE_Z)
      fragment%charge = 0
      fragment%multiplicity = 1
      fragment%nelec = sum(PEROXIDE_Z)
      fragment%n_caps = 0
      fragment%element_numbers = PEROXIDE_Z
      fragment%coordinates = PEROXIDE
   end subroutine peroxide_fragment

   subroutine what_is_not_implemented_is_refused(error)
      !! By name, for a session that comes to the bridge without a deck
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result
      character(len=16) :: says
      integer :: k

      call peroxide_fragment(fragment)
      do k = 1, 4
         call atomic_settings(settings)
         settings%basis_set = "sto-3g"
         select case (k)
         case (1)
            settings%mcscf%freeze_core = .false.
            says = "freeze_core"
         case (2)
            settings%mcscf%optimize_orbitals = .false.
            settings%mcscf%freeze_core = .false.
            says = "CASCI"
         case (3)
            settings%mcscf%ormas_lone_pair_holes = -1
            settings%bonding_restrict_localization = .false.
            says = "lone_pair_holes"
         case (4)
            ! Frozen, and not all of it, so the count is what to give.
            settings%mcscf%n_frozen_core = 1
            says = "n_frozen_core: 2"
         end select
         call result%destroy()
         call run_czt_mcscf(settings, fragment, result)
         call check(error, result%has_error .and. &
                    index(result%error%get_message(), "lone_pair_partition") > 0 .and. &
                    index(result%error%get_message(), trim(says)) > 0, &
                    "a refusal should name "//trim(says)//": "//result%error%get_message())
         if (allocated(error)) return
      end do
   end subroutine what_is_not_implemented_is_refused

end module test_mqc_atomic_partition

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_atomic_partition, only: collect_mqc_atomic_partition_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_atomic_partition", collect_mqc_atomic_partition_tests)]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if
end program tester
