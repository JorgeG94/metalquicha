!! The orbital gradient, and the optimisation that drives it to zero
module test_mqc_mcscf
   !! CASSCF is CASCI with the orbitals allowed to move. What has to be right is
   !! the derivative of the energy with respect to moving them, and there is
   !! exactly one way to establish that without circularity: differentiate the
   !! energy numerically and compare.
   !!
   !! **The finite-difference test is the load-bearing one here.** Everything
   !! else -- that the optimiser converges, that it reaches PySCF's energy --
   !! can be true of a subtly wrong gradient, because an optimiser will happily
   !! find a stationary point of whatever function its gradient actually
   !! describes. And a gradient with the wrong *sign* does not look like a sign
   !! error; it looks like a convergence problem, and gets diagnosed as one for
   !! a long time. That sign was in fact wrong when this was first written, and
   !! this is what caught it.
   !!
   !! The reference SCFs run to 1e-12 in the energy and 1e-10 in the density,
   !! matching the rest of the suite. An earlier version asked for 1e-13, which
   !! on a -75 hartree energy is 1.3e-15 relative -- the last bit of a double --
   !! and the threaded Fock builds are not bit-reproducible, so it reached it
   !! only sometimes. The result was a test that passed four, five or six of its
   !! six cases depending on the run. Nothing downstream needs those digits:
   !! the energies here are compared at 1e-9.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use pic_blas_interfaces, only: pic_gemm
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_czt_integrals, only: czt_molecule_t, build_czt_molecule
   use mqc_czt_rhf, only: rhf_result_t, run_czt_rhf
   use mqc_czt_casci, only: run_czt_casci, casci_result_t, &
                            run_czt_ormas_ci
   use mqc_ormas_space, only: ormas_space_t, build_ormas_space
   use mqc_ormas_ci, only: ormas_density_matrices
   use mqc_czt_orbital_file, only: write_orbital_file, read_orbital_file
   use mqc_ormas_coupled, only: coupled_step_t, coupled_newton_step, coupled_softest_mode, &
                                rotating_orbitals_t
   use mqc_ormas_response, only: ormas_response_t
   use mqc_ormas_product, only: ormas_workspace_bytes
   use mqc_ormas_memory, only: ormas_memory_t, plan_ormas_memory, keep_ormas_plan, &
                               drop_ormas_plan
   use mqc_memory, only: set_memory_budget
   use mqc_czt_bonding, only: solve_in_partition, valence_wavefunction_t
   use mqc_determinants, only: link_table_t, build_link_table
   use mqc_rdm, only: active_space_rdms
   use mqc_czt_mcscf, only: energy_noise, goes_down, next_trust, hessian_buffer_bytes, &
                            threads_that_fit
   use mqc_czt_mcscf, only: mcscf_fock_t, generalized_fock, orbital_gradient, &
                            rotation_matrix, is_redundant, run_czt_casscf, &
                            casscf_result_t, rotation_parameters, orbital_hessian, &
                            orbital_hessian_operator_t, mo_integral_blocks, &
                            fock_from_blocks, softest_rotation, casscf_shortfall
   use pic_lapack_interfaces, only: pic_syev
   use mqc_config_types, only: mqc_config_t
   use mqc_json_config_reader, only: read_json_config_file
   use mqc_config_adapter, only: driver_config_t, config_to_driver
   use mqc_method_base, only: qc_method_t
   use mqc_method_factory, only: create_method
   use mqc_physical_fragment, only: physical_fragment_t
   use mqc_result_types, only: calculation_result_t
   implicit none
   private

   public :: collect_mqc_mcscf_tests

   real(dp), parameter :: WATER(3, 3) = reshape( &
                          [0.0_dp, 0.0_dp, 0.0_dp, &
                           0.0_dp, -1.4308_dp, 1.1078_dp, &
                           0.0_dp, 1.4308_dp, 1.1078_dp], [3, 3])
   integer, parameter :: WATER_Z(3) = [8, 1, 1]
   character(len=2), parameter :: WATER_SYM(3) = ["O ", "H ", "H "]

   real(dp), parameter :: NITROGEN(3, 2) = reshape( &
                          [0.0_dp, 0.0_dp, -1.0371_dp, &
                           0.0_dp, 0.0_dp, 1.0371_dp], [3, 2])
   real(dp), parameter :: N2_STRETCHED(3, 2) = reshape( &
                          [0.0_dp, 0.0_dp, 0.0_dp, &
                           0.0_dp, 0.0_dp, 3.0235617993_dp], [3, 2])   !! 1.6 Angstrom
   integer, parameter :: NITROGEN_Z(2) = [7, 7]
   character(len=2), parameter :: NITROGEN_SYM(2) = ["N ", "N "]

   real(dp), parameter :: NITROGEN_BY_H2(3, 3) = reshape( &
                          [0.0_dp, 0.0_dp, 0.0_dp, &
                           0.0_dp, -0.75_dp, 3.0_dp, &
                           0.0_dp, 0.75_dp, 3.0_dp], [3, 3])
   real(dp), parameter :: OXYGEN(3, 2) = reshape( &
                          [0.0_dp, 0.0_dp, -1.141_dp, &
                           0.0_dp, 0.0_dp, 1.141_dp], [3, 2])
   character(len=*), parameter :: OXYGEN_MOLECULE = &
                                  '"symbols": ["O", "O"], '// &
                                  '"geometry": [0.0, 0.0, -1.141, 0.0, 0.0, 1.141], '// &
                                  '"molecular_charge": 0, "molecular_multiplicity": 1'
   character(len=*), parameter :: OXYGEN_ORMAS = '"subspaces": [1, 6], '// &
                                  '"min_electrons": [6, 0], "max_electrons": [8, 2]'

   character(len=*), parameter :: DECK = "test_mcscf_deck_scratch.json"
      !! Where the end-to-end cases write the input they then read back

   type, extends(rotating_orbitals_t) :: made_up_orbitals_t
      !! Three rotations of three active orbitals: 1 with 2, 1 with 3, and one
      !! with an orbital outside, which alone reaches the CI
      real(dp) :: coupling = 0.0_dp
         !! Hartree per radian, of the last rotation to the excitation 1 to 3
   contains
      procedure :: apply => made_up_apply
      procedure :: integral_change => made_up_integral_change
      procedure :: density_gradient => made_up_density_gradient
      procedure :: active_pairs => made_up_active_pairs
   end type made_up_orbitals_t

contains

   subroutine collect_mqc_mcscf_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("rotation_is_orthogonal", test_rotation), &
                  new_unittest("redundant_blocks_are_excluded", test_redundant), &
                  new_unittest("gradient_against_finite_differences", test_gradient), &
                  new_unittest("restricted_gradient_against_finite_differences", &
                               test_restricted_gradient), &
                  new_unittest("hessian_against_finite_differences", test_hessian), &
                  new_unittest("restricted_hessian_against_finite_differences", &
                               test_restricted_hessian), &
                  new_unittest("coupled_hessian_against_finite_differences", &
                               test_coupled_hessian), &
                  new_unittest("a_symmetric_guess_does_not_trap_the_optimiser", &
                               test_symmetric_guess), &
                  new_unittest("nitrogen_casscf_against_pyscf", test_nitrogen), &
                  new_unittest("restricted_space_optimisation", test_ormas_scf), &
                  new_unittest("open_windows_reach_the_minimum", test_open_windows), &
                  new_unittest("signs_do_not_choose_the_minimum", test_signs), &
                  new_unittest("a_frozen_core_stays_where_it_was", test_frozen_core), &
                  new_unittest("a_stopped_run_goes_on_from_its_file", test_checkpoint), &
                  new_unittest("a_file_of_another_kind_is_refused", test_checkpoint_refusals), &
                  new_unittest("a_small_budget_is_kept_to", test_small_budget), &
                  new_unittest("another_partition_is_solved_in", test_solve_in_partition), &
                  new_unittest("windows_wide_open_are_a_casscf", test_wide_windows), &
                  new_unittest("a_slow_restricted_ci_gets_there", test_slow_ci), &
                  new_unittest("the_lowest_curvature_is_found", test_softest_rotation), &
                  new_unittest("the_coupled_step_against_solved_responses", test_coupled_step), &
                  new_unittest("a_state_above_another_has_no_curvature", test_excited_state), &
                  new_unittest("a_state_below_shows_in_a_rotation_alone", test_state_below), &
                  new_unittest("rounding_does_not_choose_a_mode", test_rounding), &
                  new_unittest("a_shortfall_says_what_happened", test_shortfall), &
                  new_unittest("a_step_lost_in_rounding_is_taken", test_lost_in_rounding), &
                  new_unittest("a_step_lost_in_held_angles_is_taken", test_lost_in_held_angles), &
                  new_unittest("the_hessian_buffers_by_hand", test_hessian_buffers), &
                  new_unittest("water_casscf_against_pyscf", test_water), &
                  new_unittest("casscf_improves_on_casci", test_variational), &
                  new_unittest("a_deck_asking_for_casscf_gets_one", test_deck_casscf), &
                  new_unittest("a_deck_asking_for_casci_gets_one", test_deck_casci), &
                  new_unittest("a_deck_asking_for_ormas_scf_gets_one", test_deck_ormas_scf), &
                  new_unittest("open_windows_return_the_singlet_asked_for", &
                               test_deck_ormas_scf_singlet), &
                  new_unittest("open_windows_follow_a_state_above_another_spin", &
                               test_deck_ormas_scf_triplet), &
                  new_unittest("a_failed_ormas_scf_deck_has_no_energy", &
                               test_deck_ormas_scf_refused), &
                  new_unittest("zero_macro_iterations_is_refused", test_zero_macro_iterations) &
                  ]
   end subroutine collect_mqc_mcscf_tests

   subroutine test_zero_macro_iterations(error)
      !! A CASSCF asked for no macro-iterations refuses instead of reporting
      !!
      !! `keywords.mcscf.max_macro_iter` reaches `run_czt_casscf` unchecked
      !! -- the schema allow-lists the key without a range -- and a zero used to
      !! skip the macro loop entirely. The assembly afterwards then read the
      !! gradient norm, which the loop assigns, and the density matrices, which
      !! it allocates: an undefined value and two unallocated arrays reported as
      !! a result. Refusing is the only honest answer, since a run with no
      !! macro-iterations has no optimised orbitals to describe.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(casscf_result_t) :: cas
      type(error_t) :: err

      call build_czt_molecule(WATER_Z, WATER_SYM, WATER, "sto-3g", mol, err)
      call check(error,.not. err%has_error(), "the molecule should build")
      if (allocated(error)) return

      call run_czt_rhf(mol, 10, 300, 1.0e-12_dp, 1.0e-10_dp, .false., scf, err)
      call check(error, scf%converged, "the reference SCF should converge")
      if (allocated(error)) return

      call run_czt_casscf(mol, scf%orbitals, 3, 4, 2, 2, cas, err, &
                          max_iterations=0, verbose=.false.)
      call check(error, err%has_error(), &
                 "max_macro_iter = 0 should be refused, not reported on")
      if (allocated(error)) return
      call err%clear()

      call mol%destroy()
   end subroutine test_zero_macro_iterations

   subroutine test_rotation(error)
      !! `exp(kappa)` is orthogonal, for small and for large steps
      !!
      !! This is the reason orbital changes are parametrised as an exponential
      !! rather than added directly: an orthogonal transformation of orthonormal
      !! orbitals is orthonormal whatever the step size, so a bad step is never
      !! an invalid one and nothing has to be reorthogonalised afterwards. The
      !! large-angle case is the one that matters -- a truncated series would
      !! pass the small one and quietly fail here.
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: kappa(5, 5)
      real(dp), allocatable :: rotation(:, :), product(:, :)
      integer :: i, j, case_index
      real(dp), parameter :: SIZES(3) = [1.0e-6_dp, 0.2_dp, 3.0_dp]

      do case_index = 1, 3
         kappa = 0.0_dp
         do j = 1, 5
            do i = j + 1, 5
               kappa(i, j) = SIZES(case_index)/real(i + j, dp)
               kappa(j, i) = -kappa(i, j)
            end do
         end do

         call rotation_matrix(kappa, rotation)
         allocate (product(5, 5))
         call pic_gemm(rotation, rotation, product, transa="T")
         do i = 1, 5
            product(i, i) = product(i, i) - 1.0_dp
         end do
         call check(error, maxval(abs(product)) < 1.0e-13_dp, &
                    "the rotation should be orthogonal whatever the step size")
         deallocate (product, rotation)
         if (allocated(error)) return
      end do
   end subroutine test_rotation

   subroutine test_redundant(error)
      !! Rotations that change nothing are recognised as such
      type(error_type), allocatable, intent(out) :: error

      ! Two inactive, two active, two virtual: orbitals 1-2, 3-4, 5-6.
      call check(error, is_redundant(1, 2, 2, 2), "inactive with inactive")
      if (allocated(error)) return
      call check(error, is_redundant(3, 4, 2, 2), "active with active, in a "// &
                 "complete active space")
      if (allocated(error)) return
      call check(error, is_redundant(5, 6, 2, 2), "virtual with virtual")
      if (allocated(error)) return
      call check(error,.not. is_redundant(3, 1, 2, 2), "active with inactive")
      if (allocated(error)) return
      call check(error,.not. is_redundant(5, 1, 2, 2), "virtual with inactive")
      if (allocated(error)) return
      call check(error,.not. is_redundant(5, 3, 2, 2), "virtual with active")
      if (allocated(error)) return

      ! Now restrict the occupations. Four active orbitals -- 3, 4, 5, 6 -- cut
      ! into two subspaces at active positions 1 and 3, so orbitals 3-4 and 5-6.
      !
      ! Within a subspace the wave function still reaches every arrangement, so
      ! mixing two of them changes nothing. Across the boundary it does not, and
      ! the rotation becomes a real parameter -- which is the whole reason a
      ! CASSCF cannot be pointed at a restricted space unaltered.
      call check(error, is_redundant(3, 4, 2, 4, [1, 3]), &
                 "two active orbitals inside one subspace")
      if (allocated(error)) return
      call check(error, is_redundant(5, 6, 2, 4, [1, 3]), &
                 "two active orbitals inside the other")
      if (allocated(error)) return
      call check(error,.not. is_redundant(3, 5, 2, 4, [1, 3]), &
                 "two active orbitals either side of a subspace boundary")
      if (allocated(error)) return
      call check(error,.not. is_redundant(4, 5, 2, 4, [1, 3]), &
                 "and again across the boundary")
      if (allocated(error)) return

      ! One subspace covering everything is a complete active space, and has to
      ! agree with the answer given when no partition is mentioned at all.
      call check(error, is_redundant(3, 6, 2, 4, [1]), &
                 "one subspace is a complete active space")
      if (allocated(error)) return
      call check(error, is_redundant(3, 6, 2, 4), &
                 "as is saying nothing about subspaces")
      if (allocated(error)) return

      ! The partition says nothing about the other blocks: an active orbital
      ! still rotates freely against an inactive or a virtual one.
      call check(error,.not. is_redundant(3, 1, 2, 4, [1, 3]), &
                 "active with inactive, restricted or not")
      if (allocated(error)) return
      ! A subspace held full is inactive in all but name, and one held empty
      ! virtual.
      call check(error, is_redundant(3, 1, 2, 4, [1, 3], [2, -1]) .and. &
                 .not. is_redundant(3, 5, 2, 4, [1, 3], [2, -1]) .and. &
                 .not. is_redundant(3, 7, 2, 4, [1, 3], [2, -1]) .and. &
                 .not. is_redundant(5, 1, 2, 4, [1, 3], [2, -1]), &
                 "a full subspace with the inactive orbitals")
      if (allocated(error)) return
      call check(error, is_redundant(7, 5, 2, 4, [1, 3], [-1, 0]) .and. &
                 .not. is_redundant(5, 3, 2, 4, [1, 3], [-1, 0]), &
                 "an empty subspace with the virtual orbitals")
      if (allocated(error)) return

      call check(error, is_redundant(1, 2, 2, 4, [1, 3]), &
                 "and inactive with inactive is still redundant")
   end subroutine test_redundant

   subroutine test_restricted_gradient(error)
      !! The active-active gradient of a restricted space, differenced
      !!
      !! This is the block that does not exist in a complete active space, so
      !! nothing above tests it: rotate two active orbitals into each other
      !! there and the energy does not move. Restrict the occupations and it
      !! does, and the analytic gradient has to say by how much.
      !!
      !! Worth differencing rather than reasoning about, because the mistake it
      !! catches is arithmetic rather than structural. Every expression here was
      !! written for a pair with one index outside the active space; used on a
      !! pair with both inside, a term can be counted from each end and come out
      !! twice. That is exactly a factor of two on one block of the gradient,
      !! which no bound and no trace would notice, and which GAMESS carried for
      !! years in the same place.
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(casci_result_t) :: ci
      type(mcscf_fock_t) :: fock
      type(ormas_space_t) :: space
      type(error_t) :: err
      real(dp), allocatable :: dm1(:, :), dm2(:, :, :, :), gradient(:, :)
      real(dp), allocatable :: start(:, :), moved(:, :), kappa(:, :), rotation(:, :)
      real(dp) :: plus, minus, difference
      integer :: n_ao, n_mo, i, j, pair
      integer, parameter :: N_INACTIVE = 3, N_ACTIVE = 4
      ! Active orbitals 4-7; two subspaces, so 4-5 and 6-7.
      integer, parameter :: SUBSPACES(2) = [1, 3]
      integer, parameter :: MIN_E(2) = [3, 0], MAX_E(2) = [4, 1]
      ! Pairs straddling the boundary, which is where the new gradient lives.
      integer, parameter :: LEFT(3) = [6, 7, 7], RIGHT(3) = [4, 4, 5]
      real(dp), parameter :: STEP = 1.0e-4_dp

      call build_czt_molecule(WATER_Z, WATER_SYM, WATER, "sto-3g", mol, err)
      call run_czt_rhf(mol, 10, 300, 1.0e-12_dp, 1.0e-10_dp, .false., scf, err)
      call check(error, scf%converged, "the SCF should converge")
      if (allocated(error)) return
      n_ao = size(scf%orbitals, 1)
      n_mo = size(scf%orbitals, 2)

      ! Away from the SCF solution, for the reason `test_gradient` gives.
      allocate (start(n_ao, n_mo), moved(n_ao, n_mo), kappa(n_mo, n_mo))
      kappa = 0.0_dp
      do j = 1, n_mo
         do i = j + 1, n_mo
            kappa(i, j) = 0.12_dp/real(i + j, dp)
            kappa(j, i) = -kappa(i, j)
         end do
      end do
      call rotation_matrix(kappa, rotation)
      call pic_gemm(scf%orbitals, rotation, start)
      deallocate (rotation)

      call build_ormas_space(SUBSPACES, N_ACTIVE, 2, 2, MIN_E, MAX_E, space, err)
      call check(error,.not. err%has_error(), "the partition should build")
      if (allocated(error)) return
      ! It has to restrict *hard*. A mild restriction leaves the space nearly
      ! complete, the active-active rotations nearly redundant, and their
      ! gradient down at 1e-5 where there is little left to difference against.
      ! At most one electron above the first subspace leaves 9 of the 36
      ! determinants and a gradient worth measuring.
      call check(error, space%n_determinants == 9, &
                 "the partition should keep 9 of the 36 determinants")
      if (allocated(error)) return

      call run_czt_ormas_ci(mol, start, N_INACTIVE, N_ACTIVE, 2, 2, SUBSPACES, &
                            MIN_E, MAX_E, ci, err, tolerance=1.0e-12_dp)
      call ormas_density_matrices(space, ci%ci_flat, dm1, dm2, err)
      call generalized_fock(mol, start, N_INACTIVE, N_ACTIVE, dm1, dm2, fock, err)
      call orbital_gradient(fock, N_INACTIVE, N_ACTIVE, gradient, SUBSPACES)
      call check(error,.not. err%has_error(), "the gradient should build")
      if (allocated(error)) return

      do pair = 1, 3
         ! Non-vacuous: these come out between 6e-5 and 2e-3, so a term counted
         ! twice would miss by hundreds of times the tolerance below.
         call check(error, abs(gradient(LEFT(pair), RIGHT(pair))) > 1.0e-5_dp, &
                    "a rotation across a subspace boundary should have a gradient "// &
                    "worth differencing")
         if (allocated(error)) return

         kappa = 0.0_dp
         kappa(LEFT(pair), RIGHT(pair)) = STEP
         kappa(RIGHT(pair), LEFT(pair)) = -STEP
         call rotation_matrix(kappa, rotation)
         call pic_gemm(start, rotation, moved)
         call run_czt_ormas_ci(mol, moved, N_INACTIVE, N_ACTIVE, 2, 2, SUBSPACES, &
                               MIN_E, MAX_E, ci, err, tolerance=1.0e-12_dp)
         plus = ci%energy
         deallocate (rotation)

         kappa = -kappa
         call rotation_matrix(kappa, rotation)
         call pic_gemm(start, rotation, moved)
         call run_czt_ormas_ci(mol, moved, N_INACTIVE, N_ACTIVE, 2, 2, SUBSPACES, &
                               MIN_E, MAX_E, ci, err, tolerance=1.0e-12_dp)
         minus = ci%energy
         deallocate (rotation)

         difference = (plus - minus)/(2.0_dp*STEP)
         call check(error, abs(gradient(LEFT(pair), RIGHT(pair)) - difference) &
                    < 1.0e-7_dp, "the analytic active-active gradient should equal "// &
                    "the numerical derivative of the restricted CI energy")
         if (allocated(error)) return
      end do

      ! Inside a subspace the space is complete again, so those rotations are
      ! still flat and the optimiser is still right to skip them.
      call check(error, abs(gradient(5, 4)) < 1.0e-14_dp, &
                 "two active orbitals inside one subspace should have no gradient")
      if (allocated(error)) return
      call check(error, abs(gradient(7, 6)) < 1.0e-14_dp, &
                 "and the same inside the other")
      if (allocated(error)) return
      call check(error, maxval(abs(gradient + transpose(gradient))) < 1.0e-12_dp, &
                 "the gradient should be antisymmetric")

      call space%destroy()
      call mol%destroy()
   end subroutine test_restricted_gradient

   subroutine test_gradient(error)
      !! The analytic gradient against central differences of the CASCI energy
      !!
      !! The orbitals are rotated away from the SCF solution first, on purpose.
      !! At the Hartree-Fock orbitals several blocks of the gradient are already
      !! stationary and come out at 1e-15, which agrees with a finite difference
      !! of zero no matter what the sign convention is -- so testing there would
      !! establish nothing about the thing most likely to be wrong.
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(casci_result_t) :: ci
      type(mcscf_fock_t) :: fock
      type(link_table_t) :: alpha, beta
      type(error_t) :: err
      real(dp), allocatable :: dm1(:, :), dm2(:, :, :, :), gradient(:, :)
      real(dp), allocatable :: start(:, :), moved(:, :), kappa(:, :), rotation(:, :)
      real(dp) :: plus, minus, difference
      integer :: n_ao, n_mo, i, j, pair
      integer, parameter :: N_INACTIVE = 3, N_ACTIVE = 4
      integer, parameter :: LEFT(4) = [4, 5, 6, 7], RIGHT(4) = [1, 2, 3, 1]
      real(dp), parameter :: STEP = 1.0e-4_dp

      call build_czt_molecule(WATER_Z, WATER_SYM, WATER, "sto-3g", mol, err)
      call run_czt_rhf(mol, 10, 300, 1.0e-12_dp, 1.0e-10_dp, .false., scf, err)
      call check(error, scf%converged, "the SCF should converge")
      if (allocated(error)) return
      n_ao = size(scf%orbitals, 1)
      n_mo = size(scf%orbitals, 2)

      allocate (start(n_ao, n_mo), moved(n_ao, n_mo), kappa(n_mo, n_mo))
      kappa = 0.0_dp
      do j = 1, n_mo
         do i = j + 1, n_mo
            kappa(i, j) = 0.03_dp/real(i + j, dp)
            kappa(j, i) = -kappa(i, j)
         end do
      end do
      call rotation_matrix(kappa, rotation)
      call pic_gemm(scf%orbitals, rotation, start)
      deallocate (rotation)

      call run_czt_casci(mol, start, N_INACTIVE, N_ACTIVE, 2, 2, ci, err, &
                         tolerance=1.0e-12_dp)
      call build_link_table(N_ACTIVE, 2, alpha, err)
      call build_link_table(N_ACTIVE, 2, beta, err)
      call active_space_rdms(ci%ci_vector, alpha, beta, dm1, dm2, err)
      call generalized_fock(mol, start, N_INACTIVE, N_ACTIVE, dm1, dm2, fock, err)
      call orbital_gradient(fock, N_INACTIVE, N_ACTIVE, gradient)
      call check(error,.not. err%has_error(), "the gradient should build")
      if (allocated(error)) return

      ! Something must actually be non-zero, or the comparison below is vacuous.
      call check(error, maxval(abs(gradient)) > 1.0e-3_dp, &
                 "the rotated orbitals should have a gradient worth differencing")
      if (allocated(error)) return

      do pair = 1, 4
         kappa = 0.0_dp
         kappa(LEFT(pair), RIGHT(pair)) = STEP
         kappa(RIGHT(pair), LEFT(pair)) = -STEP
         call rotation_matrix(kappa, rotation)
         call pic_gemm(start, rotation, moved)
         call run_czt_casci(mol, moved, N_INACTIVE, N_ACTIVE, 2, 2, ci, err, &
                            tolerance=1.0e-12_dp)
         plus = ci%energy
         deallocate (rotation)

         kappa = -kappa
         call rotation_matrix(kappa, rotation)
         call pic_gemm(start, rotation, moved)
         call run_czt_casci(mol, moved, N_INACTIVE, N_ACTIVE, 2, 2, ci, err, &
                            tolerance=1.0e-12_dp)
         minus = ci%energy
         deallocate (rotation)

         difference = (plus - minus)/(2.0_dp*STEP)
         ! A central difference with this step carries a truncation error of
         ! order STEP squared, so 1e-7 is the tightest this can be asked for.
         call check(error, abs(gradient(LEFT(pair), RIGHT(pair)) - difference) &
                    < 1.0e-7_dp, "the analytic gradient should equal the numerical "// &
                    "derivative of the CASCI energy")
         if (allocated(error)) return
      end do

      ! And the redundant directions really are flat.
      call check(error, abs(gradient(6, 5)) < 1.0e-14_dp, &
                 "a rotation between two active orbitals should have no gradient")
      if (allocated(error)) return
      call check(error, maxval(abs(gradient + transpose(gradient))) < 1.0e-12_dp, &
                 "the gradient should be antisymmetric")

      call alpha%destroy()
      call beta%destroy()
      call mol%destroy()
   end subroutine test_gradient

   subroutine run_casscf(atomic_numbers, symbols, coordinates, basis, n_electrons, &
                         n_inactive, n_active, n_alpha, n_beta, cycles, &
                         casci_energy, result, err, ok, gradient_tol, &
                         subspaces, min_electrons, max_electrons, kick)
      !! An SCF, a CASCI on its orbitals, then a CASSCF from the same start
      integer, intent(in) :: atomic_numbers(:)
      character(len=*), intent(in) :: symbols(:)
      real(dp), intent(in) :: coordinates(:, :)
      character(len=*), intent(in) :: basis
      integer, intent(in) :: n_electrons, n_inactive, n_active, n_alpha, n_beta, cycles
      real(dp), intent(in), optional :: gradient_tol
      integer, intent(in), optional :: subspaces(:), min_electrons(:), max_electrons(:)
         !! A restricted space. `casci_energy` then comes back as the restricted
         !! CI on the reference orbitals, which is what the optimisation has to
         !! beat.
      real(dp), intent(in), optional :: kick
         !! Rotate the reference orbitals by this angle before optimising, which
         !! is how a case is asked whether its answer depended on the symmetry
         !! of the guess. `casci_energy` still refers to the unrotated
         !! orbitals.
      real(dp), intent(out) :: casci_energy
      type(casscf_result_t), intent(out) :: result
      type(error_t), intent(inout) :: err
      logical, intent(out) :: ok

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(casci_result_t) :: ci
      real(dp), allocatable :: start(:, :), rotation(:, :), kappa(:, :)
      real(dp) :: threshold
      integer :: i, j, n_mo

      ok = .false.
      casci_energy = 0.0_dp
      call build_czt_molecule(atomic_numbers, symbols, coordinates, basis, mol, err)
      call run_czt_rhf(mol, n_electrons, 300, 1.0e-12_dp, 1.0e-10_dp, .false., &
                       scf, err)
      if (err%has_error() .or. .not. scf%converged) return
      if (present(subspaces)) then
         call run_czt_ormas_ci(mol, scf%orbitals, n_inactive, n_active, n_alpha, &
                               n_beta, subspaces, min_electrons, max_electrons, &
                               ci, err, tolerance=1.0e-12_dp)
      else
         call run_czt_casci(mol, scf%orbitals, n_inactive, n_active, n_alpha, n_beta, &
                            ci, err, tolerance=1.0e-12_dp)
      end if
      if (err%has_error()) return
      casci_energy = ci%energy

      n_mo = size(scf%orbitals, 2)
      allocate (start(size(scf%orbitals, 1), n_mo))
      start = scf%orbitals
      if (present(kick)) then
         allocate (kappa(n_mo, n_mo))
         kappa = 0.0_dp
         do j = 1, n_mo
            do i = j + 1, n_mo
               kappa(i, j) = kick/real(i + j, dp)
               kappa(j, i) = -kappa(i, j)
            end do
         end do
         call rotation_matrix(kappa, rotation)
         call pic_gemm(scf%orbitals, rotation, start)
      end if

      threshold = 1.0e-6_dp
      if (present(gradient_tol)) threshold = gradient_tol
      if (present(subspaces)) then
         call run_czt_casscf(mol, start, n_inactive, n_active, n_alpha, &
                             n_beta, result, err, max_iterations=cycles, &
                             gradient_tol=threshold, subspaces=subspaces, &
                             min_electrons=min_electrons, &
                             max_electrons=max_electrons)
      else
         call run_czt_casscf(mol, start, n_inactive, n_active, n_alpha, &
                             n_beta, result, err, max_iterations=cycles, &
                             gradient_tol=threshold)
      end if
      ok = .not. err%has_error()
      call mol%destroy()
   end subroutine run_casscf

   subroutine test_ormas_scf(error)
      !! Optimising orbitals for a restricted space, bracketed from both sides
      !!
      !! There is no external number for this one, and it does not need one:
      !! two inequalities pin it, and each catches a different way of getting
      !! the active-active rotations wrong.
      !!
      !! It has to come out **below** the same restricted space solved on the
      !! reference orbitals, because that is what optimising them buys. Treat
      !! the new rotations as redundant and the optimiser has nothing to move
      !! that the CI has not already used, so it stops at that number instead.
      !!
      !! And **above** the complete active space over the same orbitals,
      !! because the restricted space is a subset of it and cannot reach a lower
      !! energy however well its orbitals are chosen. Let a rotation through
      !! that should have stayed redundant, or double-count a term, and this is
      !! the side that breaks.
      type(error_type), allocatable, intent(out) :: error
      type(casscf_result_t) :: restricted, complete
      real(dp) :: fixed_orbitals
      type(error_t) :: err
      logical :: ok

      ! Six electrons in six orbitals, cut so that at most two are promoted out
      ! of the lower three -- singles and doubles.
      call run_casscf(NITROGEN_Z, NITROGEN_SYM, NITROGEN, "cc-pvdz", 14, 4, 6, 3, 3, &
                      300, fixed_orbitals, restricted, err, ok, &
                      subspaces=[1, 4], min_electrons=[4, 0], max_electrons=[6, 2])
      call check(error, ok, "the restricted optimisation should run")
      if (allocated(error)) return

      call check(error, restricted%gradient_norm < 1.0e-5_dp, &
                 "and reach a stationary point")
      if (allocated(error)) return

      call check(error, restricted%energy < fixed_orbitals - 1.0e-6_dp, &
                 "optimising the orbitals must beat the same space on the "// &
                 "reference orbitals")
      if (allocated(error)) return

      call run_casscf(NITROGEN_Z, NITROGEN_SYM, NITROGEN, "cc-pvdz", 14, 4, 6, 3, 3, &
                      300, fixed_orbitals, complete, err, ok)
      call check(error, ok, "the complete-space optimisation should run")
      if (allocated(error)) return

      call check(error, restricted%energy > complete%energy + 1.0e-6_dp, &
                 "and must not beat the complete space that contains it")
   end subroutine test_ormas_scf

   subroutine test_open_windows(error)
      !! An ORMAS-SCF whose windows let an electron change subspace
      !!
      !! The excitation the window allows does nearly what rotating the two
      !! subspaces into one another does, so the orbital step has to carry the
      !! CI vector's response. Without it N2 crept, and stopped a tenth of a
      !! millihartree short after the hundred iterations a deck allows; water
      !! in 6-31G sat on a saddle for a thousand and took 2300 in all.
      !!
      !! The references are `tools/ormas_reference/ormas_scf_reference.py`'s: the
      !! same energy minimised by BFGS over PySCF's full CI, from several
      !! starts. Two starts are asked for here too, the second with no symmetry.
      type(error_type), allocatable, intent(out) :: error
      type(casscf_result_t) :: result
      real(dp) :: fixed_orbitals
      type(error_t) :: err
      logical :: ok
      integer :: start

      real(dp), parameter :: N2_REFERENCE = -107.541409650819_dp
      real(dp), parameter :: WATER_REFERENCE = -76.038635064087_dp
      real(dp), parameter :: KICK(2) = [0.0_dp, 0.4_dp]
      real(dp), parameter :: REACHED(3, 3) = reshape( &
                             [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.43_dp, 1.11_dp, &
                              0.0_dp, -1.43_dp, 1.11_dp], [3, 3])

      do start = 1, 2
         call run_casscf(NITROGEN_Z, NITROGEN_SYM, N2_STRETCHED, "sto-3g", 14, 2, 8, 5, 5, &
                         60, fixed_orbitals, result, err, ok, kick=KICK(start), &
                         subspaces=[1, 2], min_electrons=[1, 8], max_electrons=[2, 9])
         call check(error, ok, "the optimisation of N2 should run: "// &
                    err%get_message())
         if (allocated(error)) return
         call check(error, result%converged, "N2 should reach the threshold")
         if (allocated(error)) return
         call check(error, result%energy < fixed_orbitals - 1.0e-4_dp, &
                    "and end below the same space on the reference orbitals")
         if (allocated(error)) return
         call check(error, result%energy, N2_REFERENCE, thr=1.0e-9_dp, &
                    message="N2 with one hole against the brute-force minimum")
         if (allocated(error)) return
         ! 350 or so from either start; 3267 with a CI response solved for
         ! every product with the orbital Hessian.
         call check(error, result%ci_products > 0 .and. result%ci_products < 800, &
                    "N2 took more products of the CI Hamiltonian than its orbitals are "// &
                    "worth")
         if (allocated(error)) return
      end do

      do start = 1, 2
         call run_casscf(WATER_Z, WATER_SYM, REACHED, "6-31g", 10, 1, 6, 4, 4, &
                         100, fixed_orbitals, result, err, ok, kick=KICK(start), &
                         subspaces=[1, 3], min_electrons=[3, 0], max_electrons=[4, 8])
         call check(error, ok, "the optimisation of water should run: "// &
                    err%get_message())
         if (allocated(error)) return
         call check(error, result%converged, "water should reach the threshold")
         if (allocated(error)) return
         call check(error, result%energy, WATER_REFERENCE, thr=1.0e-9_dp, &
                    message="water with one hole against the brute-force minimum")
         if (allocated(error)) return
      end do
   end subroutine test_open_windows

   subroutine test_signs(error)
      !! An ORMAS-SCF ends in one minimum whatever the signs of its orbitals
      !!
      !! Ammonia with one hole in the first of seven active orbitals has several.
      !! The search for the softest modes adds fixed directions to the modes, and
      !! the signs of those and of the orbitals came from a diagonaliser: at
      !! -55.519768 on one thread and at -55.519073 on two.
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(casscf_result_t) :: result
      type(error_t) :: err
      real(dp), allocatable :: start(:, :)
      real(dp) :: energies(4)
      integer :: k, j

      real(dp), parameter :: AMMONIA(3, 4) = reshape( &
                             [0.0_dp, 0.0_dp, 0.2268_dp, 0.0_dp, 1.7763_dp, -0.5102_dp, &
                              1.5382_dp, -0.8882_dp, -0.5102_dp, &
                              -1.5382_dp, -0.8882_dp, -0.5102_dp], [3, 4])

      call build_czt_molecule([7, 1, 1, 1], ["N ", "H ", "H ", "H "], AMMONIA, "sto-3g", &
                              mol, err)
      call run_czt_rhf(mol, 10, 300, 1.0e-12_dp, 1.0e-10_dp, .false., scf, err)
      call check(error, scf%converged, "the SCF should converge")
      if (allocated(error)) return
      do k = 1, size(energies)
         start = scf%orbitals
         do j = 1, size(start, 2)
            if (modulo(j/k, 2) == 1) start(:, j) = -start(:, j)
         end do
         call run_czt_casscf(mol, start, 1, 7, 4, 4, result, err, max_iterations=60, &
                             subspaces=[1, 2], min_electrons=[1, 6], max_electrons=[2, 7])
         call check(error, result%converged .and. .not. err%has_error(), &
                    "ammonia should reach the threshold: "//err%get_message())
         if (allocated(error)) return
         energies(k) = result%energy
      end do
      call check(error, maxval(energies) - minval(energies) < 1.0e-9_dp, &
                 "the signs of the starting orbitals chose the minimum")
      call mol%destroy()
   end subroutine test_signs

   subroutine test_frozen_core(error)
      !! The rotations of the lowest orbitals left out of the optimisation
      !!
      !! N2 over a complete space, two of its four inactive orbitals held and
      !! then all four, against PySCF's `mcscf.CASSCF` with `frozen` set to as
      !! many. Water with one lone-pair hole against
      !! `tools/ormas_reference/ormas_scf_reference.py`: let go, its core ends
      !! among the lone pairs, 0.1 millihartree lower. The held orbitals come
      !! back to the bit.
      type(error_type), allocatable, intent(out) :: error
      type(casscf_result_t) :: result
      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(error_t) :: err
      integer :: k

      integer, parameter :: HELD(2) = [2, 4]
      real(dp), parameter :: N2_HELD(2) = [-108.848218161862_dp, -108.830783579574_dp]
      real(dp), parameter :: WATER_HELD = -76.038532517672_dp
      real(dp), parameter :: BENT(3, 3) = reshape( &
                             [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.43_dp, 1.11_dp, &
                              0.0_dp, -1.43_dp, 1.11_dp], [3, 3])

      call build_czt_molecule(NITROGEN_Z, NITROGEN_SYM, N2_STRETCHED, "6-31g", mol, err)
      call run_czt_rhf(mol, 14, 300, 1.0e-12_dp, 1.0e-10_dp, .false., scf, err)
      call check(error, scf%converged, "the SCF of N2 should converge")
      if (allocated(error)) return
      do k = 1, 2
         call run_czt_casscf(mol, scf%orbitals, 4, 6, 3, 3, result, err, &
                             max_iterations=100, gradient_tol=1.0e-6_dp, n_frozen=HELD(k))
         call check(error,.not. err%has_error() .and. result%converged, &
                    "N2 should converge: "//err%get_message())
         if (allocated(error)) return
         call check(error, result%energy, N2_HELD(k), thr=1.0e-9_dp, &
                    message="N2 with a frozen core against PySCF")
         if (allocated(error)) return
         call check(error, maxval(abs(result%orbitals(:, 1:HELD(k)) &
                                      - scf%orbitals(:, 1:HELD(k)))), 0.0_dp, &
                    thr=1.0e-14_dp, more="a held orbital moved")
         if (allocated(error)) return
      end do
      call run_czt_casscf(mol, scf%orbitals, 4, 6, 3, 3, result, err, n_frozen=5)
      call check(error, err%has_error(), "more frozen orbitals than inactive were accepted")
      if (allocated(error)) return
      call err%clear()
      call mol%destroy()

      call build_czt_molecule(WATER_Z, WATER_SYM, BENT, "6-31g", mol, err)
      call run_czt_rhf(mol, 10, 300, 1.0e-12_dp, 1.0e-10_dp, .false., scf, err)
      call check(error, scf%converged, "the SCF of water should converge")
      if (allocated(error)) return
      call run_czt_casscf(mol, scf%orbitals, 1, 6, 4, 4, result, err, max_iterations=100, &
                          gradient_tol=1.0e-6_dp, subspaces=[1, 3], min_electrons=[3, 0], &
                          max_electrons=[4, 8], n_frozen=1)
      call check(error,.not. err%has_error() .and. result%converged, &
                 "water should converge: "//err%get_message())
      if (allocated(error)) return
      call check(error, result%energy, WATER_HELD, thr=1.0e-9_dp, &
                 message="water with one hole and a frozen core against the "// &
                 "brute-force minimum")
      if (allocated(error)) return
      call check(error, maxval(abs(result%orbitals(:, 1) - scf%orbitals(:, 1))), 0.0_dp, &
                 thr=1.0e-14_dp, more="the oxygen core moved")
      call mol%destroy()
   end subroutine test_frozen_core

   subroutine test_checkpoint(error)
      !! The orbitals a run leaves in its file, and a second run from them
      !!
      !! Water with one lone-pair hole and its core held, stopped after two
      !! macro-iterations and gone on from the file. The minimum is the one
      !! `a_frozen_core_stays_where_it_was` has from an uninterrupted run and
      !! from the reference. Orbitals of another geometry or another active
      !! space are refused.
      type(error_type), allocatable, intent(out) :: error
      type(casscf_result_t) :: result, resumed
      type(czt_molecule_t) :: mol, moved
      type(rhf_result_t) :: scf
      type(error_t) :: err
      real(dp), allocatable :: start(:, :), overlap(:, :)
      logical :: found
      integer :: unit

      integer, parameter :: LONE_AND_BONDS(3, 2) = reshape([1, 3, 4, 3, 0, 8], [3, 2])
      character(len=*), parameter :: PATH = "test_mcscf_scratch.orb"
      real(dp), parameter :: WATER_HELD = -76.038532517672_dp
      real(dp), parameter :: BENT(3, 3) = reshape( &
                             [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.43_dp, 1.11_dp, &
                              0.0_dp, -1.43_dp, 1.11_dp], [3, 3])
      real(dp), parameter :: WIDER(3, 3) = reshape( &
                             [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.431_dp, 1.11_dp, &
                              0.0_dp, -1.431_dp, 1.11_dp], [3, 3])

      call build_czt_molecule(WATER_Z, WATER_SYM, BENT, "6-31g", mol, err)
      call run_czt_rhf(mol, 10, 300, 1.0e-12_dp, 1.0e-10_dp, .false., scf, err)
      call check(error, scf%converged, "the SCF of water should converge")
      if (allocated(error)) return
      allocate (overlap(mol%nao, mol%nao))
      call mol%overlap(overlap)

      start = scf%orbitals
      call read_orbital_file("no_such_file.orb", overlap, [1, 6, 4, 4], 1, start, found, err, &
                             LONE_AND_BONDS)
      call check(error,.not. (found .or. err%has_error()), "a first run has no file")
      if (allocated(error)) return

      call run_czt_casscf(mol, scf%orbitals, 1, 6, 4, 4, result, err, max_iterations=2, &
                          gradient_tol=1.0e-6_dp, subspaces=[1, 3], min_electrons=[3, 0], &
                          max_electrons=[4, 8], n_frozen=1, checkpoint=PATH)
      call check(error,.not. (err%has_error() .or. result%converged), &
                 "two iterations were to be too few")
      if (allocated(error)) return
      call read_orbital_file(PATH, overlap, [1, 6, 4, 4], 1, start, found, err, &
                             LONE_AND_BONDS)
      call check(error, found .and. .not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, maxval(abs(start - result%orbitals)), 0.0_dp, thr=0.0_dp, &
                 more="the file does not give the run's orbitals back to the bit")
      if (allocated(error)) return
      call run_czt_casscf(mol, start, 1, 6, 4, 4, resumed, err, max_iterations=100, &
                          gradient_tol=1.0e-6_dp, subspaces=[1, 3], min_electrons=[3, 0], &
                          max_electrons=[4, 8], n_frozen=1)
      call check(error,.not. err%has_error() .and. resumed%converged, err%get_message())
      if (allocated(error)) return
      call check(error, resumed%energy, WATER_HELD, thr=1.0e-9_dp)
      if (allocated(error)) return

      ! What a run that is killed leaves is not written at its end: one file for
      ! each iteration begun, and one more.
      call check(error, result%checkpoints, result%iterations + 1, &
                 "the orbitals were not written in every macro-iteration")
      if (allocated(error)) return

      ! ---- files of something else ----
      call read_orbital_file(PATH, overlap, [2, 5, 3, 3], 1, start, found, err, &
                             LONE_AND_BONDS)
      call check(error, index(err%get_message(), "another active space") > 0, err%get_message())
      if (allocated(error)) return
      call err%clear()
      call build_czt_molecule(WATER_Z, WATER_SYM, WIDER, "6-31g", moved, err)
      call moved%overlap(overlap)
      call read_orbital_file(PATH, overlap, [1, 6, 4, 4], 1, start, found, err, &
                             LONE_AND_BONDS)
      call check(error, index(err%get_message(), "another geometry") > 0, err%get_message())
      if (allocated(error)) return
      call err%clear()
      call moved%destroy()

      ! Another core, and a file cut short.
      call mol%overlap(overlap)
      start(:, [1, 2]) = scf%orbitals(:, [2, 1])
      call read_orbital_file(PATH, overlap, [1, 6, 4, 4], 1, start, found, err, &
                             LONE_AND_BONDS)
      call check(error, index(err%get_message(), "freeze_core") > 0, err%get_message())
      if (allocated(error)) return
      call err%clear()
      call truncate_file(PATH)
      start = scf%orbitals
      call read_orbital_file(PATH, overlap, [1, 6, 4, 4], 1, start, found, err, &
                             LONE_AND_BONDS)
      call check(error, index(err%get_message(), "cut short") > 0, err%get_message())
      if (allocated(error)) return
      call check(error, maxval(abs(start - scf%orbitals)), 0.0_dp, thr=0.0_dp, &
                 more="a refused file changed the orbitals")
      open (newunit=unit, file=PATH, status="old")
      close (unit, status="delete")
      call mol%destroy()
   end subroutine test_checkpoint

   subroutine test_checkpoint_refusals(error)
      !! Files whose orbitals fit and are not a start for the run
      !!
      !! Orthonormal orbitals over the same functions, in an active space of the
      !! same size: divided into other subspaces, or not at all, they are
      !! refused, and with another number of holes they are taken. One element
      !! that is not a number is refused wherever it stands.
      use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
      type(error_type), allocatable, intent(out) :: error

      character(len=*), parameter :: PATH = "test_mcscf_refusal_scratch.orb"
      integer, parameter :: SPACE(4) = [1, 6, 4, 4], N_AO = 13
      integer, parameter :: ONE_HOLE(3, 2) = reshape([1, 3, 4, 3, 0, 8], [3, 2])
      integer, parameter :: TWO_HOLES(3, 2) = reshape([1, 2, 4, 3, 0, 8], [3, 2])
      integer, parameter :: THREE_FIRST(3, 2) = reshape([1, 5, 6, 4, 0, 6], [3, 2])
      type(error_t) :: err
      real(dp) :: orbitals(N_AO, N_AO), start(N_AO, N_AO), unit_overlap(N_AO, N_AO)
      logical :: found, written
      integer :: k, unit

      unit_overlap = 0.0_dp
      do k = 1, N_AO
         unit_overlap(k, k) = 1.0_dp
      end do
      orbitals = unit_overlap(:, N_AO:1:-1)

      call write_orbital_file(PATH, orbitals, SPACE, 7, -1.0_dp, written, ONE_HOLE)
      call check(error, written, "the file could not be written")
      if (allocated(error)) return
      start = 0.0_dp
      call read_orbital_file(PATH, unit_overlap, SPACE, 0, start, found, err, TWO_HOLES)
      call check(error, found .and. .not. err%has_error() .and. &
                 all(abs(start - orbitals) <= 0.0_dp), &
                 "two holes were not let start from one: "//err%get_message())
      if (allocated(error)) return
      call refused(THREE_FIRST, "divided otherwise")
      if (allocated(error)) return
      call refused(what="one complete space")
      if (allocated(error)) return

      call write_orbital_file(PATH, orbitals, SPACE, 7, -1.0_dp, written)
      call refused(ONE_HOLE, "one complete space")
      if (allocated(error)) return
      call read_orbital_file(PATH, unit_overlap, SPACE, 0, start, found, err)
      call check(error,.not. err%has_error(), "a complete space's own file: "// &
                 err%get_message())
      if (allocated(error)) return

      ! The first element, one in an active orbital and the last.
      do k = 1, 3
         orbitals = unit_overlap
         if (k == 1) orbitals(1, 1) = ieee_value(1.0_dp, ieee_quiet_nan)
         if (k == 2) orbitals(5, 4) = ieee_value(1.0_dp, ieee_quiet_nan)
         if (k == 3) orbitals(N_AO, N_AO) = ieee_value(1.0_dp, ieee_positive_inf)
         call write_orbital_file(PATH, orbitals, SPACE, 7, -1.0_dp, written, ONE_HOLE)
         call refused(ONE_HOLE, "1 of its orbital coefficients are not finite")
         if (allocated(error)) return
      end do
      ! One written before a version changed says which it is.
      open (newunit=unit, file=PATH, status="replace")
      write (unit, "(a)") "metalquicha active space orbitals, version 2"
      close (unit)
      call refused(ONE_HOLE, "is of version 2 of its kind, and this program reads version 3")
      if (allocated(error)) return
      open (newunit=unit, file=PATH, status="replace")
      write (unit, "(a)") "3"
      close (unit)
      call refused(ONE_HOLE, "is not a file of active space orbitals")
      if (allocated(error)) return
      open (newunit=unit, file=PATH, status="old")
      close (unit, status="delete")

   contains

      subroutine refused(division, what)
         !! The file is not taken, for the reason meant, and changes nothing
         integer, intent(in), optional :: division(:, :)
         character(len=*), intent(in) :: what

         start = 0.0_dp
         call read_orbital_file(PATH, unit_overlap, SPACE, 0, start, found, err, division)
         call check(error, index(err%get_message(), what) > 0, "expected '"//what// &
                    "' and had: "//err%get_message())
         if (allocated(error)) return
         call check(error, all(abs(start) <= 0.0_dp), "a refused file changed the orbitals")
         call err%clear()
      end subroutine refused

   end subroutine test_checkpoint_refusals

   subroutine test_lost_in_rounding(error)
      !! A step is taken where the energy fell, and where noise alone says that it
      !! did not
      !!
      !! C2F4 in cc-pVDZ, -474 hartree: a step to gain 28 units in the last place
      !! was lost in as many. 64 may be rounding. What rose by more did rise,
      !! though the step was to gain next to nothing.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: ENERGY = -473.608170123_dp
      real(dp), parameter :: GAIN(9) = [28.0_dp, 70.0_dp, 1.0_dp, 300.0_dp, 1.0e6_dp, 0.0_dp, &
                                        0.0_dp, 0.0_dp, 255.0_dp]
      real(dp), parameter :: RISE(9) = [28.0_dp, 60.0_dp, 80.0_dp, 10.0_dp, -1.0_dp, 0.0_dp, &
                                        200.0_dp, 65.0_dp, 64.0_dp]
      logical, parameter :: TAKEN(9) = [.true., .true., .false., .false., .true., .true., &
                                        .false., .false., .true.]
      character(len=1) :: number
      real(dp) :: unit, noise
      integer :: k

      unit = spacing(ENERGY)
      noise = energy_noise(ENERGY)
      call check(error, noise, 64.0_dp*unit, thr=0.0_dp, more="of a large energy")
      if (allocated(error)) return
      call check(error, energy_noise(-1.0_dp), 1.0e-12_dp, thr=0.0_dp, more="of a small one")
      if (allocated(error)) return
      do k = 1, size(GAIN)
         write (number, "(i0)") k
         call check(error, goes_down(ENERGY, ENERGY + RISE(k)*unit, GAIN(k)*unit, noise) .eqv. &
                    TAKEN(k), "step "//number//" was judged the other way")
         if (allocated(error)) return
      end do

      ! A gain under the noise says nothing of the model, and the region grows as
      ! after a good step. One above it that did not come shrinks it.
      call check(error, next_trust(0.05_dp, 0.05_dp, -30.0_dp*unit, 40.0_dp*unit, noise), &
                 0.1_dp, thr=1.0e-15_dp)
      if (allocated(error)) return
      call check(error, next_trust(0.05_dp, 0.05_dp, 1.0e-6_dp, 1.0e-5_dp, noise), 0.025_dp, &
                 thr=1.0e-15_dp)
   end subroutine test_lost_in_rounding

   subroutine test_lost_in_held_angles(error)
      !! The same with lone pairs held to their atoms, whose energy is known less
      !! well
      !!
      !! CF4 in 6-31G with one hole. The slopes along what holds them add to 4.3
      !! hartree per radian, and angles are found to 1e-10 radian: 4.3e-10 hartree
      !! may be noise. Steps to gain 4e-13 rose by 2.3e-11, and refused they ended
      !! the run.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: ENERGY = -435.537710354_dp, SLOPE = 4.3_dp
      real(dp), parameter :: GAIN = 4.0e-13_dp, RISE = 2.3e-11_dp
      real(dp) :: noise

      noise = energy_noise(ENERGY, SLOPE)
      call check(error, noise, 4.3e-10_dp, thr=1.0e-20_dp, more="of lone pairs held")
      if (allocated(error)) return
      call check(error, energy_noise(ENERGY, 1.0e-3_dp), energy_noise(ENERGY), thr=0.0_dp, &
                 more="of lone pairs hardly held: rounding stays")
      if (allocated(error)) return

      call check(error, goes_down(ENERGY, ENERGY + RISE, GAIN, noise), &
                 "a step lost in the angles was refused")
      if (allocated(error)) return
      call check(error,.not. goes_down(ENERGY, ENERGY + RISE, GAIN, energy_noise(ENERGY)), &
                 "more than rounding, where nothing is held")
      if (allocated(error)) return
      call check(error,.not. goes_down(ENERGY, ENERGY + 1.05_dp*noise, GAIN, noise), &
                 "a step uphill by more than the noise was taken")
      if (allocated(error)) return
      call check(error,.not. goes_down(ENERGY, ENERGY + RISE, 5.0_dp*noise, noise), &
                 "a step whose gain should have been seen was taken without it")
      if (allocated(error)) return
      call check(error, next_trust(0.05_dp, 0.05_dp, -RISE, GAIN, noise), 0.1_dp, &
                 thr=1.0e-15_dp, more="a gain under the noise says nothing of the model")
   end subroutine test_lost_in_held_angles

   subroutine test_hessian_buffers(error)
      !! What a thread that builds the orbital Hessian holds, for C2F4 in
      !! 6-311++G(3df,3pd): 234 orbitals, 6 inactive, 24 active, 48 columns
      !!
      !! In doubles. Throughout, two stacks of matrices, 2 x 48 x 234^2, and one
      !! matrix. Then two stacks of 2 x 48: potentials, 234 x 30, and
      !! half-transformed Fock matrices, 234^2; `(n u|v w)` for each column and
      !! once more, 49 x 234 x 24^3; the densities in rows, 24^4; two Fock blocks
      !! 234 x 30 and one of 234 x 24.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: STACKS = 97.0_dp*234.0_dp**2
      real(dp), parameter :: AFTER = 96.0_dp*(234.0_dp*30.0_dp + 234.0_dp**2) &
                             + 49.0_dp*234.0_dp*24.0_dp**3 + 24.0_dp**4 &
                             + 234.0_dp*(60.0_dp + 24.0_dp)

      call check(error, hessian_buffer_bytes(234, 6, 24), 8.0_dp*(STACKS + AFTER), thr=1.0_dp)
      if (allocated(error)) return

      ! With two holes and 100 GB: what is left beside seven vectors of 1.35.
      call check(error, threads_that_fit(104, 1.361e9_dp, 90.5e9_dp), 66)
      if (allocated(error)) return
      call check(error, threads_that_fit(104, 1.361e9_dp, 200.0e9_dp), 104)
      if (allocated(error)) return
      call check(error, threads_that_fit(104, 1.361e9_dp, -1.0e9_dp), 1, "one thread is the least")
   end subroutine test_hessian_buffers

   subroutine test_small_budget(error)
      !! A run given little memory solves its CI in the smaller subspace
      !!
      !! Seen by the products it takes, which are more than with the usual
      !! sixteen vectors and exactly those of a solve told to keep six.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: FIRST(2) = [1, 3], LEAST(2) = [3, 0], MOST(2) = [4, 8]
      integer, parameter :: HALVES(2) = [1, 4], FOUR(2) = [4, 4]
         !! Windows that let nothing through, for which no step is coupled and
         !! the budget reaches the CI alone. Two occupied orbitals and an empty
         !! one in either half.
      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(casci_result_t) :: of_six, of_sixteen, tight, kept
      type(casscf_result_t) :: ample_scf, tight_scf
      type(ormas_space_t) :: space
      type(ormas_memory_t) :: plan
      type(error_t) :: err
      integer :: k

      call build_czt_molecule(WATER_Z, WATER_SYM, WATER, "6-31g", mol, err)
      call run_czt_rhf(mol, 10, 300, 1.0e-12_dp, 1.0e-10_dp, .false., scf, err)
      call check(error, scf%converged, "the SCF of water should converge")
      if (allocated(error)) return

      call set_memory_budget(-1.0_dp)
      call drop_ormas_plan()
      call solve(of_six, max_subspace=6)
      call solve(of_sixteen, max_subspace=16)
      call check(error, of_six%converged .and. of_six%sigma_products > of_sixteen%sigma_products, &
                 "the subspace makes no difference here, so this can show nothing")
      if (allocated(error)) return

      call build_ormas_space(FIRST, 6, 4, 4, LEAST, MOST, space, err)
      call budget_for_six()
      call solve(tight)
      call check(error, tight%sigma_products, of_six%sigma_products, &
                 "the solver was not given the subspace that was planned")
      if (.not. allocated(error)) then
         call check(error, tight%energy, of_sixteen%energy, thr=1.0e-10_dp)
      end if

      ! And one within a run goes by the run's plan, whatever is free by then.
      if (.not. allocated(error)) then
         call plan_ormas_memory(space, .false., plan, err)
         call keep_ormas_plan(plan)
         call set_memory_budget(-1.0_dp)
         call solve(kept)
         call check(error, kept%sigma_products, of_six%sigma_products, &
                    "a later solve made a plan of its own")
      end if
      call drop_ormas_plan()

      if (.not. allocated(error)) then
         call optimise(ample_scf)
         call build_ormas_space(HALVES, 6, 4, 4, FOUR, FOUR, space, err)
         call budget_for_six()
         call optimise(tight_scf)
         call check(error,.not. err%has_error() .and. tight_scf%converged, err%get_message())
      end if
      if (.not. allocated(error)) then
         call check(error, tight_scf%ci_products > ample_scf%ci_products, &
                    "the optimisation's CI was not given the subspace planned")
      end if
      if (.not. allocated(error)) then
         call check(error, tight_scf%energy, ample_scf%energy, thr=1.0e-9_dp)
      end if
      call set_memory_budget(-1.0_dp)
      call mol%destroy()

   contains

      subroutine solve(ci, max_subspace)
         type(casci_result_t), intent(out) :: ci
         integer, intent(in), optional :: max_subspace

         call run_czt_ormas_ci(mol, scf%orbitals, 1, 6, 4, 4, FIRST, LEAST, MOST, ci, err, &
                               tolerance=1.0e-11_dp, max_subspace=max_subspace)
      end subroutine solve

      subroutine optimise(result)
         type(casscf_result_t), intent(out) :: result

         call run_czt_casscf(mol, scf%orbitals(:, [1, 2, 3, 6, 4, 5, 7, (k, k=8, mol%nao)]), &
                             1, 6, 4, 4, result, err, max_iterations=100, &
                             subspaces=HALVES, min_electrons=FOUR, max_electrons=FOUR)
      end subroutine optimise

      subroutine budget_for_six()
         !! Twice six vectors and five beside them, and not twice seven
         call set_memory_budget(1.0e-9_dp*(ormas_workspace_bytes(space) + &
                                           8.0_dp*18.0_dp*real(space%n_determinants, dp)))
      end subroutine budget_for_six

   end subroutine test_small_budget

   subroutine test_solve_in_partition(error)
      !! What stands for a projection on a complete space that is too large
      !!
      !! The wave function in its own orbitals, one of them with the other sign
      !! and its lone pairs turned among themselves, is what it was, and its
      !! coefficients come back in those. In orbitals that are another partition
      !! it is refused.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(casscf_result_t) :: result
      type(valence_wavefunction_t) :: offered, adapted
      type(error_t) :: err
      real(dp), allocatable :: core(:, :)
      real(dp) :: turned(2)
      integer :: i

      call build_czt_molecule(WATER_Z, WATER_SYM, WATER, "6-31g", mol, err)
      call run_czt_rhf(mol, 10, 300, 1.0e-12_dp, 1.0e-10_dp, .false., scf, err)
      call run_czt_casscf(mol, scf%orbitals, 1, 6, 4, 4, result, err, max_iterations=100, &
                          gradient_tol=1.0e-6_dp, subspaces=[1, 3], min_electrons=[3, 0], &
                          max_electrons=[4, 8], n_frozen=1)
      call check(error,.not. err%has_error() .and. result%converged, err%get_message())
      if (allocated(error)) return
      core = result%orbitals(:, 1:1)
      offered%n_inactive = 1
      offered%n_active = 6
      offered%n_alpha = 4
      offered%n_beta = 4
      offered%energy = result%energy
      offered%orbitals = result%orbitals(:, 2:7)
      offered%ci_flat = result%ci_flat
      offered%ormas = result%ormas

      adapted = offered
      do i = 1, size(adapted%orbitals, 1)
         turned = adapted%orbitals(i, 1:2)
         adapted%orbitals(i, 1) = 0.8_dp*turned(1) + 0.6_dp*turned(2)
         adapted%orbitals(i, 2) = 0.8_dp*turned(2) - 0.6_dp*turned(1)
      end do
      adapted%orbitals(:, 4) = -adapted%orbitals(:, 4)
      call solve_in_partition(mol, core, offered, adapted, .false., err)
      call check(error,.not. err%has_error(), "the same partition was refused: "// &
                 err%get_message())
      if (allocated(error)) return
      call check(error, size(adapted%ci_flat), size(offered%ci_flat))
      if (allocated(error)) return

      adapted = offered
      do i = 1, size(adapted%orbitals, 1)
         turned = adapted%orbitals(i, [1, 3])
         adapted%orbitals(i, 1) = 0.96_dp*turned(1) + 0.28_dp*turned(2)
         adapted%orbitals(i, 3) = 0.96_dp*turned(2) - 0.28_dp*turned(1)
      end do
      call solve_in_partition(mol, core, offered, adapted, .false., err)
      call check(error, index(err%get_message(), "is another state") > 0, &
                 "another partition's state was taken for this one: "//err%get_message())
      call mol%destroy()
   end subroutine test_solve_in_partition

   subroutine truncate_file(path)
      !! Leave the first ten lines of a file
      character(len=*), intent(in) :: path

      character(len=200) :: lines(10)
      integer :: unit, i

      open (newunit=unit, file=path, status="old", action="read")
      do i = 1, size(lines)
         read (unit, "(a)") lines(i)
      end do
      close (unit)
      open (newunit=unit, file=path, status="replace", action="write")
      do i = 1, size(lines)
         write (unit, "(a)") trim(lines(i))
      end do
      close (unit)
   end subroutine truncate_file

   subroutine test_wide_windows(error)
      !! Windows that exclude nothing give the CASSCF of the whole space
      !!
      !! The rotations between the subspaces are redundant here and are
      !! parameters all the same, so this is also the optimiser among directions
      !! with no curvature at all.
      type(error_type), allocatable, intent(out) :: error
      type(casscf_result_t) :: result
      real(dp) :: fixed_orbitals
      type(error_t) :: err
      logical :: ok

      real(dp), parameter :: REFERENCE = -107.542053461632_dp
         !! PySCF's CASSCF(10,8), as `ormas_scf_reference.py` prints it

      call run_casscf(NITROGEN_Z, NITROGEN_SYM, N2_STRETCHED, "sto-3g", 14, 2, 8, 5, 5, &
                      100, fixed_orbitals, result, err, ok, kick=0.4_dp, &
                      subspaces=[1, 2], min_electrons=[0, 0], max_electrons=[2, 10])
      call check(error, ok, "the calculation should run: "//err%get_message())
      if (allocated(error)) return
      call check(error, result%converged, "and reach the threshold")
      if (allocated(error)) return
      call check(error, result%energy, REFERENCE, thr=1.0e-9_dp, &
                 message="windows that exclude nothing against PySCF's CASSCF")
   end subroutine test_wide_windows

   subroutine test_slow_ci(error)
      !! A restricted CI from a start that has little of the answer in it
      !!
      !! What an orbital optimiser hands its CI after a long step. The solve
      !! is not stalled, only slow, and stopping it at 200 iterations ended an
      !! ORMAS-SCF of N2 once in twenty to fifty runs. Here its orbitals are
      !! turned so far that it takes well over 200 every time. The starts are
      !! generic, so that no symmetry or spin keeps either from the lowest
      !! state, and it is one another they are held to.
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(casci_result_t) :: ci
      type(ormas_space_t) :: space
      type(error_t) :: err
      real(dp), allocatable :: kappa(:, :), rotation(:, :), start(:, :), guess(:, :)
      real(dp) :: found(2)
      integer :: i, j, n_mo

      integer, parameter :: FIRST(2) = [1, 2], LOW(2) = [1, 8], HIGH(2) = [2, 9]

      call build_czt_molecule(NITROGEN_Z, NITROGEN_SYM, N2_STRETCHED, "sto-3g", mol, err)
      call run_czt_rhf(mol, 14, 300, 1.0e-12_dp, 1.0e-10_dp, .false., scf, err)
      call check(error, scf%converged, "the SCF should converge")
      if (allocated(error)) return
      n_mo = size(scf%orbitals, 2)
      allocate (kappa(n_mo, n_mo), start(size(scf%orbitals, 1), n_mo))
      kappa = 0.0_dp
      do j = 1, n_mo
         do i = j + 1, n_mo
            kappa(i, j) = 5.0_dp/real(i + j, dp)
            kappa(j, i) = -kappa(i, j)
         end do
      end do
      call rotation_matrix(kappa, rotation)
      call pic_gemm(scf%orbitals, rotation, start)

      call build_ormas_space(FIRST, 8, 5, 5, LOW, HIGH, space, err)
      allocate (guess(int(space%n_determinants), 1))
      do j = 1, 2
         do i = 1, size(guess, 1)
            guess(i, 1) = sin(real(i*j, dp))
         end do
         call run_czt_ormas_ci(mol, start, 2, 8, 5, 5, FIRST, LOW, HIGH, ci, err, &
                               tolerance=1.0e-11_dp, guess=guess)
         call check(error,.not. err%has_error(), "the slow solve should end: "// &
                    err%get_message())
         if (allocated(error)) return
         found(j) = ci%energy
      end do
      call check(error, found(1), found(2), thr=1.0e-9_dp, &
                 more="and in the same state from either start")
      call space%destroy()
      call mol%destroy()
   end subroutine test_slow_ci

   subroutine test_softest_rotation(error)
      !! The curvature that decides whether an ORMAS-SCF is at a minimum
      !!
      !! Water with two lone-pair holes from its Hartree-Fock orbitals. Its 56
      !! rotations end in a cluster of soft modes, the lowest about 4e-6, for
      !! which the one-electron diagonal is a poor preconditioner. In a
      !! subspace of 16 vectors the solve for the lowest went 200 iterations
      !! without arriving, and the run was lost at its last step, on orbitals
      !! that were converged.
      !!
      !! The energy is asked to be under a bound and not to be a number: this
      !! surface has several minima within 1.5e-6 hartree of each other, just
      !! above the CASSCF, and the thread count chooses. The curvature is held
      !! to the whole Hessian, a column at a time and diagonalised.
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(casscf_result_t) :: result
      type(orbital_hessian_operator_t), target :: operator
      type(error_t) :: err
      real(dp), allocatable, target :: a_block(:, :, :, :), b_block(:, :, :, :)
      real(dp), allocatable :: dense(:, :), values(:), unit(:), kappa(:, :)
      real(dp) :: lowest, predicted
      integer :: k, n_param, products, info
      logical :: settled

      integer, parameter :: INACTIVE = 1, ACTIVE = 6
      integer, parameter :: FIRST(2) = [1, 3], LOW(2) = [2, 0], HIGH(2) = [4, 8]
      real(dp), parameter :: CASSCF_ENERGY = -76.0392285_dp
         !! Under every one of the minima; the complete space is a bound
      real(dp), parameter :: BENT(3, 3) = reshape( &
                             [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.43_dp, 1.11_dp, &
                              0.0_dp, -1.43_dp, 1.11_dp], [3, 3])

      call build_czt_molecule(WATER_Z, WATER_SYM, BENT, "6-31g", mol, err)
      call run_czt_rhf(mol, 10, 300, 1.0e-12_dp, 1.0e-10_dp, .false., scf, err)
      call check(error, scf%converged, "the SCF should converge")
      if (allocated(error)) return
      call run_czt_casscf(mol, scf%orbitals, INACTIVE, ACTIVE, 4, 4, result, err, &
                          max_iterations=100, gradient_tol=1.0e-6_dp, subspaces=FIRST, &
                          min_electrons=LOW, max_electrons=HIGH)
      call check(error,.not. err%has_error(), "the optimisation should run: "// &
                 err%get_message())
      if (allocated(error)) return
      call check(error, result%converged .and. .not. result%curvature_unknown, &
                 "and end at a minimum it knows to be one")
      if (allocated(error)) return
      call check(error, result%energy < CASSCF_ENERGY + 2.0e-6_dp .and. &
                 result%energy > CASSCF_ENERGY - 1.0e-7_dp, &
                 "within two microhartree of the complete space's energy")
      if (allocated(error)) return

      ! The Hessian there, in full and by the search for its lowest mode.
      call rotation_parameters(size(scf%orbitals, 2), INACTIVE, ACTIVE, operator%rows, &
                               operator%cols, FIRST)
      n_param = size(operator%rows)
      call mo_integral_blocks(mol, result%orbitals, INACTIVE + ACTIVE, a_block, b_block)
      call fock_from_blocks(mol, result%orbitals, INACTIVE, ACTIVE, result%dm1, result%dm2, &
                            a_block, b_block, operator%fock)
      operator%a_block => a_block
      operator%b_block => b_block
      operator%dm1 = result%dm1
      operator%dm2 = result%dm2
      operator%n_inactive = INACTIVE
      operator%n_active = ACTIVE
      allocate (operator%response)
      associate (a => INACTIVE + 1, b => INACTIVE + ACTIVE)
         call operator%response%prepare(result%ormas, operator%fock%inactive(a:b, a:b), &
                                        a_block(a:b, a:b, a:b, a:b), result%ci_flat, &
                                        result%dm1, err)
      end associate
      allocate (dense(n_param, n_param), values(n_param), unit(n_param))
      do k = 1, n_param
         unit = 0.0_dp
         unit(k) = 1.0_dp
         call operator%apply(unit, dense(:, k), err)
      end do
      dense = 0.5_dp*(dense + transpose(dense))
      call pic_syev(dense, values, jobz="N", uplo="U", info=info)
      call check(error, info, 0, "the Hessian should be diagonalised")
      if (allocated(error)) return

      ! Built and searched for. The two lowest modes are 3e-6 apart, and the
      ! search that asked for one of them settled on the other.
      do k = 1, 2
         if (allocated(kappa)) deallocate (kappa)
         call softest_rotation(operator, 0.2_dp, kappa, lowest, predicted, products, &
                               settled, err, iterative=(k == 2))
         call check(error,.not. err%has_error() .and. settled, &
                    "the search for the lowest curvature should end")
         if (allocated(error)) return
         call check(error, lowest, values(1), thr=2.0e-6_dp, &
                    more="and in the lowest eigenvalue of the Hessian")
         if (allocated(error)) return
         call check(error, maxval(abs(kappa)), 0.2_dp, thr=1.0e-12_dp, &
                    more="with a rotation of the length asked for")
         if (allocated(error)) return
      end do
      call operator%response%destroy()
      call mol%destroy()
   end subroutine test_softest_rotation

   subroutine test_shortfall(error)
      !! Each way an optimisation can end short of a minimum, by its message
      !!
      !! A run that ends at a saddle has a small gradient, and used to be told
      !! that its gradient was not.
      type(error_type), allocatable, intent(out) :: error
      type(casscf_result_t) :: result
      real(dp), parameter :: ASKED = 1.0e-6_dp

      result%iterations = 7
      result%gradient_norm = 3.0e-4_dp
      call expect("did not reach", "Raise keywords.mcscf.max_macro_iter")
      if (allocated(error)) return
      result%stalled = .true.
      call expect("stopped improving", "Ask for a looser")
      if (allocated(error)) return
      result%lone_pairs_held = .true.
      call expect("stopped improving", "With keywords.mcscf.checkpoint set")
      if (allocated(error)) return
      result%checkpoints = 3
      call expect("stopped improving", "Run the deck again")
      if (allocated(error)) return
      call expect("stopped improving", "Do not loosen")
      if (allocated(error)) return

      result%gradient_norm = 2.0e-8_dp
      result%lowest_curvature = -0.2_dp
      call expect("at a saddle point", "no step downhill")
      if (allocated(error)) return
      result%stalled = .false.
      call expect("at a saddle point", "Raise keywords.mcscf.max_macro_iter")
      if (allocated(error)) return
      result%curvature_unknown = .true.
      call expect("could not be established", "is not known")
      if (allocated(error)) return

      result%curvature_unknown = .false.
      result%lowest_curvature = 1.5_dp
      result%hybrids_off = 3.0e-4_dp
      call expect("did not settle", "3.00E-04 radians")
      if (allocated(error)) return
      result%hybrids_off = 0.0_dp
      result%hybrids_untried = .true.
      call expect("come back", "Raise keywords.mcscf.max_macro_iter")
      if (allocated(error)) return

      result%converged = .true.
      call check(error, len(casscf_shortfall(result, ASKED)), 0, &
                 "a converged run has nothing to explain")

   contains

      subroutine expect(what, advice)
         !! Both phrases are in the message for `result` as it stands
         character(len=*), intent(in) :: what, advice
         character(len=:), allocatable :: said

         said = casscf_shortfall(result, ASKED)
         call check(error, index(said, what) > 0 .and. index(said, advice) > 0, &
                    "expected '"//what//"' and '"//advice//"' in: "//said)
      end subroutine expect
   end subroutine test_shortfall

   subroutine test_nitrogen(error)
      !! N2, cc-pVDZ, CAS(6,6)
      !!
      !! The textbook active space: six electrons in the three bonding and three
      !! antibonding orbitals of the triple bond. Ten macro-iterations, which is
      !! what a well-conditioned case looks like once the step is a Newton one;
      !! the first-order version this replaced took twenty-one with DIIS and
      !! thirty-three without.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      type(casscf_result_t) :: result
      real(dp) :: casci_energy
      logical :: ok

      real(dp), parameter :: REFERENCE = -109.090018071393_dp

      call run_casscf(NITROGEN_Z, NITROGEN_SYM, NITROGEN, "cc-pvdz", 14, 4, 6, 3, 3, &
                      120, casci_energy, result, err, ok)
      call check(error, ok, "the calculation should succeed")
      if (allocated(error)) return
      call check(error, result%energy, REFERENCE, "the CASSCF energy against PySCF", &
                 thr=1.0e-9_dp)
      if (allocated(error)) return
      call check(error, result%converged, "and it should reach the threshold")
      if (allocated(error)) return
      call check(error, result%gradient_norm < 1.0e-5_dp, &
                 "and the gradient it stopped on should really be small")
   end subroutine test_nitrogen

   subroutine test_water(error)
      !! Water, cc-pVDZ, CAS(4,4)
      !!
      !! The hard surface of the two, and worth keeping for what it used to
      !! cost. It has a long flat valley, and a first-order optimiser crawls
      !! along it: about 102 macro-iterations, or about 60 with DIIS, and then
      !! it would stall around a gradient of 2.5e-7 without ever reaching the
      !! threshold it was given, non-reproducibly, because the threaded Fock
      !! builds make the trajectory non-reproducible and the valley is flat
      !! enough to amplify that. The Newton step does not notice the valley --
      !! about twenty macro-iterations, the same as nitrogen to within a factor
      !! of two -- which is the clearest measurement of what the curvature is
      !! worth here.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      type(casscf_result_t) :: result
      real(dp) :: casci_energy
      logical :: ok

      real(dp), parameter :: REFERENCE = -76.077846973211_dp

      call run_casscf(WATER_Z, WATER_SYM, WATER, "cc-pvdz", 10, 3, 4, 2, 2, &
                      250, casci_energy, result, err, ok, gradient_tol=1.0e-5_dp)
      call check(error, ok, "the calculation should succeed")
      if (allocated(error)) return
      call check(error, result%energy, REFERENCE, "the CASSCF energy against PySCF", &
                 thr=1.0e-8_dp)
      if (allocated(error)) return
      call check(error, result%converged, &
                 "and it should reach the threshold rather than stalling short of "// &
                 "it, which is what this surface used to do")
   end subroutine test_water

   subroutine test_variational(error)
      !! Optimising the orbitals lowers the energy, and the density is sane
      !!
      !! CASSCF minimises the same energy CASCI evaluates, over a strictly
      !! larger set of variables, so it cannot come out higher. That is worth
      !! asserting because it is the one property that needs no reference at all
      !! and it is exactly what a sign error in the gradient breaks -- an
      !! optimiser given the negative of its gradient climbs, and reports
      !! convergence at a maximum with every appearance of success.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      type(casscf_result_t) :: result
      real(dp) :: casci_energy, trace
      logical :: ok
      integer :: t

      call run_casscf(WATER_Z, WATER_SYM, WATER, "sto-3g", 10, 2, 5, 3, 3, &
                      200, casci_energy, result, err, ok)
      call check(error, ok, "the calculation should succeed")
      if (allocated(error)) return
      call check(error, result%energy < casci_energy, &
                 "CASSCF minimises over more variables than CASCI and cannot come "// &
                 "out above it")
      if (allocated(error)) return

      ! -75.011410782031 from pyscf.mcscf.CASSCF on the same active space,
      ! started from randomly rotated orbitals. Started from its own Hartree-Fock
      ! orbitals PySCF stops at -75.009717745820 instead, another minimum;
      ! `a_symmetric_guess_does_not_trap_the_optimiser` is about that.
      call check(error, result%energy, -75.011410782031_dp, &
                 "water STO-3G CAS(6,5) against PySCF", thr=1.0e-9_dp)
      if (allocated(error)) return

      ! The active occupations have to be occupations: between zero and two,
      ! summing to the active electron count.
      trace = 0.0_dp
      do t = 1, size(result%dm1, 1)
         trace = trace + result%dm1(t, t)
         call check(error, result%dm1(t, t) > -1.0e-10_dp .and. &
                    result%dm1(t, t) < 2.0_dp + 1.0e-10_dp, &
                    "every natural occupation should lie between zero and two")
         if (allocated(error)) return
      end do
      call check(error, trace, 6.0_dp, "and they should sum to the active electrons", &
                 thr=1.0e-9_dp)
   end subroutine test_variational

   subroutine test_hessian(error)
      !! The analytic orbital Hessian against central differences of the gradient
      !!
      !! Same discipline as `test_gradient`, one derivative further along, and
      !! for the same reason: an optimiser will converge happily on a wrong
      !! Hessian -- it takes worse steps and gets there anyway, because the
      !! gradient is what decides where "there" is. What a wrong Hessian *does*
      !! break is the eigenvalues, and those are now load-bearing: a saddle is
      !! recognised by a negative one, and a Hessian that is only approximately
      !! right is not approximately right about the sign of a curvature near
      !! zero.
      !!
      !! Every element of the whole matrix is checked, not a sample. It is
      !! twelve parameters here, so the numerical Hessian costs twenty-four
      !! Fock builds on a seven-function basis, and there is no reason to check
      !! less than all of it.
      !!
      !! **The numerical matrix is symmetrised before comparison, and that is
      !! not cosmetic.** Differencing the *gradient* is not quite
      !! differentiating the energy twice: the gradient at `C exp(kappa)` is a
      !! derivative taken in the chart that starts there, and composing two
      !! exponentials is not adding their exponents. The mismatch is a
      !! commutator contracted with the gradient, which is antisymmetric in the
      !! two parameters and therefore vanishes at a stationary point and under
      !! this average everywhere else. Testing away from a stationary point is
      !! the whole point -- at one, half the matrix is unexercised.
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(casci_result_t) :: ci
      type(mcscf_fock_t) :: fock
      type(link_table_t) :: alpha, beta
      type(error_t) :: err
      real(dp), allocatable :: dm1(:, :), dm2(:, :, :, :), gradient(:, :)
      real(dp), allocatable :: hessian(:, :), numerical(:, :), forward(:)
      real(dp), allocatable :: start(:, :), moved(:, :), kappa(:, :), rotation(:, :)
      integer, allocatable :: rows(:), cols(:)
      real(dp) :: off_diagonal
      integer :: n_ao, n_mo, i, j, k, l, n_param
      integer, parameter :: N_INACTIVE = 3, N_ACTIVE = 4
      real(dp), parameter :: STEP = 1.0e-4_dp

      call build_czt_molecule(WATER_Z, WATER_SYM, WATER, "sto-3g", mol, err)
      call run_czt_rhf(mol, 10, 300, 1.0e-12_dp, 1.0e-10_dp, .false., scf, err)
      call check(error, scf%converged, "the SCF should converge")
      if (allocated(error)) return
      n_ao = size(scf%orbitals, 1)
      n_mo = size(scf%orbitals, 2)

      allocate (start(n_ao, n_mo), moved(n_ao, n_mo), kappa(n_mo, n_mo))
      kappa = 0.0_dp
      do j = 1, n_mo
         do i = j + 1, n_mo
            kappa(i, j) = 0.03_dp/real(i + j, dp)
            kappa(j, i) = -kappa(i, j)
         end do
      end do
      call rotation_matrix(kappa, rotation)
      call pic_gemm(scf%orbitals, rotation, start)
      deallocate (rotation)

      call run_czt_casci(mol, start, N_INACTIVE, N_ACTIVE, 2, 2, ci, err, &
                         tolerance=1.0e-12_dp)
      call build_link_table(N_ACTIVE, 2, alpha, err)
      call build_link_table(N_ACTIVE, 2, beta, err)
      call active_space_rdms(ci%ci_vector, alpha, beta, dm1, dm2, err)
      call generalized_fock(mol, start, N_INACTIVE, N_ACTIVE, dm1, dm2, fock, err)
      call rotation_parameters(n_mo, N_INACTIVE, N_ACTIVE, rows, cols)
      call orbital_hessian(mol, start, N_INACTIVE, N_ACTIVE, dm1, dm2, fock, &
                           rows, cols, hessian, err)
      call check(error,.not. err%has_error(), "the Hessian should build")
      if (allocated(error)) return

      n_param = size(rows)
      call check(error, n_param, 12, "STO-3G water with three inactive and four "// &
                 "active orbitals has twelve non-redundant rotations")
      if (allocated(error)) return

      ! The density matrices stay fixed: this is the orbital block at fixed CI,
      ! so the numerical derivative has to hold the CI fixed too.
      allocate (numerical(n_param, n_param), forward(n_param))
      do k = 1, n_param
         kappa = 0.0_dp
         kappa(rows(k), cols(k)) = STEP
         kappa(cols(k), rows(k)) = -STEP
         call rotation_matrix(kappa, rotation)
         call pic_gemm(start, rotation, moved)
         call generalized_fock(mol, moved, N_INACTIVE, N_ACTIVE, dm1, dm2, fock, err)
         call orbital_gradient(fock, N_INACTIVE, N_ACTIVE, gradient)
         do l = 1, n_param
            forward(l) = gradient(rows(l), cols(l))
         end do
         deallocate (rotation, gradient)

         kappa = -kappa
         call rotation_matrix(kappa, rotation)
         call pic_gemm(start, rotation, moved)
         call generalized_fock(mol, moved, N_INACTIVE, N_ACTIVE, dm1, dm2, fock, err)
         call orbital_gradient(fock, N_INACTIVE, N_ACTIVE, gradient)
         do l = 1, n_param
            numerical(l, k) = (forward(l) - gradient(rows(l), cols(l)))/(2.0_dp*STEP)
         end do
         deallocate (rotation, gradient)
      end do
      call check(error,.not. err%has_error(), "the differenced gradients should build")
      if (allocated(error)) return
      numerical = 0.5_dp*(numerical + transpose(numerical))

      ! Non-vacuous twice over. The matrix has to be large somewhere, or the
      ! comparison is against zero; and it has to be large *off* the diagonal,
      ! or a diagonal approximation would pass a test that exists because a
      ! diagonal approximation is not good enough.
      call check(error, maxval(abs(hessian)) > 1.0_dp, &
                 "the Hessian should have something in it worth differencing")
      if (allocated(error)) return
      off_diagonal = 0.0_dp
      do k = 1, n_param
         do l = 1, n_param
            if (l /= k) off_diagonal = max(off_diagonal, abs(hessian(l, k)))
         end do
      end do
      call check(error, off_diagonal > 0.1_dp, &
                 "and the couplings between rotations should not be negligible")
      if (allocated(error)) return

      ! Elements run from 1e-3 to 40 and the central difference truncates at
      ! order STEP squared, so this is about as tight as the differencing goes.
      call check(error, maxval(abs(numerical - hessian)) < 1.0e-5_dp, &
                 "the analytic Hessian should equal the numerical derivative of "// &
                 "the orbital gradient")
      if (allocated(error)) return
      call check(error, maxval(abs(hessian - transpose(hessian))) < 1.0e-12_dp, &
                 "and it should be symmetric")

      call alpha%destroy()
      call beta%destroy()
      call mol%destroy()
   end subroutine test_hessian

   subroutine test_restricted_hessian(error)
      !! The same, for the active-active block a restricted space brings to life
      !!
      !! `is_redundant` is threaded through `rotation_parameters` as well as
      !! through the gradient, so a restricted space has rotations here that a
      !! complete one does not, and every expression in the Hessian meets a pair
      !! with both indices inside the active space for the first time. That is
      !! where a term gets counted from both ends, exactly as
      !! `test_restricted_gradient` describes for the gradient.
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(casci_result_t) :: ci
      type(mcscf_fock_t) :: fock
      type(ormas_space_t) :: space
      type(error_t) :: err
      real(dp), allocatable :: dm1(:, :), dm2(:, :, :, :), gradient(:, :)
      real(dp), allocatable :: hessian(:, :), numerical(:, :), forward(:)
      real(dp), allocatable :: start(:, :), moved(:, :), kappa(:, :), rotation(:, :)
      integer, allocatable :: rows(:), cols(:), plain_rows(:), plain_cols(:)
      integer :: n_ao, n_mo, i, j, k, l, n_param
      integer, parameter :: N_INACTIVE = 3, N_ACTIVE = 4
      integer, parameter :: SUBSPACES(2) = [1, 3]
      integer, parameter :: MIN_E(2) = [3, 0], MAX_E(2) = [4, 1]
      real(dp), parameter :: STEP = 1.0e-4_dp

      call build_czt_molecule(WATER_Z, WATER_SYM, WATER, "sto-3g", mol, err)
      call run_czt_rhf(mol, 10, 300, 1.0e-12_dp, 1.0e-10_dp, .false., scf, err)
      call check(error, scf%converged, "the SCF should converge")
      if (allocated(error)) return
      n_ao = size(scf%orbitals, 1)
      n_mo = size(scf%orbitals, 2)

      allocate (start(n_ao, n_mo), moved(n_ao, n_mo), kappa(n_mo, n_mo))
      kappa = 0.0_dp
      do j = 1, n_mo
         do i = j + 1, n_mo
            kappa(i, j) = 0.12_dp/real(i + j, dp)
            kappa(j, i) = -kappa(i, j)
         end do
      end do
      call rotation_matrix(kappa, rotation)
      call pic_gemm(scf%orbitals, rotation, start)
      deallocate (rotation)

      call build_ormas_space(SUBSPACES, N_ACTIVE, 2, 2, MIN_E, MAX_E, space, err)
      call run_czt_ormas_ci(mol, start, N_INACTIVE, N_ACTIVE, 2, 2, SUBSPACES, &
                            MIN_E, MAX_E, ci, err, tolerance=1.0e-12_dp)
      call ormas_density_matrices(space, ci%ci_flat, dm1, dm2, err)
      call generalized_fock(mol, start, N_INACTIVE, N_ACTIVE, dm1, dm2, fock, err)
      call rotation_parameters(n_mo, N_INACTIVE, N_ACTIVE, rows, cols, SUBSPACES)
      call orbital_hessian(mol, start, N_INACTIVE, N_ACTIVE, dm1, dm2, fock, &
                           rows, cols, hessian, err)
      call check(error,.not. err%has_error(), "the restricted Hessian should build")
      if (allocated(error)) return

      ! The restriction has to have bought rotations, or this is the previous
      ! test again under another name: four across the subspace boundary.
      call rotation_parameters(n_mo, N_INACTIVE, N_ACTIVE, plain_rows, plain_cols)
      n_param = size(rows)
      call check(error, n_param, size(plain_rows) + 4, &
                 "splitting the active space in two should add the four rotations "// &
                 "that cross the boundary")
      if (allocated(error)) return

      allocate (numerical(n_param, n_param), forward(n_param))
      do k = 1, n_param
         kappa = 0.0_dp
         kappa(rows(k), cols(k)) = STEP
         kappa(cols(k), rows(k)) = -STEP
         call rotation_matrix(kappa, rotation)
         call pic_gemm(start, rotation, moved)
         call generalized_fock(mol, moved, N_INACTIVE, N_ACTIVE, dm1, dm2, fock, err)
         call orbital_gradient(fock, N_INACTIVE, N_ACTIVE, gradient, SUBSPACES)
         do l = 1, n_param
            forward(l) = gradient(rows(l), cols(l))
         end do
         deallocate (rotation, gradient)

         kappa = -kappa
         call rotation_matrix(kappa, rotation)
         call pic_gemm(start, rotation, moved)
         call generalized_fock(mol, moved, N_INACTIVE, N_ACTIVE, dm1, dm2, fock, err)
         call orbital_gradient(fock, N_INACTIVE, N_ACTIVE, gradient, SUBSPACES)
         do l = 1, n_param
            numerical(l, k) = (forward(l) - gradient(rows(l), cols(l)))/(2.0_dp*STEP)
         end do
         deallocate (rotation, gradient)
      end do
      call check(error,.not. err%has_error(), "the differenced gradients should build")
      if (allocated(error)) return
      numerical = 0.5_dp*(numerical + transpose(numerical))

      call check(error, maxval(abs(numerical - hessian)) < 1.0e-5_dp, &
                 "the analytic Hessian should equal the numerical derivative of "// &
                 "the restricted orbital gradient")

      call space%destroy()
      call mol%destroy()
   end subroutine test_restricted_hessian

   subroutine relaxed_gradient(mol, orbitals, n_inactive, n_active, n_alpha, n_beta, &
                               first, low, high, rows, cols, flat, err, ci, dm1, dm2, &
                               spin_penalty)
      !! The orbital gradient of the restricted energy, its CI solved here
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: orbitals(:, :)
      integer, intent(in) :: n_inactive, n_active, n_alpha, n_beta
      integer, intent(in) :: first(:), low(:), high(:), rows(:), cols(:)
      real(dp), intent(out) :: flat(:)
      type(error_t), intent(inout) :: err
      type(casci_result_t), intent(out) :: ci
      real(dp), allocatable, intent(out) :: dm1(:, :), dm2(:, :, :, :)
      logical, intent(in) :: spin_penalty   !! As `run_czt_ormas_ci`

      type(mcscf_fock_t) :: fock
      real(dp), allocatable :: gradient(:, :)
      integer :: l

      flat = 0.0_dp
      call run_czt_ormas_ci(mol, orbitals, n_inactive, n_active, n_alpha, n_beta, first, &
                            low, high, ci, err, tolerance=1.0e-11_dp, &
                            spin_penalty=spin_penalty)
      if (err%has_error()) return
      call ormas_density_matrices(ci%ormas, ci%ci_flat, dm1, dm2, err)
      call generalized_fock(mol, orbitals, n_inactive, n_active, dm1, dm2, fock, err)
      if (err%has_error()) return
      call orbital_gradient(fock, n_inactive, n_active, gradient, first)
      do l = 1, size(rows)
         flat(l) = gradient(rows(l), cols(l))
      end do
   end subroutine relaxed_gradient

   subroutine coupled_hessian_of(coordinates, atomic_numbers, symbols, n_electrons, &
                                 n_inactive, n_active, n_alpha, n_beta, first, low, high, &
                                 softened, error, above_another_spin, step)
      !! One partition of a molecule in STO-3G: every column of the coupled Hessian
      !!
      !! On the closed shell's Hartree-Fock orbitals turned off every symmetry,
      !! of `n_electrons`, which need not be the molecule's.
      real(dp), intent(in) :: coordinates(:, :)
      integer, intent(in) :: atomic_numbers(:)
      character(len=*), intent(in) :: symbols(:)
      integer, intent(in) :: n_electrons
      integer, intent(in) :: n_inactive, n_active, n_alpha, n_beta
      integer, intent(in) :: first(:), low(:), high(:)
      real(dp), intent(out) :: softened
         !! The largest change the CI vector's response makes to an element
      type(error_type), allocatable, intent(inout) :: error
      logical, intent(in), optional :: above_another_spin
         !! Whether the state is one with the next higher spin below it, which
         !! is checked, and the CI is solved with the penalty
      real(dp), intent(in), optional :: step
         !! Of the differences, in radians, 5e-4 if absent

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(casci_result_t) :: ci, scratch, higher
      type(orbital_hessian_operator_t) :: operator
      type(error_t) :: err
      real(dp), allocatable, target :: a_block(:, :, :, :), b_block(:, :, :, :)
      real(dp), allocatable :: dm1(:, :), dm2(:, :, :, :), other1(:, :), other2(:, :, :, :)
      real(dp), allocatable :: start(:, :), moved(:, :), kappa(:, :), rotation(:, :)
      real(dp), allocatable :: coupled(:, :), fixed(:, :), numerical(:, :), unit(:)
      real(dp), allocatable :: here(:)
      integer, allocatable :: rows(:), cols(:)
      integer :: n_ao, n_mo, i, j, k, n_param
      real(dp) :: spacing
      logical :: penalised
      real(dp), parameter :: POINT(4) = [-2.0_dp, -1.0_dp, 1.0_dp, 2.0_dp]
      real(dp), parameter :: WEIGHT(4) = [1.0_dp, -8.0_dp, 8.0_dp, -1.0_dp]/12.0_dp

      softened = 0.0_dp
      spacing = 5.0e-4_dp
      if (present(step)) spacing = step
      penalised = .false.
      if (present(above_another_spin)) penalised = above_another_spin
      call build_czt_molecule(atomic_numbers, symbols, coordinates, "sto-3g", mol, err)
      call run_czt_rhf(mol, n_electrons, 300, 1.0e-12_dp, 1.0e-10_dp, .false., scf, err)
      call check(error, scf%converged, "the SCF should converge")
      if (allocated(error)) return
      n_ao = size(scf%orbitals, 1)
      n_mo = size(scf%orbitals, 2)
      allocate (moved(n_ao, n_mo), start(n_ao, n_mo), kappa(n_mo, n_mo))
      kappa = 0.0_dp
      do j = 1, n_mo
         do i = j + 1, n_mo
            kappa(i, j) = 0.12_dp/real(i + j, dp)
            kappa(j, i) = -kappa(i, j)
         end do
      end do
      call rotation_matrix(kappa, rotation)
      call pic_gemm(scf%orbitals, rotation, start)

      call rotation_parameters(n_mo, n_inactive, n_active, rows, cols, first)
      n_param = size(rows)
      allocate (coupled(n_param, n_param), fixed(n_param, n_param))
      allocate (numerical(n_param, n_param), unit(n_param))
      allocate (here(n_param))
      call relaxed_gradient(mol, start, n_inactive, n_active, n_alpha, n_beta, first, low, &
                            high, rows, cols, here, err, ci, dm1, dm2, penalised)
      if (penalised) then
         call run_czt_ormas_ci(mol, start, n_inactive, n_active, n_alpha + 1, n_beta - 1, &
                               first, low, high, higher, err)
         call check(error, higher%energy < ci%energy - 1.0e-3_dp .and. ci%spin_penalised, &
                    "no higher spin lies below, which is what this case is for")
         if (allocated(error)) return
      end if
      call mo_integral_blocks(mol, start, n_inactive + n_active, a_block, b_block)
      call fock_from_blocks(mol, start, n_inactive, n_active, dm1, dm2, a_block, b_block, &
                            operator%fock)
      operator%a_block => a_block
      operator%b_block => b_block
      operator%dm1 = dm1
      operator%dm2 = dm2
      operator%n_inactive = n_inactive
      operator%n_active = n_active
      operator%rows = rows
      operator%cols = cols
      do k = 1, n_param
         unit = 0.0_dp
         unit(k) = 1.0_dp
         call operator%apply(unit, fixed(:, k), err)
      end do
      allocate (operator%response)
      operator%response_tolerance = 1.0e-10_dp
      associate (a => n_inactive + 1, b => n_inactive + n_active)
         call operator%response%prepare(ci%ormas, operator%fock%inactive(a:b, a:b), &
                                        a_block(a:b, a:b, a:b, a:b), ci%ci_flat, dm1, err)
      end associate
      do k = 1, n_param
         unit = 0.0_dp
         unit(k) = 1.0_dp
         call operator%apply(unit, coupled(:, k), err)
      end do
      call check(error,.not. err%has_error(), "the coupled Hessian should build")
      if (allocated(error)) return
      ! Nothing above told the response that another spin lies below.
      call check(error, operator%response%unsolved, 0, "a CI response was not solved")
      if (allocated(error)) return
      call check(error, operator%response%penalised .eqv. penalised, &
                 "the response should take the penalty on spin where it needs it, and only there")
      if (allocated(error)) return

      ! Four points: with the two of a plain central difference the error of
      ! the difference, not of the Hessian, is what is left.
      numerical = 0.0_dp
      do k = 1, n_param
         do i = 1, 4
            kappa = 0.0_dp
            kappa(rows(k), cols(k)) = POINT(i)*spacing
            kappa(cols(k), rows(k)) = -POINT(i)*spacing
            call rotation_matrix(kappa, rotation)
            call pic_gemm(start, rotation, moved)
            call relaxed_gradient(mol, moved, n_inactive, n_active, n_alpha, n_beta, first, &
                                  low, high, rows, cols, here, err, scratch, other1, &
                                  other2, penalised)
            numerical(:, k) = numerical(:, k) + WEIGHT(i)*here/spacing
         end do
      end do
      call check(error,.not. err%has_error(), "the differenced gradients should build")
      if (allocated(error)) return

      ! The gradient at rotated orbitals is with respect to a further rotation,
      ! so only the symmetric part of its derivative is the Hessian's.
      numerical = 0.5_dp*(numerical + transpose(numerical))
      coupled = 0.5_dp*(coupled + transpose(coupled))
      fixed = 0.5_dp*(fixed + transpose(fixed))
      call check(error, maxval(abs(numerical - coupled)) < 1.0e-6_dp, &
                 "the coupled Hessian should be the derivative of the gradient "// &
                 "with the CI solved again")
      softened = maxval(abs(coupled - fixed))
      call operator%response%destroy()
      call mol%destroy()
   end subroutine coupled_hessian_of

   subroutine off_symmetry(scf, orbitals)
      !! Hartree-Fock orbitals turned off every symmetry they have
      type(rhf_result_t), intent(in) :: scf
      real(dp), allocatable, intent(out) :: orbitals(:, :)

      real(dp), allocatable :: kappa(:, :), rotation(:, :)
      integer :: i, j, n_mo

      n_mo = size(scf%orbitals, 2)
      allocate (orbitals(size(scf%orbitals, 1), n_mo), kappa(n_mo, n_mo))
      kappa = 0.0_dp
      do j = 1, n_mo
         do i = j + 1, n_mo
            kappa(i, j) = 0.12_dp/real(i + j, dp)
            kappa(j, i) = -kappa(i, j)
         end do
      end do
      call rotation_matrix(kappa, rotation)
      call pic_gemm(scf%orbitals, rotation, orbitals)
   end subroutine off_symmetry

   subroutine test_coupled_step(error)
      !! One step of the orbitals and the CI vector together, against the same
      !! step on a Hessian with a CI response solved for every column
      !!
      !! The step, its curvature and the gain it predicts are the trust region's
      !! on that Hessian; the change of the CI vector is held to the response
      !! solved for the step by the densities it makes; and the gain to the energy
      !! itself, the CI solved again at orbitals moved a little. A factor wrong in
      !! the coupling, in the CI's change or in the gain shows in each of them,
      !! where a final energy would only be reached in more steps.
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(casci_result_t) :: ci, moved_ci
      type(orbital_hessian_operator_t) :: operator
      type(coupled_step_t) :: step, solved
      type(error_t) :: err
      real(dp), allocatable, target :: a_block(:, :, :, :), b_block(:, :, :, :)
      real(dp), allocatable :: dm1(:, :), dm2(:, :, :, :), start(:, :), moved(:, :)
      real(dp), allocatable :: fixed(:, :), coupled(:, :), unit(:), here(:), values(:)
      real(dp), allocatable :: dh(:, :), deri(:, :, :, :), kappa(:, :), rotation(:, :)
      real(dp), allocatable :: made1(:, :), made2(:, :, :, :), wanted1(:, :), wanted2(:, :, :, :)
      integer, allocatable :: rows(:), cols(:)
      real(dp) :: gain
      integer :: k, n_param, info, region
      integer, parameter :: N_INACTIVE = 3, N_ACTIVE = 4
      integer, parameter :: FIRST(2) = [1, 3], LOW(2) = [3, 0], HIGH(2) = [4, 1]
      real(dp), parameter :: TRUST(3) = [0.2_dp, 0.02_dp, 0.002_dp]
      real(dp), parameter :: MODEL_ERROR(3) = [1.0_dp, 0.1_dp, 1.0e-4_dp]
         !! Of the gain, over itself: the terms the model leaves out are third
         !! order, so it falls as the step does

      call build_czt_molecule(WATER_Z, WATER_SYM, WATER, "sto-3g", mol, err)
      call run_czt_rhf(mol, 10, 300, 1.0e-12_dp, 1.0e-10_dp, .false., scf, err)
      call check(error, scf%converged, "the SCF should converge")
      if (allocated(error)) return
      call off_symmetry(scf, start)
      associate (n_mo => size(start, 2), a => N_INACTIVE + 1, b => N_INACTIVE + N_ACTIVE)
         call rotation_parameters(n_mo, N_INACTIVE, N_ACTIVE, rows, cols, FIRST)
         n_param = size(rows)
         allocate (fixed(n_param, n_param), coupled(n_param, n_param), unit(n_param))
         allocate (here(n_param), values(n_param), kappa(n_mo, n_mo))
         call relaxed_gradient(mol, start, N_INACTIVE, N_ACTIVE, 2, 2, FIRST, LOW, HIGH, rows, &
                               cols, here, err, ci, dm1, dm2, .false.)
         call mo_integral_blocks(mol, start, b, a_block, b_block)
         call fock_from_blocks(mol, start, N_INACTIVE, N_ACTIVE, dm1, dm2, a_block, b_block, &
                               operator%fock)
         operator%a_block => a_block
         operator%b_block => b_block
         operator%dm1 = dm1
         operator%dm2 = dm2
         operator%n_inactive = N_INACTIVE
         operator%n_active = N_ACTIVE
         operator%rows = rows
         operator%cols = cols
         do k = 1, n_param
            unit = 0.0_dp
            unit(k) = 1.0_dp
            call operator%apply(unit, fixed(:, k), err)
         end do
         allocate (operator%response)
         operator%response_tolerance = 1.0e-11_dp
         call operator%response%prepare(ci%ormas, operator%fock%inactive(a:b, a:b), &
                                        a_block(a:b, a:b, a:b, a:b), ci%ci_flat, dm1, err)
         do k = 1, n_param
            unit = 0.0_dp
            unit(k) = 1.0_dp
            call operator%apply(unit, coupled(:, k), err)
         end do
      end associate
      ! Away from a stationary point only the symmetric part is second order.
      fixed = 0.5_dp*(fixed + transpose(fixed))
      coupled = 0.5_dp*(coupled + transpose(coupled))
      call pic_syev(coupled, values, jobz="V", uplo="U", info=info)
      call check(error, info == 0 .and. .not. err%has_error() .and. &
                 operator%response%unsolved == 0, "the solved Hessian should build")
      if (allocated(error)) return
      solved%model%modes = coupled
      solved%model%curvatures = values
      solved%model%slopes = matmul(transpose(coupled), here)

      allocate (moved, mold=start)
      do region = 1, size(TRUST)
         call coupled_newton_step(operator, operator%response, fixed, here, TRUST(region), &
                                  1.0e-7_dp, 0, step, err)
         call check(error, step%settled .and. .not. err%has_error(), "the step should converge")
         if (allocated(error)) return
         call solved%restrict(TRUST(region))
         call check(error, maxval(abs(step%rotation - solved%rotation)) < 1.0e-9_dp*TRUST(region), &
                    "the rotation should be the solved Hessian's")
         if (allocated(error)) return
         call check(error, step%predicted, solved%predicted, thr=1.0e-9_dp*solved%predicted, &
                    message="and so should the gain it predicts")
         if (allocated(error)) return

         ! What the change of the CI vector does to the densities.
         call operator%response%change_of_densities(step%ci_change, made1, made2, err)
         call operator%integral_change(step%rotation, dh, deri)
         call operator%response%respond(dh, deri, wanted1, wanted2, err, 1.0e-11_dp)
         call check(error, max(maxval(abs(made1 - wanted1)), maxval(abs(made2 - wanted2))) &
                    < 1.0e-9_dp*maxval(abs(wanted2)), &
                    "the change of the CI vector should be its response to the step")
         if (allocated(error)) return

         kappa = 0.0_dp
         do k = 1, n_param
            kappa(rows(k), cols(k)) = step%rotation(k)
            kappa(cols(k), rows(k)) = -step%rotation(k)
         end do
         if (allocated(rotation)) deallocate (rotation)
         call rotation_matrix(kappa, rotation)
         call pic_gemm(start, rotation, moved)
         call run_czt_ormas_ci(mol, moved, N_INACTIVE, N_ACTIVE, 2, 2, FIRST, LOW, HIGH, &
                               moved_ci, err, tolerance=1.0e-11_dp)
         gain = ci%energy - moved_ci%energy
         call check(error, abs(gain/step%predicted - 1.0_dp) < MODEL_ERROR(region), &
                    "the energy should fall by what the step says")
         if (allocated(error)) return
      end do
      call operator%response%destroy()
      call mol%destroy()
   end subroutine test_coupled_step

   subroutine test_excited_state(error)
      !! A state with another of its spin below it is never said to have a lowest
      !! curvature
      !!
      !! `H - E` is then negative on something, and the energy with the CI solved
      !! again has no minimum over the changes of the vector: whatever comes out
      !! of the search is no curvature. The state is an exact eigenvector, so
      !! nothing but the search can tell.
      !!
      !! The lowest state's mode comes with a change of the CI vector. The energy
      !! along the two of them, to second order, has to be half the curvature
      !! reported, converged or not: most of the change is what the CI undoes of
      !! the rotations between the subspaces.
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(casci_result_t) :: ci
      type(orbital_hessian_operator_t) :: operator
      type(coupled_step_t) :: mode
      type(error_t) :: err
      real(dp), allocatable, target :: a_block(:, :, :, :), b_block(:, :, :, :)
      real(dp), allocatable :: dm1(:, :), dm2(:, :, :, :), start(:, :), hamiltonian(:, :)
      real(dp), allocatable :: fixed(:, :), vector(:), values(:)
      real(dp), allocatable :: dh(:, :), deri(:, :, :, :), coupling(:), image(:)
      real(dp) :: worth
      integer, allocatable :: rows(:), cols(:)
      integer :: k, n, info, state
      integer, parameter :: N_INACTIVE = 3, N_ACTIVE = 4
      integer, parameter :: FIRST(2) = [1, 3], LOW(2) = [3, 0], HIGH(2) = [4, 1]

      call build_czt_molecule(WATER_Z, WATER_SYM, WATER, "sto-3g", mol, err)
      call run_czt_rhf(mol, 10, 300, 1.0e-12_dp, 1.0e-10_dp, .false., scf, err)
      call off_symmetry(scf, start)
      call run_czt_ormas_ci(mol, start, N_INACTIVE, N_ACTIVE, 2, 2, FIRST, LOW, HIGH, ci, err, &
                            tolerance=1.0e-12_dp)
      call check(error, scf%converged .and. .not. err%has_error(), "the CI should converge")
      if (allocated(error)) return
      call rotation_parameters(size(start, 2), N_INACTIVE, N_ACTIVE, rows, cols, FIRST)
      call mo_integral_blocks(mol, start, N_INACTIVE + N_ACTIVE, a_block, b_block)
      operator%a_block => a_block
      operator%b_block => b_block
      operator%n_inactive = N_INACTIVE
      operator%n_active = N_ACTIVE
      operator%rows = rows
      operator%cols = cols
      allocate (operator%response)

      n = size(ci%ci_flat)
      allocate (hamiltonian(n, n), vector(n), values(n))
      do state = 1, 3
         call ormas_density_matrices(ci%ormas, ci%ci_flat, dm1, dm2, err)
         call fock_from_blocks(mol, start, N_INACTIVE, N_ACTIVE, dm1, dm2, a_block, b_block, &
                               operator%fock)
         call orbital_hessian(mol, start, N_INACTIVE, N_ACTIVE, dm1, dm2, operator%fock, rows, &
                              cols, fixed, err)
         fixed = 0.5_dp*(fixed + transpose(fixed))
         operator%dm1 = dm1
         operator%dm2 = dm2
         associate (a => N_INACTIVE + 1, b => N_INACTIVE + N_ACTIVE)
            call operator%response%prepare(ci%ormas, operator%fock%inactive(a:b, a:b), &
                                           a_block(a:b, a:b, a:b, a:b), ci%ci_flat, dm1, err, &
                                           spin_penalty=.true.)
         end associate
         if (state == 1) then
            ! `H - E` over all there is but the state, from its products.
            do k = 1, n
               vector = 0.0_dp
               vector(k) = 1.0_dp
               call operator%response%project(vector)
               call operator%response%multiply(vector, hamiltonian(:, k))
            end do
            call pic_syev(hamiltonian, values, jobz="V", uplo="U", info=info)
            call check(error, info == 0 .and. values(1) > -1.0e-9_dp .and. &
                       values(2) > 1.0e-3_dp, "the first state should be the lowest")
            if (allocated(error)) return
         end if
         call coupled_softest_mode(operator, operator%response, fixed, mode, err)
         call check(error,.not. err%has_error(), "the search should run: "//err%get_message())
         if (allocated(error)) return
         call check(error, mode%settled .eqv. state == 1, &
                    merge("the lowest state should have a lowest curvature    ", &
                          "a state above another was said to have a curvature ", state == 1))
         if (allocated(error)) return
         if (state == 1) then
            allocate (image(n))
            call operator%integral_change(mode%rotation, dh, deri)
            call operator%response%perturb(dh, deri, coupling, err)
            call operator%response%multiply(mode%ci_change, image)
            worth = 0.5_dp*dot_product(mode%rotation, matmul(fixed, mode%rotation)) &
                    + 2.0_dp*dot_product(mode%ci_change, coupling) &
                    + dot_product(mode%ci_change, image)
            call check(error, worth, 0.5_dp*mode%lowest, thr=1.0e-10_dp, &
                       message="the change of the CI vector should be what makes the curvature")
            if (allocated(error)) return
         end if
         ci%ci_flat = hamiltonian(:, state + 1)
      end do
      call operator%response%destroy()
      call mol%destroy()
   end subroutine test_excited_state

   subroutine three_levels(levels, response, err)
      !! Two electrons in the first of three orbitals, of which one may leave it
      !!
      !! Without repulsion the states are the determinants' singlets and triplets,
      !! at the sums of `levels`.
      real(dp), intent(in) :: levels(3)                !! Hartree
      type(ormas_response_t), intent(out) :: response
      type(error_t), intent(inout) :: err

      type(ormas_space_t) :: space
      real(dp) :: h1e(3, 3), eri(3, 3, 3, 3)
      real(dp), allocatable :: vector(:), dm1(:, :), dm2(:, :, :, :)
      integer :: k

      call build_ormas_space([1, 2], 3, 1, 1, [1, 0], [2, 1], space, err)
      if (err%has_error()) return
      h1e = 0.0_dp
      eri = 0.0_dp
      do k = 1, 3
         h1e(k, k) = levels(k)
      end do
      allocate (vector(space%n_determinants))
      do k = 1, size(vector)
         vector = 0.0_dp
         vector(k) = 1.0_dp
         call ormas_density_matrices(space, vector, dm1, dm2, err)
         if (err%has_error()) return
         if (dm1(1, 1) > 1.5_dp) exit
      end do
      call response%prepare(space, h1e, eri, vector, dm1, err)
   end subroutine three_levels

   subroutine test_state_below(error)
      !! A state below this one that only a rotation between two subspaces makes
      !!
      !! The changes of the CI vector the orbitals ask for have no part in it
      !! here, so no vector held can give it away: the energy of what the
      !! rotation itself makes of the state has to.
      type(error_type), allocatable, intent(out) :: error
      type(made_up_orbitals_t) :: orbitals
      type(ormas_response_t) :: response
      type(coupled_step_t) :: mode
      type(error_t) :: err
      real(dp) :: fixed(3, 3)
      integer :: k
      real(dp), parameter :: SECOND(2) = [-0.95_dp, -1.05_dp]
         !! Hartree, the level of orbital 2: above that of orbital 1, and below

      orbitals%coupling = 0.1_dp
      fixed = 0.0_dp
      do k = 1, 3
         fixed(k, k) = 0.2_dp + 0.1_dp*real(k, dp)
      end do
      do k = 1, 2
         call three_levels([-1.0_dp, SECOND(k), -0.2_dp], response, err)
         call coupled_softest_mode(orbitals, response, fixed, mode, err)
         call check(error,.not. err%has_error(), "the search should run: "//err%get_message())
         if (allocated(error)) return
         call check(error, mode%settled .eqv. k == 1, &
                    merge("the lowest state should have a lowest curvature    ", &
                          "a state below was in plain sight and went unnoticed", k == 1))
         if (allocated(error)) return
         call response%destroy()
      end do
   end subroutine test_state_below

   subroutine test_rounding(error)
      !! Two modes of one negative curvature, told apart by the last bits alone
      !!
      !! A diagonaliser returns whatever basis of the two those bits ask for. The
      !! way taken off a saddle, and the softest mode, must not follow them.
      type(error_type), allocatable, intent(out) :: error
      type(made_up_orbitals_t) :: orbitals
      type(ormas_response_t) :: response
      type(coupled_step_t) :: step(2), mode(2)
      type(error_t) :: err
      real(dp) :: fixed(3, 3), gradient(3)
      integer :: k
      real(dp), parameter :: LAST_BITS = 1.0e-14_dp

      call three_levels([-1.0_dp, -0.9_dp, -0.2_dp], response, err)
      gradient = 0.0_dp
      do k = 1, 2
         fixed = 0.0_dp
         fixed(1, 1) = -0.1_dp
         fixed(2, 2) = -0.1_dp
         fixed(3, 3) = 0.5_dp
         if (k == 1) then
            fixed(1, 1) = fixed(1, 1) - LAST_BITS
         else
            fixed(1, 2) = LAST_BITS
            fixed(2, 1) = LAST_BITS
         end if
         call coupled_newton_step(orbitals, response, fixed, gradient, 0.1_dp, 1.0e-6_dp, 0, &
                                  step(k), err)
         call coupled_softest_mode(orbitals, response, fixed, mode(k), err)
         call check(error, step(k)%settled .and. mode(k)%settled .and. .not. err%has_error(), &
                    "both searches should end")
         if (allocated(error)) return
         call check(error, maxval(abs(step(k)%rotation)), 0.1_dp, thr=1.0e-3_dp, &
                    message="a way down should be followed as far as the region goes")
         if (allocated(error)) return
      end do
      call check(error, maxval(abs(step(1)%rotation - step(2)%rotation)) < 1.0e-10_dp, &
                 "the last bits chose the way off a saddle")
      if (allocated(error)) return
      call check(error, maxval(abs(mode(1)%rotation - mode(2)%rotation)) < 1.0e-10_dp, &
                 "the last bits chose the softest mode")
      call response%destroy()
   end subroutine test_rounding

   subroutine made_up_apply(this, x, hx, error)
      !! No Hessian of its own: the tests hand theirs over
      class(made_up_orbitals_t), intent(inout) :: this
      real(dp), intent(in) :: x(:)
      real(dp), intent(out) :: hx(:)
      type(error_t), intent(inout) :: error

      hx = this%coupling*x
      call error%set(ERROR_VALIDATION, "the made-up orbitals have no Hessian")
   end subroutine made_up_apply

   subroutine made_up_integral_change(this, rotation, dh1e, deri)
      !! The last rotation puts `coupling` between orbitals 1 and 3
      class(made_up_orbitals_t), intent(in) :: this
      real(dp), intent(in) :: rotation(:)
      real(dp), allocatable, intent(out) :: dh1e(:, :), deri(:, :, :, :)

      allocate (dh1e(3, 3), deri(3, 3, 3, 3), source=0.0_dp)
      dh1e(1, 3) = this%coupling*rotation(3)
      dh1e(3, 1) = dh1e(1, 3)
   end subroutine made_up_integral_change

   subroutine made_up_density_gradient(this, ddm1, ddm2, gradient)
      !! The derivative of `integral_change` against a change of the density
      class(made_up_orbitals_t), intent(in) :: this
      real(dp), intent(in) :: ddm1(:, :), ddm2(:, :, :, :)
      real(dp), intent(out) :: gradient(:)

      gradient = 0.0_dp*ddm2(1, 1, 1, 1)
      gradient(3) = this%coupling*(ddm1(1, 3) + ddm1(3, 1))
   end subroutine made_up_density_gradient

   function made_up_active_pairs(this) result(pairs)
      class(made_up_orbitals_t), intent(in) :: this
      integer, allocatable :: pairs(:, :)

      allocate (pairs(2, 3), source=0)
      if (this%coupling < 0.0_dp) return
      pairs(:, 1) = [2, 1]
      pairs(:, 2) = [3, 1]
   end function made_up_active_pairs

   subroutine test_coupled_hessian(error)
      !! The Hessian with the CI vector's response, for windows left open
      !!
      !! The energy an ORMAS-SCF minimises has its CI solved again at every set
      !! of orbitals. The Hessian at fixed CI is not its second derivative, and
      !! this checks both that and what is.
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: softened

      ! One hole in the lower two orbitals; the same with three of the other
      ! spin, where nothing is halved; and beside a subspace held full, which
      ! the CI leaves out.
      call coupled_hessian_of(WATER, WATER_Z, WATER_SYM, 10, 3, 4, 2, 2, [1, 3], [3, 0], &
                              [4, 1], softened, error)
      if (allocated(error)) return
      call check(error, softened > 0.1_dp, "the response should not be a correction")
      if (allocated(error)) return
      call coupled_hessian_of(WATER, WATER_Z, WATER_SYM, 10, 1, 6, 5, 3, [1, 3], [3, 3], &
                              [4, 5], softened, error)
      if (allocated(error)) return
      call coupled_hessian_of(WATER, WATER_Z, WATER_SYM, 10, 1, 6, 4, 4, [1, 2, 4], &
                              [2, 3, 2], [2, 4, 3], softened, error)
      if (allocated(error)) return

      ! A doublet with a quartet below it: nitrogen beside a hydrogen molecule,
      ! in the orbitals of the cation. Other doublets are near, and at the
      ! usual step the difference's own error is 5e-6.
      call coupled_hessian_of(NITROGEN_BY_H2, [7, 1, 1], ["N ", "H ", "H "], 8, 1, 6, 4, 3, &
                              [1, 3], [3, 3], [4, 4], softened, error, &
                              above_another_spin=.true., step=2.0e-4_dp)
   end subroutine test_coupled_hessian

   subroutine test_symmetric_guess(error)
      !! A symmetric starting guess must not be kept to its symmetry
      !!
      !! Water is C2v and its Hartree-Fock orbitals come out symmetry adapted.
      !! Reaching the CAS(6,5) minimum in STO-3G means exchanging orbitals of
      !! different irreducible representations, and that rotation is
      !! symmetry-forbidden: its gradient is *exactly* zero at a symmetric point
      !! and stays exactly zero. So a first-order optimiser converges -- cleanly,
      !! monotonically, to a max gradient of 1e-9 -- 1.7 millihartree above the
      !! answer, and reports success. Nobody asked for symmetry; it was
      !! inherited from the guess.
      !!
      !! Where it stops, at -75.009717745820, is not a saddle but a second
      !! minimum: every curvature is positive, 2e-3 the lowest at fixed CI and
      !! 4e-4 with the CI relaxed. So the result does depend on the start in
      !! general, and this optimiser ends there too from 5 of 40 randomly
      !! rotated ones. What is asked here is less and is true: from the
      !! symmetric orbitals, and from the same ones nudged off the symmetry, it
      !! follows the negative curvature it meets on the way and reaches the
      !! lower minimum both times. Ignore that curvature and the two runs differ
      !! by 1.7 millihartree, a million times the threshold below.
      !!
      !! PySCF's own CASSCF, started from its own Hartree-Fock orbitals, stops
      !! at the higher one; the reference below is what it reaches from
      !! randomly rotated starting orbitals instead, which it does from about
      !! one start in ten.
      !!
      !! The gradient is asked for at 1e-8 rather than the 1e-6 the other cases
      !! use, which is a second thing this checks. A Newton step near the
      !! solution is worth `g^2/H`, so at 1e-7 it buys about 1e-13 -- less than
      !! the energy can report. A line search that insists on seeing the energy
      !! fall is measuring its own noise by then, and stalls a decade or two
      !! above whatever was asked for. Every other case here asks for so little
      !! that it would never find out.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      type(casscf_result_t) :: plain, nudged
      real(dp) :: casci_energy
      logical :: ok

      real(dp), parameter :: REFERENCE = -75.011410782031_dp
      real(dp), parameter :: HIGHER_MINIMUM = -75.009717745820_dp

      call run_casscf(WATER_Z, WATER_SYM, WATER, "sto-3g", 10, 2, 5, 3, 3, &
                      200, casci_energy, plain, err, ok, gradient_tol=1.0e-8_dp)
      call check(error, ok, "the calculation from the symmetric guess should run")
      if (allocated(error)) return

      call run_casscf(WATER_Z, WATER_SYM, WATER, "sto-3g", 10, 2, 5, 3, 3, &
                      200, casci_energy, nudged, err, ok, kick=0.05_dp, &
                      gradient_tol=1.0e-8_dp)
      call check(error, ok, "the calculation from the nudged guess should run")
      if (allocated(error)) return

      call check(error, plain%converged, "and it should reach a gradient of 1e-8 "// &
                 "rather than stalling once the steps are worth less than the "// &
                 "energy can resolve")
      if (allocated(error)) return

      call check(error, plain%energy, nudged%energy, &
                 "a nudge off the symmetry the starting orbitals happened to have "// &
                 "must not change where these two runs stop", thr=1.0e-9_dp)
      if (allocated(error)) return

      call check(error, plain%energy < HIGHER_MINIMUM - 1.0e-4_dp, &
                 "and it must be below the minimum the symmetric guess leads a "// &
                 "first-order optimiser to")
      if (allocated(error)) return

      call check(error, plain%energy, REFERENCE, &
                 "water STO-3G CAS(6,5) against PySCF from rotated starting "// &
                 "orbitals", thr=1.0e-9_dp)
   end subroutine test_symmetric_guess

   ! ==========================================================================
   !  End to end: a JSON deck, through every hop, to an energy
   ! ==========================================================================
   !
   ! The cases above drive `run_czt_casscf` directly, which is the right way
   ! to test the physics and says nothing whatever about whether a user can
   ! reach it. These two close that gap. Everything between the deck and the
   ! number is real -- the schema validator, the reader, the config adapter, the
   ! method factory and the bridge -- and the only thing done by hand is
   ! building the `physical_fragment_t`, exactly as `unfragmented_calculation`
   ! builds it for a driver run.
   !
   ! The energies are the same PySCF references the direct cases use, so a
   ! discrepancy here is a plumbing fault by construction: the physics has
   ! already been checked against the same numbers earlier in this file.

   subroutine write_deck(method, n_active_electrons, n_active_orbitals, molecule, &
                         basis, ormas, max_macro_iter)
      !! A minimal single-molecule deck asking for a complete active space
      character(len=*), intent(in) :: method
      integer, intent(in) :: n_active_electrons, n_active_orbitals
      character(len=*), intent(in) :: molecule   !! Body of molecules[0]
      character(len=*), intent(in), optional :: basis   !! Default cc-pVDZ
      character(len=*), intent(in), optional :: ormas   !! Body of keywords.mcscf.ormas
      integer, intent(in), optional :: max_macro_iter   !! Default 200

      integer :: unit
      character(len=32) :: electrons, orbitals, macro

      write (electrons, "(i0)") n_active_electrons
      write (orbitals, "(i0)") n_active_orbitals
      macro = "200"
      if (present(max_macro_iter)) write (macro, "(i0)") max_macro_iter

      open (newunit=unit, file=DECK, status="replace", action="write")
      write (unit, "(A)") "{"
      write (unit, "(A)") '  "schema": {"name": "mcscf-e2e", "version": "1.0"},'
      if (present(basis)) then
         write (unit, "(A)") '  "model": {"method": "'//method//'", "basis": "'// &
            basis//'"},'
      else
         write (unit, "(A)") '  "model": {"method": "'//method//'", "basis": "cc-pvdz"},'
      end if
      write (unit, "(A)") '  "driver": "Energy",'
      write (unit, "(A)") '  "keywords": {'
      ! The same 1e-12 the direct cases ask their reference SCFs for, and no
      ! tighter: the threaded Fock builds do not reproduce the last bit.
      write (unit, "(A)") '    "scf": {"tolerance": 1.0e-12, "maxiter": 300},'
      write (unit, "(A)") '    "mcscf": {"n_active_electrons": '//trim(electrons)//','
      write (unit, "(A)") '              "n_active_orbitals": '//trim(orbitals)//','
      if (present(ormas)) write (unit, "(A)") '              "ormas": {'//ormas//'},'
      write (unit, "(A)") '              "max_macro_iter": '//trim(macro)//'}'
      write (unit, "(A)") "  },"
      write (unit, "(A)") '  "molecules": [{'//molecule//"}]"
      write (unit, "(A)") "}"
      close (unit)
   end subroutine write_deck

   subroutine remove_deck()
      integer :: unit
      logical :: exists

      inquire (file=DECK, exist=exists)
      if (.not. exists) return
      open (newunit=unit, file=DECK, status="old")
      close (unit, status="delete")
   end subroutine remove_deck

   subroutine run_deck(atomic_numbers, coordinates, energy, ok, message, multiplicity)
      !! Read the scratch deck, build the method it names, and run it
      integer, intent(in) :: atomic_numbers(:)
      real(dp), intent(in) :: coordinates(:, :)
      real(dp), intent(out) :: energy
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: message
      integer, intent(in), optional :: multiplicity   !! The deck's, default 1

      type(mqc_config_t) :: config
      type(driver_config_t) :: driver
      class(qc_method_t), allocatable :: method
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result
      type(error_t) :: parse_error

      energy = 0.0_dp
      ok = .false.
      message = ""

      call read_json_config_file(DECK, config, parse_error)
      if (parse_error%has_error()) then
         message = "the deck did not parse: "//parse_error%get_message()
         return
      end if
      call config_to_driver(config, driver)

      ! What `unfragmented_calculation` does with the whole system, minus the
      ! parts that need a driver. The geometry comes from the parameters above
      ! rather than being read back out of the config, so a change in how the
      ! reader stores coordinates cannot make this test agree with itself.
      fragment%n_atoms = size(atomic_numbers)
      fragment%n_caps = 0
      allocate (fragment%element_numbers(fragment%n_atoms))
      allocate (fragment%coordinates(3, fragment%n_atoms))
      fragment%element_numbers = atomic_numbers
      fragment%coordinates = coordinates
      fragment%charge = 0
      fragment%multiplicity = 1
      if (present(multiplicity)) fragment%multiplicity = multiplicity
      call fragment%compute_nelec()

      allocate (method, source=create_method(driver%method_config))
      call method%calc_energy(fragment, result)
      if (result%has_error) then
         message = result%error%get_message()
         call fragment%destroy()
         return
      end if

      energy = result%energy%total()
      ok = result%has_energy
      call fragment%destroy()
   end subroutine run_deck

   subroutine test_deck_casscf(error)
      !! `"method": "casscf"` in a deck reaches the orbital optimiser
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: energy
      logical :: ok
      character(len=:), allocatable :: message

      real(dp), parameter :: NITROGEN_REFERENCE = -109.090018071393_dp
      real(dp), parameter :: WATER_VALENCE_REFERENCE = -75.011410782031_dp

      call write_deck("casscf", 6, 6, '"symbols": ["N", "N"], '// &
                      '"geometry": [0.0, 0.0, -1.0371, 0.0, 0.0, 1.0371], '// &
                      '"molecular_charge": 0, "molecular_multiplicity": 1')
      call run_deck(NITROGEN_Z, NITROGEN, energy, ok, message)
      call remove_deck()
      call check(error, ok, "a CASSCF deck should produce an energy: "//message)
      if (allocated(error)) return
      call check(error, energy, NITROGEN_REFERENCE, &
                 "N2 CAS(6,6) from a deck, against PySCF", thr=1.0e-9_dp)
      if (allocated(error)) return

      ! A second molecule, a second basis and a different active space, so a
      ! CAS(6,6) or a cc-pVDZ hard-coded anywhere in the plumbing could not pass
      ! both cases.
      !
      ! Water's full valence space rather than its CAS(4,4) in cc-pVDZ, because
      ! that case used to stall non-reproducibly and made this test fail about
      ! one run in ten for reasons having nothing to do with the plumbing it
      ! checks. `water_casscf_against_pyscf` above keeps it and says what it
      ! used to cost; a deck test wants a molecule whose convergence is not
      ! itself the experiment.
      call write_deck("casscf", 6, 5, '"symbols": ["O", "H", "H"], '// &
                      '"geometry": [0.0, 0.0, 0.0, 0.0, -1.4308, 1.1078, '// &
                      '0.0, 1.4308, 1.1078], '// &
                      '"molecular_charge": 0, "molecular_multiplicity": 1', &
                      basis="sto-3g")
      call run_deck(WATER_Z, WATER, energy, ok, message)
      call remove_deck()
      call check(error, ok, "a CASSCF deck on water should produce an energy: "//message)
      if (allocated(error)) return
      call check(error, energy, WATER_VALENCE_REFERENCE, &
                 "water STO-3G CAS(6,5) from a deck, against PySCF", thr=1.0e-9_dp)
   end subroutine test_deck_casscf

   subroutine test_deck_ormas_scf(error)
      !! An occupation-restricted CASSCF from a deck, on a singlet with a triplet below
      !!
      !! O2 at 2.282 bohr in 6-31G, eight electrons in six orbitals with at
      !! least six in the first five. On the Hartree-Fock orbitals the lowest
      !! state of the restricted space is a triplet, -149.579656893 against
      !! -149.553999016 hartree for the first singlet. The reference is PySCF's
      !! CASSCF with `internal_rotation` and a dense CI over the same
      !! determinants, the spin held by a penalty.
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: energy
      logical :: ok
      character(len=:), allocatable :: message

      real(dp), parameter :: SINGLET = -149.603425510301_dp

      call write_deck("casscf", 8, 6, OXYGEN_MOLECULE, basis="6-31g", ormas=OXYGEN_ORMAS)
      call run_deck([8, 8], OXYGEN, energy, ok, message)
      call remove_deck()
      call check(error, ok, "an ORMAS CASSCF deck should produce an energy: "//message)
      if (allocated(error)) return
      call check(error, energy, SINGLET, &
                 "the restricted O2 singlet from a deck, against PySCF", thr=1.0e-8_dp)
   end subroutine test_deck_ormas_scf

   subroutine test_deck_ormas_scf_singlet(error)
      !! An open window on a stretched molecule whose lowest root is a triplet
      !!
      !! C2 in STO-3G, eight electrons in eight orbitals with one hole allowed
      !! in the first. At both distances the orbitals of a triplet are a
      !! minimum too, and a deck asking for a singlet used to be given its
      !! energy, -74.626216964 and -74.550014571 hartree. The references are
      !! `tools/ormas_reference/ormas_scf_reference.py`'s, which minimises over
      !! PySCF's full CI with the spin held by PySCF's own operator.
      !!
      !! At 3.4 bohr that script finds two singlets. BFGS from the
      !! Hartree-Fock orbitals ends at -74.526241438, and two starts in six at
      !! the lower one asked for here, which this optimiser goes to since it
      !! looks for ways down that the gradient has no part in.
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: energy, geometry(3, 2)
      logical :: ok
      integer :: k
      character(len=:), allocatable :: message
      character(len=3) :: apart

      real(dp), parameter :: DISTANCE(2) = [2.9_dp, 3.4_dp]
      real(dp), parameter :: SINGLET(2) = [-74.616937870051_dp, -74.527385673549_dp]

      do k = 1, 2
         write (apart, "(f3.1)") DISTANCE(k)
         geometry = 0.0_dp
         geometry(3, 2) = DISTANCE(k)
         call write_deck("casscf", 8, 8, '"symbols": ["C", "C"], '// &
                         '"geometry": [0.0, 0.0, 0.0, 0.0, 0.0, '//apart//'], '// &
                         '"molecular_charge": 0, "molecular_multiplicity": 1', &
                         basis="sto-3g", ormas='"subspaces": [1, 2], '// &
                         '"min_electrons": [1, 6], "max_electrons": [2, 7]')
         call run_deck([6, 6], geometry, energy, ok, message)
         call remove_deck()
         call check(error, ok, "C2 at "//apart//" bohr should have an energy: "//message)
         if (allocated(error)) return
         call check(error, energy, SINGLET(k), thr=1.0e-9_dp, &
                    message="C2 at "//apart//" bohr, the restricted singlet against PySCF")
         if (allocated(error)) return
      end do
   end subroutine test_deck_ormas_scf_singlet

   subroutine test_deck_ormas_scf_triplet(error)
      !! An open window on a triplet that has a quintet below it
      !!
      !! B2 in STO-3G at 1.6 Angstrom, six electrons in eight orbitals with one
      !! hole allowed in the first. The state is not the lowest root of the
      !! determinants it is solved in, so `H - E` is not positive and the CI
      !! vector's response, solved without the penalty the CI was, gives the
      !! orbitals a curvature they do not have: this stopped at a gradient of
      !! 2e-6 on a saddle that is not there. The reference is
      !! `tools/ormas_reference/ormas_scf_reference.py`'s, the same from four
      !! starts.
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: energy
      logical :: ok
      character(len=:), allocatable :: message

      real(dp), parameter :: BORON(3, 2) = reshape( &
                             [0.0_dp, 0.0_dp, 0.0_dp, &
                              0.0_dp, 0.0_dp, 3.0235617993_dp], [3, 2])
      real(dp), parameter :: TRIPLET = -48.509215713915_dp

      call write_deck("casscf", 6, 8, '"symbols": ["B", "B"], '// &
                      '"geometry": [0.0, 0.0, 0.0, 0.0, 0.0, 1.6], '// &
                      '"molecular_charge": 0, "molecular_multiplicity": 3', &
                      basis="sto-3g", ormas='"subspaces": [1, 2], '// &
                      '"min_electrons": [1, 4], "max_electrons": [2, 5]')
      call run_deck([5, 5], BORON, energy, ok, message, multiplicity=3)
      call remove_deck()
      call check(error, ok, "the B2 triplet should have an energy: "//message)
      if (allocated(error)) return
      call check(error, energy, TRIPLET, thr=1.0e-9_dp, &
                 message="the restricted B2 triplet against PySCF")
   end subroutine test_deck_ormas_scf_triplet

   subroutine test_deck_ormas_scf_refused(error)
      !! What stops an occupation-restricted CASSCF reaches the deck's result
      !!
      !! Once an optimisation out of iterations, once an error from inside it.
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: energy
      logical :: ok
      character(len=:), allocatable :: message

      call write_deck("casscf", 8, 6, OXYGEN_MOLECULE, basis="6-31g", ormas=OXYGEN_ORMAS, &
                      max_macro_iter=2)
      call run_deck([8, 8], OXYGEN, energy, ok, message)
      call remove_deck()
      call check(error,.not. ok, "two iterations do not converge it, and it has no energy")
      if (allocated(error)) return
      call check(error, index(message, "did not reach an orbital gradient") > 0, &
                 "the refusal should say the optimisation did not converge: "//message)
      if (allocated(error)) return

      call write_deck("casscf", 8, 6, OXYGEN_MOLECULE, basis="6-31g", &
                      ormas='"subspaces": [1, 6], "min_electrons": [6, 4], '// &
                      '"max_electrons": [8, 4]')
      call run_deck([8, 8], OXYGEN, energy, ok, message)
      call remove_deck()
      call check(error,.not. ok, "four electrons do not fit in one orbital")
      if (allocated(error)) return
      call check(error, len(message) > 0, "and the refusal should say so")
   end subroutine test_deck_ormas_scf_refused

   subroutine test_deck_casci(error)
      !! `"method": "casci"` reaches the same active space with fixed orbitals
      !!
      !! The spelling is the whole test. Both names parse to METHOD_TYPE_MCSCF,
      !! so if the reader stopped recovering the distinction this deck would
      !! silently run a CASSCF -- a *lower* energy, converged, and correct for a
      !! calculation nobody asked for. Which is why this asserts an equality
      !! against the CASCI reference and not merely a bound.
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: energy
      logical :: ok
      character(len=:), allocatable :: message

      real(dp), parameter :: REFERENCE = -109.021781262623_dp

      call write_deck("casci", 6, 6, '"symbols": ["N", "N"], '// &
                      '"geometry": [0.0, 0.0, -1.0371, 0.0, 0.0, 1.0371], '// &
                      '"molecular_charge": 0, "molecular_multiplicity": 1')
      call run_deck(NITROGEN_Z, NITROGEN, energy, ok, message)
      call remove_deck()
      call check(error, ok, "a CASCI deck should produce an energy: "//message)
      if (allocated(error)) return
      call check(error, energy, REFERENCE, &
                 "N2 CAS(6,6) CASCI from a deck, against PySCF", thr=1.0e-9_dp)
   end subroutine test_deck_casci

end module test_mqc_mcscf

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_mcscf, only: collect_mqc_mcscf_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_mcscf", collect_mqc_mcscf_tests)]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if
end program tester
