module test_mqc_physical_fragment
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use mqc_physical_fragment, only: to_angstrom, to_bohr, initialize_system_geometry, &
                                    build_fragment_from_indices, &
                                    redistribute_cap_gradients, &
                                    accumulate_fragment_shielding, accumulate_fragment_pair_matrix, &
                                    system_geometry_t, physical_fragment_t, &
                                    check_system_geometry, severed_bond_pairs
   use mqc_config_types, only: bond_t
   use mqc_error, only: error_t
   use pic_types, only: dp, int64
   use mqc_result_types, only: calculation_result_t
   use mqc_gmbe_fragment_distribution_scheme, only: assemble_pie_shieldings
   implicit none
   private
   public :: collect_mqc_physical_fragment_tests

   ! Tolerance for floating point comparisons
   real(dp), parameter :: tol = 1.0e-8_dp

   ! Test file paths - use /tmp/ to avoid working directory issues with FPM
   character(len=*), parameter :: TEST_WATER_MONOMER = "/tmp/test_water_monomer.xyz"
   character(len=*), parameter :: TEST_WATER_TRIMER = "/tmp/test_water_trimer.xyz"
   character(len=*), parameter :: TEST_MISMATCHED = "/tmp/test_mismatched.xyz"

contains

   !! Collect all exported unit tests
   subroutine collect_mqc_physical_fragment_tests(testsuite)
      !! Collection of tests
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("unit_conversions_angstrom_to_bohr", test_angstrom_to_bohr), &
                  new_unittest("unit_conversions_bohr_to_angstrom", test_bohr_to_angstrom), &
                  new_unittest("unit_conversions_round_trip", test_unit_conversions_round_trip), &
                  new_unittest("initialize_system_geometry_valid", test_initialize_system_geometry), &
                  new_unittest("geometry_check_accepts_a_real_molecule", test_geometry_check_accepts), &
                  new_unittest("geometry_check_finds_a_repeated_atom", test_geometry_check_finds_repeat), &
                  new_unittest("geometry_check_is_not_fooled_by_a_flat_molecule", test_geometry_check_flat), &
                  new_unittest("geometry_check_allows_a_shared_coordinate", test_geometry_check_shared_coord), &
                  new_unittest("initialize_system_geometry_invalid", test_initialize_system_invalid), &
                  new_unittest("build_fragment_single_monomer", test_build_fragment_single), &
                  new_unittest("build_fragment_multiple_monomers", test_build_fragment_multiple), &
                  new_unittest("fragment_destroy", test_fragment_destroy_proc), &
                  new_unittest("system_destroy", test_system_destroy_proc), &
                  new_unittest("h_cap_single_broken_bond", test_h_cap_single_broken), &
                  new_unittest("cap_gradient_default_is_old_rule", test_cap_gradient_unscaled), &
                  new_unittest("cap_gradient_splits_when_scaled", test_cap_gradient_scaled), &
                  new_unittest("cap_shielding_is_dropped", test_cap_shielding_dropped), &
                  new_unittest("cap_pairs_are_dropped", test_cap_pairs_dropped), &
                  new_unittest("pie_shieldings_of_agreeing_terms", test_pie_shieldings_agree), &
                  new_unittest("pie_shieldings_need_every_term", test_pie_shieldings_missing), &
                  new_unittest("h_cap_no_broken_bonds", test_h_cap_no_broken), &
                  new_unittest("h_cap_dimer_intact_internal", test_h_cap_dimer_intact), &
                  new_unittest("h_cap_positions_and_elements", test_h_cap_positions), &
                  new_unittest("severed_bonds_join_only_adjacent_links_of_a_chain", &
                               test_severed_chain_adjacent_only), &
                  new_unittest("severed_bonds_join_nothing_when_no_bond_was_cut", &
                               test_severed_none_without_a_cut) &
                  ]
   end subroutine collect_mqc_physical_fragment_tests

   subroutine test_angstrom_to_bohr(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: bohr_val

      ! 1 Angstrom should be approximately 1.889726 Bohr
      bohr_val = to_bohr(1.0_dp)
      call check(error, abs(bohr_val - 1.889726_dp) < 1.0e-5_dp, &
                 "1 Angstrom should convert to approximately 1.889726 Bohr")
   end subroutine test_angstrom_to_bohr

   subroutine test_bohr_to_angstrom(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: angstrom_val

      ! 1 Bohr should be approximately 0.529177 Angstrom
      angstrom_val = to_angstrom(1.0_dp)
      call check(error, abs(angstrom_val - 0.529177_dp) < 1.0e-5_dp, &
                 "1 Bohr should convert to approximately 0.529177 Angstrom")
   end subroutine test_bohr_to_angstrom

   subroutine test_unit_conversions_round_trip(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: original, converted

      original = 5.0_dp
      converted = to_angstrom(to_bohr(original))
      call check(error, abs(converted - original) < tol, &
                 "Round trip conversion should preserve value")
   end subroutine test_unit_conversions_round_trip

   subroutine test_initialize_system_geometry(error)
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys_geom
      type(error_t) :: parse_error

      ! Create test files
      call create_test_water_trimer()

      ! Initialize system geometry
      call initialize_system_geometry(TEST_WATER_TRIMER, TEST_WATER_MONOMER, &
                                      sys_geom, parse_error)

      if (parse_error%has_error()) then
         call check(error, .false., "Failed to initialize system: "//parse_error%get_message())
         call cleanup_test_files()
         return
      end if

      ! Check that system was initialized correctly
      call check(error, sys_geom%n_monomers, 3, "Should have 3 monomers")
      if (allocated(error)) then
         call sys_geom%destroy()
         call cleanup_test_files()
         return
      end if

      call check(error, sys_geom%atoms_per_monomer, 3, "Should have 3 atoms per monomer")
      if (allocated(error)) then
         call sys_geom%destroy()
         call cleanup_test_files()
         return
      end if

      call check(error, sys_geom%total_atoms, 9, "Should have 9 total atoms")
      if (allocated(error)) then
         call sys_geom%destroy()
         call cleanup_test_files()
         return
      end if

      ! Check that coordinates are allocated
      call check(error, allocated(sys_geom%coordinates), &
                 "Coordinates should be allocated")
      if (allocated(error)) then
         call sys_geom%destroy()
         call cleanup_test_files()
         return
      end if

      call check(error, allocated(sys_geom%element_numbers), &
                 "Element numbers should be allocated")

      call sys_geom%destroy()
      call cleanup_test_files()
   end subroutine test_initialize_system_geometry

   subroutine test_initialize_system_invalid(error)
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys_geom
      type(error_t) :: parse_error

      ! Create test files with mismatched sizes
      call create_test_water_trimer()
      call create_mismatched_monomer()

      ! Initialize system geometry - should fail
      call initialize_system_geometry(TEST_WATER_TRIMER, TEST_MISMATCHED, &
                                      sys_geom, parse_error)

      call check(error, parse_error%has_error(), "Should fail with mismatched monomer size")

      call cleanup_test_files()
      call delete_file(TEST_MISMATCHED)
   end subroutine test_initialize_system_invalid

   subroutine test_build_fragment_single(error)
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys_geom
      type(physical_fragment_t) :: fragment
      type(error_t) :: parse_error
      integer :: stat
      character(len=:), allocatable :: errmsg

      call create_test_water_trimer()

      call initialize_system_geometry(TEST_WATER_TRIMER, TEST_WATER_MONOMER, &
                                      sys_geom, parse_error)

      if (parse_error%has_error()) then
         call check(error, .false., "Failed to initialize system")
         call cleanup_test_files()
         return
      end if

      ! Build fragment from first monomer only
      call build_fragment_from_indices(sys_geom, [1], fragment, parse_error)

      call check(error, fragment%n_atoms, 3, "Fragment should have 3 atoms")
      if (allocated(error)) then
         call fragment%destroy()
         call sys_geom%destroy()
         call cleanup_test_files()
         return
      end if

      ! Check first atom is oxygen (element 8)
      call check(error, fragment%element_numbers(1), 8, &
                 "First atom should be oxygen")

      call fragment%destroy()
      call sys_geom%destroy()
      call cleanup_test_files()
   end subroutine test_build_fragment_single

   subroutine test_build_fragment_multiple(error)
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys_geom
      type(physical_fragment_t) :: fragment
      type(error_t) :: parse_error
      integer :: stat
      character(len=:), allocatable :: errmsg

      call create_test_water_trimer()

      call initialize_system_geometry(TEST_WATER_TRIMER, TEST_WATER_MONOMER, &
                                      sys_geom, parse_error)

      if (parse_error%has_error()) then
         call check(error, .false., "Failed to initialize system")
         call cleanup_test_files()
         return
      end if

      ! Build fragment from monomers 1 and 3
      call build_fragment_from_indices(sys_geom, [1, 3], fragment, parse_error)

      call check(error, fragment%n_atoms, 6, "Fragment should have 6 atoms (2 waters)")
      if (allocated(error)) then
         call fragment%destroy()
         call sys_geom%destroy()
         call cleanup_test_files()
         return
      end if

      ! Check that we have 2 oxygen atoms
      call check(error, fragment%element_numbers(1), 8, &
                 "First atom should be oxygen")
      if (allocated(error)) then
         call fragment%destroy()
         call sys_geom%destroy()
         call cleanup_test_files()
         return
      end if

      call check(error, fragment%element_numbers(4), 8, &
                 "Fourth atom should be oxygen (from second water)")

      call fragment%destroy()
      call sys_geom%destroy()
      call cleanup_test_files()
   end subroutine test_build_fragment_multiple

   subroutine test_fragment_destroy_proc(error)
      type(error_type), allocatable, intent(out) :: error
      type(physical_fragment_t) :: fragment

      fragment%n_atoms = 3
      allocate (fragment%element_numbers(3))
      allocate (fragment%coordinates(3, 3))

      call fragment%destroy()

      call check(error,.not. allocated(fragment%element_numbers), &
                 "Element numbers should be deallocated")
      if (allocated(error)) return

      call check(error,.not. allocated(fragment%coordinates), &
                 "Coordinates should be deallocated")
      if (allocated(error)) return

      call check(error, fragment%n_atoms == 0, &
                 "n_atoms should be reset to 0")
   end subroutine test_fragment_destroy_proc

   subroutine test_system_destroy_proc(error)
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys_geom

      sys_geom%n_monomers = 5
      sys_geom%atoms_per_monomer = 3
      sys_geom%total_atoms = 15
      allocate (sys_geom%element_numbers(15))
      allocate (sys_geom%coordinates(3, 15))

      call sys_geom%destroy()

      call check(error,.not. allocated(sys_geom%element_numbers), &
                 "Element numbers should be deallocated")
      if (allocated(error)) return

      call check(error,.not. allocated(sys_geom%coordinates), &
                 "Coordinates should be deallocated")
      if (allocated(error)) return

      call check(error, sys_geom%n_monomers == 0, &
                 "n_monomers should be reset to 0")
      if (allocated(error)) return

      call check(error, sys_geom%atoms_per_monomer == 0, &
                 "atoms_per_monomer should be reset to 0")
      if (allocated(error)) return

      call check(error, sys_geom%total_atoms == 0, &
                 "total_atoms should be reset to 0")
   end subroutine test_system_destroy_proc

   ! ============================================================================
   ! Hydrogen capping tests
   ! ============================================================================

   subroutine cap_test_fragment(sys_geom, fragment, bonds, parse_error, scale)
      !! One monomer of the trimer, with its bond to the next one cut
      type(system_geometry_t), intent(out) :: sys_geom
      type(physical_fragment_t), intent(out) :: fragment
      type(bond_t), allocatable, intent(out) :: bonds(:)
      type(error_t), intent(out) :: parse_error
      real(dp), intent(in), optional :: scale

      call create_test_water_trimer()
      call initialize_system_geometry(TEST_WATER_TRIMER, TEST_WATER_MONOMER, &
                                      sys_geom, parse_error)
      if (parse_error%has_error()) return

      allocate (bonds(1))
      bonds(1)%atom_i = 0
      bonds(1)%atom_j = 3
      bonds(1)%order = 1
      bonds(1)%is_broken = .true.

      call build_fragment_from_indices(sys_geom, [1], fragment, parse_error, bonds)
      if (present(scale)) fragment%cap_scale = scale
   end subroutine cap_test_fragment

   subroutine test_cap_gradient_unscaled(error)
      !! At the default scale the cap's gradient lands wholly on the atom it
      !! replaced, which is the rule this program used before a scale existed.
      !!
      !! Pinned rather than assumed. `cap_scale` defaults to 1, and at that value
      !! the chain rule's second weight is exactly zero -- so this asserts the
      !! new code path reproduces the old one rather than merely resembling it,
      !! which is what makes the keyword a no-op for every existing deck.
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys_geom
      type(physical_fragment_t) :: fragment
      type(bond_t), allocatable :: bonds(:)
      type(error_t) :: parse_error
      real(dp), allocatable :: frag_grad(:, :), sys_grad(:, :)

      call cap_test_fragment(sys_geom, fragment, bonds, parse_error)
      if (parse_error%has_error()) then
         call check(error, .false., parse_error%get_message()); call cleanup_test_files(); return
      end if

      allocate (frag_grad(3, fragment%n_atoms), source=0.0_dp)
      allocate (sys_grad(3, sys_geom%total_atoms), source=0.0_dp)
      frag_grad(1, fragment%n_atoms) = 1.0_dp      ! a unit force on the cap alone

      call redistribute_cap_gradients(fragment, frag_grad, sys_grad)

      ! atom 3 (0-based) is the one the cap replaced
      call check(error, abs(sys_grad(1, 4) - 1.0_dp) < tol, &
                 "the whole cap gradient belongs to the replaced atom at scale 1")
      if (allocated(error)) then; call cleanup_test_files(); return; end if
      call check(error, abs(sys_grad(1, 1)) < tol, &
                 "and none of it to the atom it is bonded to")
      call cleanup_test_files()
   end subroutine test_cap_gradient_unscaled

   subroutine test_cap_gradient_scaled(error)
      !! Scaled, the cap's gradient splits `s` / `1 - s` between the two atoms
      !! that move it, and the total is conserved.
      !!
      !! Conservation is the part worth asserting: the cap is not a real atom, so
      !! whatever force it feels has to end up on real ones. A redistribution
      !! that lost or invented force would leave a fragmented gradient that no
      !! longer sums to the system's, and nothing else here would notice.
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys_geom
      type(physical_fragment_t) :: fragment
      type(bond_t), allocatable :: bonds(:)
      type(error_t) :: parse_error
      real(dp), allocatable :: frag_grad(:, :), sys_grad(:, :)
      real(dp), parameter :: s = 0.71_dp

      call cap_test_fragment(sys_geom, fragment, bonds, parse_error, scale=s)
      if (parse_error%has_error()) then
         call check(error, .false., parse_error%get_message()); call cleanup_test_files(); return
      end if

      allocate (frag_grad(3, fragment%n_atoms), source=0.0_dp)
      allocate (sys_grad(3, sys_geom%total_atoms), source=0.0_dp)
      frag_grad(1, fragment%n_atoms) = 1.0_dp

      call redistribute_cap_gradients(fragment, frag_grad, sys_grad)

      call check(error, abs(sys_grad(1, 4) - s) < tol, &
                 "the removed atom takes s of the cap gradient")
      if (allocated(error)) then; call cleanup_test_files(); return; end if
      call check(error, abs(sys_grad(1, 1) - (1.0_dp - s)) < tol, &
                 "the bonded atom takes the rest")
      if (allocated(error)) then; call cleanup_test_files(); return; end if
      call check(error, abs(sum(sys_grad(1, :)) - 1.0_dp) < tol, &
                 "and the two together conserve it")
      call cleanup_test_files()
   end subroutine test_cap_gradient_scaled

   subroutine test_cap_shielding_dropped(error)
      !! A fragment's shielding tensors land on the system atoms they belong
      !! to, weighted, and the cap's lands nowhere
      !!
      !! This is the whole difference between a shielding and a gradient under
      !! capping. A force on a cap is a force on the atoms that position it, so
      !! it is redistributed; the shielding of a hydrogen the system does not
      !! contain is a property of nothing in the system. Each atom is given a
      !! tensor no other has, and no symmetric one, so a tensor put on the
      !! wrong atom or transposed on the way fails.
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys_geom
      type(physical_fragment_t) :: fragment
      type(bond_t), allocatable :: bonds(:)
      type(error_t) :: parse_error
      real(dp), allocatable :: frag_sigma(:, :, :), sys_sigma(:, :, :)
      real(dp), parameter :: WEIGHT = -2.0_dp
      integer :: iatom, n_real

      call cap_test_fragment(sys_geom, fragment, bonds, parse_error)
      if (parse_error%has_error()) then
         call check(error, .false., parse_error%get_message()); call cleanup_test_files(); return
      end if

      n_real = fragment%n_atoms - fragment%n_caps
      call check(error, fragment%n_caps == 1, "the fixture is meant to carry one cap")
      if (allocated(error)) then; call cleanup_test_files(); return; end if

      allocate (frag_sigma(3, 3, fragment%n_atoms))
      do iatom = 1, fragment%n_atoms
         frag_sigma(:, :, iatom) = marked_tensor(iatom)
      end do
      allocate (sys_sigma(3, 3, sys_geom%total_atoms), source=0.0_dp)

      call accumulate_fragment_shielding(fragment, frag_sigma, sys_sigma, scale=WEIGHT)

      do iatom = 1, n_real
         call check(error, maxval(abs(sys_sigma(:, :, fragment%local_to_global(iatom)) &
                                      - WEIGHT*marked_tensor(iatom))) < tol, &
                    "a real atom's tensor did not land on its system atom, weighted")
         if (allocated(error)) then; call cleanup_test_files(); return; end if
      end do
      ! What is left once the real atoms are taken out is what the cap put in.
      do iatom = 1, n_real
         sys_sigma(:, :, fragment%local_to_global(iatom)) = 0.0_dp
      end do
      call check(error, maxval(abs(sys_sigma)) < tol, &
                 "the cap's tensor reached an atom of the system")
      call cleanup_test_files()
   end subroutine test_cap_shielding_dropped

   subroutine test_cap_pairs_dropped(error)
      !! A fragment's atom-pair matrix lands on the system's atom pairs, weighted,
      !! and every pair with the cap in it lands nowhere
      !!
      !! Each entry is given a value no other has, and the matrix is not
      !! symmetric, so an entry put on the wrong pair or transposed fails.
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys_geom
      type(physical_fragment_t) :: fragment
      type(bond_t), allocatable :: bonds(:)
      type(error_t) :: parse_error
      real(dp), allocatable :: frag_pairs(:, :), sys_pairs(:, :)
      real(dp), parameter :: WEIGHT = -2.0_dp
      integer :: i, j, n_real

      call cap_test_fragment(sys_geom, fragment, bonds, parse_error)
      if (parse_error%has_error()) then
         call check(error, .false., parse_error%get_message()); call cleanup_test_files(); return
      end if

      n_real = fragment%n_atoms - fragment%n_caps
      call check(error, fragment%n_caps == 1, "the fixture is meant to carry one cap")
      if (allocated(error)) then; call cleanup_test_files(); return; end if

      allocate (frag_pairs(fragment%n_atoms, fragment%n_atoms))
      do j = 1, fragment%n_atoms
         do i = 1, fragment%n_atoms
            frag_pairs(i, j) = 10.0_dp*i + j
         end do
      end do
      allocate (sys_pairs(sys_geom%total_atoms, sys_geom%total_atoms), source=0.0_dp)

      call accumulate_fragment_pair_matrix(fragment, frag_pairs, sys_pairs, scale=WEIGHT)

      do j = 1, n_real
         do i = 1, n_real
            call check(error, abs(sys_pairs(fragment%local_to_global(i), fragment%local_to_global(j)) &
                                  - WEIGHT*frag_pairs(i, j)) < tol, &
                       "a pair of real atoms did not land on its system pair, weighted")
            if (allocated(error)) then; call cleanup_test_files(); return; end if
         end do
      end do
      ! What is left once the real pairs are taken out is what the cap put in.
      do j = 1, n_real
         do i = 1, n_real
            sys_pairs(fragment%local_to_global(i), fragment%local_to_global(j)) = 0.0_dp
         end do
      end do
      call check(error, maxval(abs(sys_pairs)) < tol, &
                 "a pair with the cap in it reached the system")
      call cleanup_test_files()
   end subroutine test_cap_pairs_dropped

   pure function marked_tensor(label) result(sigma)
      !! A tensor that names its owner: no two labels share one, and it is
      !! not symmetric
      integer, intent(in) :: label
      real(dp) :: sigma(3, 3)
      integer :: i, j

      do j = 1, 3
         do i = 1, 3
            sigma(i, j) = real(100*label + 10*i + j, dp)
         end do
      end do
   end function marked_tensor

   subroutine pie_test_terms(sys_geom, atom_sets, coefficients, results, parse_error)
      !! Three inclusion-exclusion terms over the trimer, with one bond cut
      !!
      !! Two fragments of two waters each that share the middle one, and their
      !! intersection with coefficient -1. The bond between atoms 0 and 3 is
      !! declared and cut, so the second fragment and the intersection each
      !! carry a cap and the first does not. Every term gives a system atom
      !! the same tensor, `marked_tensor` of its system index, and gives a cap
      !! one that belongs to no atom.
      type(system_geometry_t), intent(out) :: sys_geom
      integer, allocatable, intent(out) :: atom_sets(:, :)
      integer, allocatable, intent(out) :: coefficients(:)
      type(calculation_result_t), allocatable, intent(out) :: results(:)
      type(error_t), intent(out) :: parse_error

      integer, parameter :: N_CAPS(3) = [0, 1, 1]
      integer :: iterm, iatom, n_real

      call create_test_water_trimer()
      call initialize_system_geometry(TEST_WATER_TRIMER, TEST_WATER_MONOMER, &
                                      sys_geom, parse_error)
      if (parse_error%has_error()) return
      allocate (sys_geom%bonds(1))
      sys_geom%bonds(1)%atom_i = 0
      sys_geom%bonds(1)%atom_j = 3
      sys_geom%bonds(1)%order = 1
      sys_geom%bonds(1)%is_broken = .true.

      allocate (atom_sets(6, 3), source=-1)
      atom_sets(1:6, 1) = [0, 1, 2, 3, 4, 5]
      atom_sets(1:6, 2) = [3, 4, 5, 6, 7, 8]
      atom_sets(1:3, 3) = [3, 4, 5]
      coefficients = [1, 1, -1]

      allocate (results(3))
      do iterm = 1, 3
         n_real = count(atom_sets(:, iterm) >= 0)
         allocate (results(iterm)%nmr_shielding(3, 3, n_real + N_CAPS(iterm)))
         do iatom = 1, n_real
            results(iterm)%nmr_shielding(:, :, iatom) = marked_tensor(atom_sets(iatom, iterm) + 1)
         end do
         do iatom = n_real + 1, n_real + N_CAPS(iterm)
            results(iterm)%nmr_shielding(:, :, iatom) = marked_tensor(900 + iterm)
         end do
      end do
   end subroutine pie_test_terms

   subroutine test_pie_shieldings_agree(error)
      !! Where every term gives an atom the same tensor, inclusion-exclusion
      !! returns that tensor
      !!
      !! The coefficients of the terms containing an atom add to one, which is
      !! what the principle counts, so this is the check on the assembly that
      !! needs no shielding calculation: the middle water is in all three
      !! terms with weights +1, +1 and -1, the outer ones in one each, and
      !! all nine atoms must come back with their own tensor. A cap carried
      !! onto an atom, a term weighted wrongly or an atom mapped through the
      !! wrong term's list all break it.
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys_geom
      integer, allocatable :: atom_sets(:, :), coefficients(:)
      type(calculation_result_t), allocatable :: results(:)
      real(dp), allocatable :: sigma(:, :, :)
      type(error_t) :: err
      integer :: iatom

      call pie_test_terms(sys_geom, atom_sets, coefficients, results, err)
      if (err%has_error()) then
         call check(error, .false., err%get_message()); call cleanup_test_files(); return
      end if

      call assemble_pie_shieldings(atom_sets, coefficients, 3_int64, sys_geom, results, sigma, err)
      call check(error,.not. err%has_error(), "assembly failed: "//err%get_message())
      if (allocated(error)) then; call cleanup_test_files(); return; end if
      call check(error, allocated(sigma), "no shieldings came back")
      if (allocated(error)) then; call cleanup_test_files(); return; end if

      do iatom = 1, sys_geom%total_atoms
         call check(error, maxval(abs(sigma(:, :, iatom) - marked_tensor(iatom))) < tol, &
                    "an atom did not come back with the tensor every term gave it")
         if (allocated(error)) exit
      end do
      call cleanup_test_files()
   end subroutine test_pie_shieldings_agree

   subroutine test_pie_shieldings_missing(error)
      !! One term without tensors means no shieldings, and no error
      !!
      !! A run that did not ask for the property has none on any term and must
      !! pass through in silence. The case that matters is the partial one: a
      !! sum over the terms that happen to carry tensors would have weights
      !! that no longer add to one, and would be reported as a shielding.
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys_geom
      integer, allocatable :: atom_sets(:, :), coefficients(:)
      type(calculation_result_t), allocatable :: results(:)
      real(dp), allocatable :: sigma(:, :, :)
      type(error_t) :: err

      call pie_test_terms(sys_geom, atom_sets, coefficients, results, err)
      if (err%has_error()) then
         call check(error, .false., err%get_message()); call cleanup_test_files(); return
      end if
      deallocate (results(3)%nmr_shielding)

      call assemble_pie_shieldings(atom_sets, coefficients, 3_int64, sys_geom, results, sigma, err)
      call check(error,.not. err%has_error(), "a missing property is not an error: "// &
                 err%get_message())
      if (allocated(error)) then; call cleanup_test_files(); return; end if
      call check(error,.not. allocated(sigma), &
                 "shieldings were assembled from a term list missing one term's tensors")
      call cleanup_test_files()
   end subroutine test_pie_shieldings_missing

   subroutine test_h_cap_single_broken(error)
      !! Test single monomer with one broken bond → should add 1 H-cap
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys_geom
      type(physical_fragment_t) :: fragment
      type(bond_t), allocatable :: bonds(:)
      type(error_t) :: parse_error
      integer :: stat
      character(len=:), allocatable :: errmsg

      ! Create test system: 2 monomers, 3 atoms each
      call create_test_water_trimer()
      call initialize_system_geometry(TEST_WATER_TRIMER, TEST_WATER_MONOMER, &
                                      sys_geom, parse_error)

      if (parse_error%has_error()) then
         call check(error, .false., "Failed to initialize system: "//parse_error%get_message())
         call cleanup_test_files()
         return
      end if

      ! Create one broken bond between monomer 1 (atom 0) and monomer 2 (atom 3)
      ! Using 0-based indexing as in the bond_t structure
      allocate (bonds(1))
      bonds(1)%atom_i = 0  ! First atom of monomer 1
      bonds(1)%atom_j = 3  ! First atom of monomer 2
      bonds(1)%order = 1
      bonds(1)%is_broken = .true.

      ! Build fragment from monomer 1 only
      call build_fragment_from_indices(sys_geom, [1], fragment, parse_error, bonds)

      ! Should have 3 real atoms + 1 H-cap = 4 total
      call check(error, fragment%n_atoms, 4, &
                 "Fragment with 1 broken bond should have 4 atoms (3 real + 1 cap)")
      if (allocated(error)) return

      ! Check n_caps field
      call check(error, fragment%n_caps, 1, &
                 "Should have exactly 1 H-cap")
      if (allocated(error)) return

      ! Check that last atom is hydrogen (element 1)
      call check(error, fragment%element_numbers(4), 1, &
                 "Last atom should be hydrogen (H-cap)")
      if (allocated(error)) return

      ! Check cap_replaces_atom is set correctly (should be atom 3, 0-indexed)
      call check(error, allocated(fragment%cap_replaces_atom), &
                 "cap_replaces_atom should be allocated")
      if (allocated(error)) return

      call check(error, fragment%cap_replaces_atom(1), 3, &
                 "H-cap should replace atom 3")

      call fragment%destroy()
      call sys_geom%destroy()
      call cleanup_test_files()
      if (allocated(bonds)) deallocate (bonds)
   end subroutine test_h_cap_single_broken

   subroutine test_h_cap_no_broken(error)
      !! Test monomer with no broken bonds → should add 0 H-caps
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys_geom
      type(physical_fragment_t) :: fragment
      type(bond_t), allocatable :: bonds(:)
      type(error_t) :: parse_error
      integer :: stat
      character(len=:), allocatable :: errmsg

      call create_test_water_trimer()
      call initialize_system_geometry(TEST_WATER_TRIMER, TEST_WATER_MONOMER, &
                                      sys_geom, parse_error)

      if (parse_error%has_error()) then
         call check(error, .false., "Failed to initialize system: "//parse_error%get_message())
         call cleanup_test_files()
         return
      end if

      ! Create bond but mark it as NOT broken
      allocate (bonds(1))
      bonds(1)%atom_i = 0
      bonds(1)%atom_j = 3
      bonds(1)%order = 1
      bonds(1)%is_broken = .false.  ! Not broken!

      ! Build fragment from monomer 1 only
      call build_fragment_from_indices(sys_geom, [1], fragment, parse_error, bonds)

      ! Should have only 3 atoms (no caps)
      call check(error, fragment%n_atoms, 3, &
                 "Fragment with no broken bonds should have 3 atoms (no caps)")
      if (allocated(error)) return

      ! Check n_caps field
      call check(error, fragment%n_caps, 0, &
                 "Should have 0 H-caps")

      call fragment%destroy()
      call sys_geom%destroy()
      call cleanup_test_files()
      if (allocated(bonds)) deallocate (bonds)
   end subroutine test_h_cap_no_broken

   subroutine test_h_cap_dimer_intact(error)
      !! Test dimer with intact internal bond → should add 0 H-caps between monomers
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys_geom
      type(physical_fragment_t) :: fragment
      type(bond_t), allocatable :: bonds(:)
      type(error_t) :: parse_error
      integer :: stat
      character(len=:), allocatable :: errmsg

      call create_test_water_trimer()
      call initialize_system_geometry(TEST_WATER_TRIMER, TEST_WATER_MONOMER, &
                                      sys_geom, parse_error)

      if (parse_error%has_error()) then
         call check(error, .false., "Failed to initialize system: "//parse_error%get_message())
         call cleanup_test_files()
         return
      end if

      ! Create broken bond between atoms 0 and 3 (monomers 1-2)
      ! But we're building a fragment with BOTH monomers
      allocate (bonds(1))
      bonds(1)%atom_i = 0  ! Monomer 1
      bonds(1)%atom_j = 3  ! Monomer 2
      bonds(1)%order = 1
      bonds(1)%is_broken = .true.

      ! Build fragment from monomers 1 AND 2 (dimer)
      call build_fragment_from_indices(sys_geom, [1, 2], fragment, parse_error, bonds)

      ! Should have 6 atoms (2 waters) and NO caps (bond is internal to fragment)
      call check(error, fragment%n_atoms, 6, &
                 "Dimer with internal bond should have 6 atoms (no caps)")
      if (allocated(error)) return

      call check(error, fragment%n_caps, 0, &
                 "Dimer with intact internal bond should have 0 caps")

      call fragment%destroy()
      call sys_geom%destroy()
      call cleanup_test_files()
      if (allocated(bonds)) deallocate (bonds)
   end subroutine test_h_cap_dimer_intact

   subroutine test_severed_chain_adjacent_only(error)
      !! A three-residue chain: adjacent pairs joined, the end pair not
      !!
      !! This is the shape a peptide fragmented by residue has, and the
      !! question the flag exists to answer. Monomers 1-2 and 2-3 are linked by
      !! a bond the partition cut; 1 and 3 are not linked at all. A two-body
      !! term over a joined pair carries the energy of re-forming that bond and
      !! is not an interaction energy, so getting 1-3 wrong in either direction
      !! is what this guards: flagging it would hide a real interaction, and
      !! missing 1-2 would let a number three orders of magnitude too large
      !! into a table as though it were one.
      !!
      !! The water trimer stands in for the geometry. Only the topology is
      !! under test -- which monomer owns which atom, and which bonds were cut.
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys_geom
      type(error_t) :: parse_error
      logical, allocatable :: joined(:, :)
      logical :: link_12, link_23, link_13, symmetric, self_bond

      call create_test_water_trimer()
      call initialize_system_geometry(TEST_WATER_TRIMER, TEST_WATER_MONOMER, &
                                      sys_geom, parse_error)
      if (parse_error%has_error()) then
         call check(error, .false., "Failed to initialize system: "//parse_error%get_message())
         call cleanup_test_files()
         return
      end if

      ! Atom 0 is in monomer 1, atom 3 in monomer 2, atom 6 in monomer 3.
      allocate (sys_geom%bonds(2))
      sys_geom%bonds(1)%atom_i = 0
      sys_geom%bonds(1)%atom_j = 3
      sys_geom%bonds(1)%is_broken = .true.
      sys_geom%bonds(2)%atom_i = 3
      sys_geom%bonds(2)%atom_j = 6
      sys_geom%bonds(2)%is_broken = .true.

      call severed_bond_pairs(sys_geom, joined)

      ! Read out, then tear down, then assert: the checks return early on the
      ! first failure, and the fixtures must be cleaned up either way.
      link_12 = joined(1, 2)
      link_23 = joined(2, 3)
      link_13 = joined(1, 3)
      symmetric = joined(2, 1)
      self_bond = joined(2, 2)
      call sys_geom%destroy()
      call cleanup_test_files()

      call check(error, link_12, "the 1-2 link was not marked")
      if (allocated(error)) return
      call check(error, link_23, "the 2-3 link was not marked")
      if (allocated(error)) return
      ! The one that matters most: an interaction between the chain ends is a
      ! real number and must not be hidden behind the flag.
      call check(error,.not. link_13, "the end pair was marked as bonded")
      if (allocated(error)) return
      ! Symmetric, and no monomer is bonded to itself.
      call check(error, symmetric, "the mask is not symmetric")
      if (allocated(error)) return
      call check(error,.not. self_bond, "a monomer was marked bonded to itself")
   end subroutine test_severed_chain_adjacent_only

   subroutine test_severed_none_without_a_cut(error)
      !! A cluster with nothing cut produces no flagged pair at all
      !!
      !! The water-cluster case: every fragment is a whole molecule, so no
      !! two-body term is contaminated and the table is unchanged. A bond that
      !! exists but was not cut must not mark anything either, which is why one
      !! is present and left intact here.
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys_geom
      type(error_t) :: parse_error
      logical, allocatable :: joined(:, :)
      logical :: nothing_joined

      call create_test_water_trimer()
      call initialize_system_geometry(TEST_WATER_TRIMER, TEST_WATER_MONOMER, &
                                      sys_geom, parse_error)
      if (parse_error%has_error()) then
         call check(error, .false., "Failed to initialize system: "//parse_error%get_message())
         call cleanup_test_files()
         return
      end if

      allocate (sys_geom%bonds(1))
      sys_geom%bonds(1)%atom_i = 0
      sys_geom%bonds(1)%atom_j = 3
      sys_geom%bonds(1)%is_broken = .false.

      call severed_bond_pairs(sys_geom, joined)
      nothing_joined = .not. any(joined)
      call sys_geom%destroy()
      call cleanup_test_files()

      call check(error, nothing_joined, "an uncut bond marked a pair as joined")
   end subroutine test_severed_none_without_a_cut

   subroutine test_h_cap_positions(error)
      !! Test that H-cap positions match replaced atom positions
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys_geom
      type(physical_fragment_t) :: fragment
      type(bond_t), allocatable :: bonds(:)
      type(error_t) :: parse_error
      integer :: stat, i
      character(len=:), allocatable :: errmsg
      real(dp) :: replaced_atom_coords(3), cap_coords(3)

      call create_test_water_trimer()
      call initialize_system_geometry(TEST_WATER_TRIMER, TEST_WATER_MONOMER, &
                                      sys_geom, parse_error)

      if (parse_error%has_error()) then
         call check(error, .false., "Failed to initialize system: "//parse_error%get_message())
         call cleanup_test_files()
         return
      end if

      ! Create broken bond between atom 0 (monomer 1) and atom 3 (monomer 2)
      allocate (bonds(1))
      bonds(1)%atom_i = 0
      bonds(1)%atom_j = 3  ! This is 0-indexed
      bonds(1)%order = 1
      bonds(1)%is_broken = .true.

      ! Get coordinates of atom 3 before building fragment
      ! atom_j is 0-indexed (3), so in Fortran array it's at index 4
      replaced_atom_coords = sys_geom%coordinates(:, 4)

      ! Build fragment from monomer 1 only
      call build_fragment_from_indices(sys_geom, [1], fragment, parse_error, bonds)

      ! H-cap should be at position 4 (last atom)
      cap_coords = fragment%coordinates(:, 4)

      ! Check that H-cap coordinates match replaced atom coordinates
      do i = 1, 3
         call check(error, abs(cap_coords(i) - replaced_atom_coords(i)) < tol, &
                    "H-cap coordinate should match replaced atom")
         if (allocated(error)) return
      end do

      ! Also verify element number is hydrogen
      call check(error, fragment%element_numbers(4), 1, &
                 "H-cap element should be hydrogen (1)")

      call fragment%destroy()
      call sys_geom%destroy()
      call cleanup_test_files()
      if (allocated(bonds)) deallocate (bonds)
   end subroutine test_h_cap_positions

   ! Helper subroutines for creating test files

   subroutine create_test_water_monomer()
      integer :: unit

      open (newunit=unit, file=TEST_WATER_MONOMER, status="replace", action="write")
      write (unit, "(a)") "3"
      write (unit, "(a)") "Water monomer"
      write (unit, "(a)") "O  0.0  0.0  0.0"
      write (unit, "(a)") "H  0.757  0.586  0.0"
      write (unit, "(a)") "H -0.757  0.586  0.0"
      close (unit)
   end subroutine create_test_water_monomer

   subroutine create_test_water_trimer()
      integer :: unit

      call create_test_water_monomer()

      open (newunit=unit, file=TEST_WATER_TRIMER, status="replace", action="write")
      write (unit, "(a)") "9"
      write (unit, "(a)") "Water trimer"
      ! First water
      write (unit, "(a)") "O  0.0  0.0  0.0"
      write (unit, "(a)") "H  0.757  0.586  0.0"
      write (unit, "(a)") "H -0.757  0.586  0.0"
      ! Second water
      write (unit, "(a)") "O  3.0  0.0  0.0"
      write (unit, "(a)") "H  3.757  0.586  0.0"
      write (unit, "(a)") "H  2.243  0.586  0.0"
      ! Third water
      write (unit, "(a)") "O  1.5  2.5  0.0"
      write (unit, "(a)") "H  2.257  3.086  0.0"
      write (unit, "(a)") "H  0.743  3.086  0.0"
      close (unit)
   end subroutine create_test_water_trimer

   subroutine create_mismatched_monomer()
      integer :: unit

      open (newunit=unit, file=TEST_MISMATCHED, status="replace", action="write")
      write (unit, "(a)") "4"
      write (unit, "(a)") "Mismatched monomer"
      write (unit, "(a)") "O  0.0  0.0  0.0"
      write (unit, "(a)") "H  0.757  0.586  0.0"
      write (unit, "(a)") "H -0.757  0.586  0.0"
      write (unit, "(a)") "H  0.0  -0.5  0.0"
      close (unit)
   end subroutine create_mismatched_monomer

   subroutine cleanup_test_files()
      call delete_file(TEST_WATER_MONOMER)
      call delete_file(TEST_WATER_TRIMER)
   end subroutine cleanup_test_files

   subroutine delete_file(filename)
      character(len=*), intent(in) :: filename
      integer :: unit, stat

      open (newunit=unit, file=filename, status="old", action="read", iostat=stat)
      if (stat == 0) then
         close (unit, status="delete")
      end if
   end subroutine delete_file

   subroutine build_geometry(coords, sys_geom)
      !! A bare system geometry, which is all the check reads
      real(dp), intent(in) :: coords(:, :)
      type(system_geometry_t), intent(out) :: sys_geom

      integer :: n

      n = size(coords, 2)
      sys_geom%total_atoms = n
      allocate (sys_geom%coordinates(3, n), sys_geom%element_numbers(n))
      sys_geom%coordinates = coords
      sys_geom%element_numbers = 1
   end subroutine build_geometry

   subroutine test_geometry_check_accepts(error)
      !! A real molecule is not refused
      !!
      !! Nuclei sit a couple of Bohr apart, three orders of magnitude above the
      !! threshold, so a check that fired on ordinary bond lengths would make
      !! the program useless -- and would still pass a test that only ever fed
      !! it broken input.
      type(error_type), allocatable, intent(out) :: error

      type(system_geometry_t) :: sys_geom
      type(error_t) :: geom_error
      real(dp) :: coords(3, 3)

      coords = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                        0.0_dp, 0.0_dp, 1.8_dp, &
                        0.0_dp, 1.7_dp, -0.6_dp], [3, 3])
      call build_geometry(coords, sys_geom)
      call check_system_geometry(sys_geom, geom_error)
      call check(error,.not. geom_error%has_error(), &
                 "an ordinary molecule was refused")
   end subroutine test_geometry_check_accepts

   subroutine test_geometry_check_finds_repeat(error)
      !! Two atoms in the same place are refused, and named
      type(error_type), allocatable, intent(out) :: error

      type(system_geometry_t) :: sys_geom
      type(error_t) :: geom_error
      real(dp) :: coords(3, 4)

      coords = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                        0.0_dp, 0.0_dp, 1.8_dp, &
                        0.0_dp, 1.7_dp, -0.6_dp, &
                        0.0_dp, 0.0_dp, 1.8_dp], [3, 4])   ! a copy of atom 2
      call build_geometry(coords, sys_geom)
      call check_system_geometry(sys_geom, geom_error)
      call check(error, geom_error%has_error(), "a repeated atom was accepted")
      if (allocated(error)) return
      call check(error, index(geom_error%get_message(), "2") > 0, &
                 "the message should name the atoms involved")
   end subroutine test_geometry_check_finds_repeat

   subroutine test_geometry_check_flat(error)
      !! A molecule with no extent along one axis
      !!
      !! **The axis the sweep sorts on is chosen by extent, and this is why.**
      !! Every atom here has `x = 0`, so sorting on a fixed first axis would put
      !! the whole system in one bucket -- correct, but quadratic, and silently
      !! so on the large systems where the check has to be cheap. Worse, a sweep
      !! that then breaks out of the inner loop on the first `x` gap would find
      !! nothing at all, since there are no gaps. Planar and linear molecules
      !! are ordinary, so this is the arrangement to get right.
      type(error_type), allocatable, intent(out) :: error

      type(system_geometry_t) :: sys_geom
      type(error_t) :: geom_error
      real(dp) :: coords(3, 4)

      coords = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                        0.0_dp, 2.0_dp, 0.0_dp, &
                        0.0_dp, 4.0_dp, 0.0_dp, &
                        0.0_dp, 2.0_dp, 0.0_dp], [3, 4])   ! a copy of atom 2
      call build_geometry(coords, sys_geom)
      call check_system_geometry(sys_geom, geom_error)
      call check(error, geom_error%has_error(), &
                 "a repeated atom in a flat molecule was missed")
   end subroutine test_geometry_check_flat

   subroutine test_geometry_check_shared_coord(error)
      !! Atoms sharing one coordinate are not thereby in the same place
      !!
      !! **The separation has to be measured in three dimensions, and this is
      !! the case that says so.** Two atoms here sit at the same point along the
      !! axis the sweep sorts on and three Bohr apart in the plane -- an
      !! ordinary arrangement, since any symmetric molecule is full of atoms
      !! sharing a coordinate. A check that compared along the sort axis alone
      !! would call them coincident and refuse the geometry, and every fixture
      !! whose duplicate coincides on all three axes passes such a check
      !! happily.
      type(error_type), allocatable, intent(out) :: error

      type(system_geometry_t) :: sys_geom
      type(error_t) :: geom_error
      real(dp) :: coords(3, 4)

      ! y is the widest axis, and atoms 2 and 3 share y = 2 exactly.
      coords = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                        0.0_dp, 2.0_dp, 0.0_dp, &
                        0.0_dp, 2.0_dp, 3.0_dp, &
                        0.0_dp, 6.0_dp, 0.0_dp], [3, 4])
      call build_geometry(coords, sys_geom)
      call check_system_geometry(sys_geom, geom_error)
      call check(error,.not. geom_error%has_error(), &
                 "two atoms sharing one coordinate were called coincident")
   end subroutine test_geometry_check_shared_coord

end module test_mqc_physical_fragment

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_physical_fragment, only: collect_mqc_physical_fragment_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0

   testsuites = [ &
                new_testsuite("mqc_physical_fragment", collect_mqc_physical_fragment_tests) &
                ]

   do is = 1, size(testsuites)
      write (*, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if

end program tester
