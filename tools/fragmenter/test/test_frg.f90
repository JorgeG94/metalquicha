module test_frg_cases
   !! Unit tests for the fragmenter.
   !!
   !! Every geometry is written out here, in Angstrom, so a test reads without
   !! a file beside it. The chemistry cases are the ones a wrong Lewis
   !! structure would get wrong: an anion and a cation, a zwitterionic group
   !! that must come out neutral, and an aromatic ring that must not be read as
   !! a set of charges.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp, default_int
   use pic_error, only: error_t
   use pic_csr, only: csr_t
   use frg_spatial, only: neighbour_pairs
   use frg_disjoint_set, only: disjoint_set_t
   use frg_partition, only: partition_tree, partition_greedy, partition_graph, cut_cost
   use frg_structure, only: structure_t
   use frg_paths, only: normalised, path_from_deck
   use frg_bonding, only: bond_graph_t, chemistry_t, build_bond_graph, assign_chemistry, ring_bonds, &
                          BOND_CC_SP3, BOND_FIXED
   use frg_fragmenter, only: options_t, fragmentation_t, fragment_structure, limit_cuts_per_atom
   implicit none
   private
   public :: collect_frg_tests

   real(dp), parameter :: BOND_SCALE = 1.25_dp

contains

   subroutine collect_frg_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("neighbour_pairs_match_brute_force", test_neighbour_pairs), &
                  new_unittest("disjoint_set_labels", test_disjoint_set), &
                  new_unittest("tree_partition_is_even_and_minimal", test_tree_even), &
                  new_unittest("tree_partition_takes_the_cheap_edge", test_tree_cheap_edge), &
                  new_unittest("tree_partition_isolates_oversized_node", test_tree_oversized), &
                  new_unittest("greedy_partition_respects_bound", test_greedy_ring), &
                  new_unittest("water_dimer_is_two_molecules", test_water_dimer), &
                  new_unittest("acetate_is_an_anion", test_acetate), &
                  new_unittest("ammonium_is_a_cation", test_ammonium), &
                  new_unittest("nitromethane_is_neutral", test_nitromethane), &
                  new_unittest("benzene_is_neutral_and_uncuttable", test_benzene), &
                  new_unittest("butane_is_cut_in_the_middle", test_butane), &
                  new_unittest("wrong_total_charge_is_refused", test_charge_refused), &
                  new_unittest("fragment_count_groups_molecules", test_fragment_count), &
                  new_unittest("grouping_keeps_the_better_of_two_fills", test_group_pairs), &
                  new_unittest("lone_unit_fragment_can_merge", test_repair_lone_unit), &
                  new_unittest("repair_moves_one_neighbour", test_repair_branch), &
                  new_unittest("phenoxide_keeps_its_ring", test_phenoxide), &
                  new_unittest("methyl_radical_charge_is_not_guessed", test_methyl_radical), &
                  new_unittest("dioxygen_is_flagged_as_assumed_singlet", test_dioxygen), &
                  new_unittest("octet_count_still_places_these", test_charges_still_found), &
                  new_unittest("chlorine_trifluoride_is_not_guessed", test_chlorine_trifluoride), &
                  new_unittest("frozen_orbital_cut_names_its_detached_atom", test_frozen_orbitals), &
                  new_unittest("ring_bonds_are_told_from_bridges", test_ring_bonds), &
                  new_unittest("cuts_are_kept_off_bonded_atoms", test_cuts_apart), &
                  new_unittest("anions_keep_their_lone_pairs", test_anions_stay_negative), &
                  new_unittest("charge_by_difference_needs_a_stated_total", test_difference_needs_total), &
                  new_unittest("two_atoms_across_an_angle_are_not_bonded", test_angle_exclusion), &
                  new_unittest("paths_are_normalised_and_named_from_the_deck", test_paths) &
                  ]
   end subroutine collect_frg_tests

   ! ------------------------------------------------------------------
   !  Helpers
   ! ------------------------------------------------------------------

   subroutine make_structure(z, xyz, structure)
      !! A structure from atomic numbers and a flat coordinate list.
      integer(default_int), intent(in) :: z(:)
      real(dp), intent(in) :: xyz(:)
      type(structure_t), intent(out) :: structure

      structure%n_atoms = int(size(z), default_int)
      structure%z = z
      structure%xyz = reshape(xyz, [3, size(z)])
   end subroutine make_structure

   subroutine run(structure, options, graph, chem, frag, err)
      !! The whole pipeline on one structure.
      type(structure_t), intent(in) :: structure
      type(options_t), intent(in) :: options
      type(bond_graph_t), intent(out) :: graph
      type(chemistry_t), intent(out) :: chem
      type(fragmentation_t), intent(out) :: frag
      type(error_t), intent(out) :: err

      call build_bond_graph(structure, BOND_SCALE, graph, err)
      if (err%has_error()) return
      call assign_chemistry(structure, graph, .false., chem)
      call fragment_structure(structure, graph, chem, options, frag, err)
   end subroutine run

   subroutine path_graph(n, costs, graph)
      !! A chain of n nodes; costs(k) is the cost of the edge from k to k + 1.
      integer(default_int), intent(in) :: n
      real(dp), intent(in) :: costs(:)
      type(csr_t), intent(out) :: graph
      integer(default_int) :: k
      integer(default_int), allocatable :: rows(:), cols(:)
      real(dp), allocatable :: vals(:)

      allocate (rows(2*(n - 1)), cols(2*(n - 1)), vals(2*(n - 1)))
      do k = 1, n - 1
         rows(2*k - 1) = k
         cols(2*k - 1) = k + 1
         rows(2*k) = k + 1
         cols(2*k) = k
         vals(2*k - 1:2*k) = costs(k)
      end do
      call graph%build_from_coo(n, n, rows, cols, vals)
   end subroutine path_graph

   subroutine acetate(structure)
      type(structure_t), intent(out) :: structure

      call make_structure([6, 6, 8, 8, 1, 1, 1], &
                          [0.00_dp, 0.00_dp, 0.00_dp, &
                           1.52_dp, 0.00_dp, 0.00_dp, &
                           2.15_dp, 1.09_dp, 0.00_dp, &
                           2.15_dp, -1.09_dp, 0.00_dp, &
                           -0.36_dp, 1.03_dp, 0.00_dp, &
                           -0.36_dp, -0.51_dp, 0.89_dp, &
                           -0.36_dp, -0.51_dp, -0.89_dp], structure)
   end subroutine acetate

   subroutine butane(structure)
      type(structure_t), intent(out) :: structure

      call make_structure([6, 6, 6, 6, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1], &
                          [0.00_dp, 0.00_dp, 0.00_dp, &
                           1.27_dp, 0.85_dp, 0.00_dp, &
                           2.54_dp, 0.00_dp, 0.00_dp, &
                           3.81_dp, 0.85_dp, 0.00_dp, &
                           0.00_dp, -0.63_dp, 0.89_dp, &
                           0.00_dp, -0.63_dp, -0.89_dp, &
                           -0.90_dp, 0.60_dp, 0.00_dp, &
                           1.27_dp, 1.48_dp, 0.89_dp, &
                           1.27_dp, 1.48_dp, -0.89_dp, &
                           2.54_dp, -0.63_dp, 0.89_dp, &
                           2.54_dp, -0.63_dp, -0.89_dp, &
                           3.81_dp, 1.48_dp, 0.89_dp, &
                           3.81_dp, 1.48_dp, -0.89_dp, &
                           4.71_dp, 0.25_dp, 0.00_dp], structure)
   end subroutine butane

   subroutine water_chain(n_waters, structure)
      !! Waters in a row, 2.8 Angstrom apart, each with its hydrogens off the axis.
      integer(default_int), intent(in) :: n_waters
      type(structure_t), intent(out) :: structure
      integer(default_int) :: k
      real(dp) :: x

      structure%n_atoms = 3*n_waters
      allocate (structure%z(3*n_waters), structure%xyz(3, 3*n_waters))
      do k = 1, n_waters
         x = 2.8_dp*real(k - 1, dp)
         structure%z(3*k - 2:3*k) = [8, 1, 1]
         structure%xyz(:, 3*k - 2) = [x, 0.0_dp, 0.0_dp]
         structure%xyz(:, 3*k - 1) = [x, 0.76_dp, 0.59_dp]
         structure%xyz(:, 3*k) = [x, -0.76_dp, 0.59_dp]
      end do
   end subroutine water_chain

   ! ------------------------------------------------------------------
   !  The generic pieces
   ! ------------------------------------------------------------------

   subroutine test_neighbour_pairs(error)
      type(error_type), allocatable, intent(out) :: error
      integer(default_int), parameter :: N = 200
      real(dp), parameter :: CUTOFF = 1.7_dp
      real(dp) :: xyz(3, N), d(3)
      integer(default_int), allocatable :: pair_i(:), pair_j(:)
      real(dp), allocatable :: distance(:)
      integer(default_int) :: i, j, k, n_brute
      logical :: ordered

      ! A fixed, scattered set of points: a quasi-random sequence in a box
      ! several cutoffs wide, so pairs straddle cell boundaries.
      do i = 1, N
         xyz(1, i) = 9.0_dp*modulo(real(i, dp)*0.754877666_dp, 1.0_dp)
         xyz(2, i) = 7.0_dp*modulo(real(i, dp)*0.569840291_dp, 1.0_dp)
         xyz(3, i) = 5.0_dp*modulo(real(i, dp)*0.430159709_dp, 1.0_dp)
      end do
      call neighbour_pairs(xyz, CUTOFF, pair_i, pair_j, distance)

      n_brute = 0
      do i = 1, N
         do j = i + 1, N
            d = xyz(:, i) - xyz(:, j)
            if (norm2(d) < CUTOFF) n_brute = n_brute + 1
         end do
      end do
      call check(error, int(size(pair_i)), int(n_brute), "pair count differs from brute force")
      if (allocated(error)) return

      ordered = .true.
      do k = 1, int(size(pair_i), default_int)
         d = xyz(:, pair_i(k)) - xyz(:, pair_j(k))
         if (abs(norm2(d) - distance(k)) > 1.0e-12_dp .or. pair_i(k) >= pair_j(k)) ordered = .false.
         if (k > 1) then
            if (pair_i(k) < pair_i(k - 1)) ordered = .false.
            if (pair_i(k) == pair_i(k - 1) .and. pair_j(k) <= pair_j(k - 1)) ordered = .false.
         end if
      end do
      call check(error, ordered, "pairs are not sorted, or a distance is wrong")
   end subroutine test_neighbour_pairs

   subroutine test_disjoint_set(error)
      type(error_type), allocatable, intent(out) :: error
      type(disjoint_set_t) :: sets
      integer(default_int), allocatable :: label(:)
      integer(default_int) :: n_sets

      call sets%init(6_default_int)
      call sets%merge(5_default_int, 2_default_int)
      call sets%merge(6_default_int, 5_default_int)
      call sets%merge(3_default_int, 4_default_int)
      call sets%labels(label, n_sets)
      call check(error, int(n_sets), 3, "expected three sets")
      if (allocated(error)) return
      call check(error, all(label == [1, 2, 3, 3, 2, 2]), "labels are not numbered by lowest element")
   end subroutine test_disjoint_set

   subroutine test_tree_even(error)
      type(error_type), allocatable, intent(out) :: error
      type(csr_t) :: graph
      integer(default_int), allocatable :: part(:)
      integer(default_int), parameter :: N = 10
      integer(default_int) :: n_parts
      integer(default_int) :: weight(N)

      ! Ten unit nodes, at most four to a part: three parts is the fewest, and
      ! 3 + 3 + 4 the most even way to make them.
      call path_graph(10_default_int, spread(1000.0_dp, 1, 9), graph)
      weight = 1
      call partition_tree(graph, weight, 4_default_int, part, n_parts)
      call check(error, int(n_parts), 3, "expected three parts")
      if (allocated(error)) return
      call check(error, int(cut_cost(graph, part)), 2000, "expected two cuts")
      if (allocated(error)) return
      call check(error, maxval([count(part == 1), count(part == 2), count(part == 3)]), 4, "parts are uneven")
      if (allocated(error)) return
      call check(error, minval([count(part == 1), count(part == 2), count(part == 3)]), 3, "parts are uneven")
   end subroutine test_tree_even

   subroutine test_tree_cheap_edge(error)
      type(error_type), allocatable, intent(out) :: error
      type(csr_t) :: graph
      integer(default_int), allocatable :: part(:)
      integer(default_int), parameter :: N = 6
      integer(default_int) :: n_parts
      integer(default_int) :: weight(N)

      ! Six nodes, at most four to a part. The even split cuts the middle edge,
      ! but the edge after node 2 is cheaper, and cost comes before evenness.
      call path_graph(6_default_int, [3000.0_dp, 1000.0_dp, 3000.0_dp, 3000.0_dp, 3000.0_dp], graph)
      weight = 1
      call partition_tree(graph, weight, 4_default_int, part, n_parts)
      call check(error, all(part == [1, 1, 2, 2, 2, 2]), "the cheap edge was not the one cut")
   end subroutine test_tree_cheap_edge

   subroutine test_tree_oversized(error)
      type(error_type), allocatable, intent(out) :: error
      type(csr_t) :: graph
      integer(default_int), allocatable :: part(:)
      integer(default_int) :: n_parts

      ! The middle node alone outweighs the bound: it stands by itself and the
      ! rest are partitioned around it.
      call path_graph(5_default_int, spread(1000.0_dp, 1, 4), graph)
      call partition_tree(graph, [1_default_int, 1_default_int, 9_default_int, 1_default_int, 1_default_int], &
                          3_default_int, part, n_parts)
      call check(error, all(part == [1, 1, 2, 3, 3]), "the oversized node was not isolated")
   end subroutine test_tree_oversized

   subroutine test_greedy_ring(error)
      type(error_type), allocatable, intent(out) :: error
      integer(default_int), parameter :: N = 12
      type(csr_t) :: graph
      integer(default_int), allocatable :: part(:)
      integer(default_int) :: rows(2*N), cols(2*N), weight(N)
      integer(default_int) :: n_parts, k, p, changes
      real(dp) :: vals(2*N)
      logical :: exact

      do k = 1, N
         rows(2*k - 1) = k
         cols(2*k - 1) = modulo(k, N) + 1
         rows(2*k) = modulo(k, N) + 1
         cols(2*k) = k
      end do
      vals = 1000.0_dp
      weight = 1
      call graph%build_from_coo(N, N, rows, cols, vals)
      call partition_graph(graph, weight, 4_default_int, part, n_parts, exact)
      call check(error,.not. exact, "a ring is not a tree and must not be reported exact")
      if (allocated(error)) return
      do p = 1, n_parts
         call check(error, count(part == p) <= 4, "a part exceeds the bound")
         if (allocated(error)) return
      end do
      ! On a ring, connected parts mean the label changes exactly once per part.
      changes = 0
      do k = 1, N
         if (part(k) /= part(modulo(k, N) + 1)) changes = changes + 1
      end do
      call check(error, int(changes), int(n_parts), "a part is not connected")
      if (allocated(error)) return
      call check(error, int(n_parts), 3, "twelve nodes in fours should give three parts")
   end subroutine test_greedy_ring

   ! ------------------------------------------------------------------
   !  Chemistry
   ! ------------------------------------------------------------------

   subroutine test_water_dimer(error)
      type(error_type), allocatable, intent(out) :: error
      type(structure_t) :: structure
      type(options_t) :: options
      type(bond_graph_t) :: graph
      type(chemistry_t) :: chem
      type(fragmentation_t) :: frag
      type(error_t) :: err

      call water_chain(2_default_int, structure)
      call run(structure, options, graph, chem, frag, err)
      call check(error,.not. err%has_error(), "the pipeline reported an error")
      if (allocated(error)) return
      call check(error, int(graph%n_bonds), 4, "expected four O-H bonds and no hydrogen bond")
      if (allocated(error)) return
      call check(error, all(frag%fragment == [1, 1, 1, 2, 2, 2]), "each water should be a fragment")
      if (allocated(error)) return
      call check(error, all(frag%charge == 0) .and. all(frag%multiplicity == 1), "waters are neutral singlets")
   end subroutine test_water_dimer

   subroutine test_acetate(error)
      type(error_type), allocatable, intent(out) :: error
      type(structure_t) :: structure
      type(options_t) :: options
      type(bond_graph_t) :: graph
      type(chemistry_t) :: chem
      type(fragmentation_t) :: frag
      type(error_t) :: err

      call acetate(structure)
      options%total_charge = -1
      call run(structure, options, graph, chem, frag, err)
      call check(error,.not. err%has_error(), "acetate at charge -1 was refused")
      if (allocated(error)) return
      call check(error, int(frag%charge(1)), -1, "acetate should carry -1")
      if (allocated(error)) return
      ! One C=O and one C-O(-): a single pi bond between the three atoms.
      call check(error, int(sum(chem%n_pi(2:4))), 2, "expected exactly one pi bond in the carboxylate")
   end subroutine test_acetate

   subroutine test_ammonium(error)
      type(error_type), allocatable, intent(out) :: error
      type(structure_t) :: structure
      type(options_t) :: options
      type(bond_graph_t) :: graph
      type(chemistry_t) :: chem
      type(fragmentation_t) :: frag
      type(error_t) :: err
      real(dp), parameter :: A = 0.59_dp

      call make_structure([7, 1, 1, 1, 1], &
                          [0.0_dp, 0.0_dp, 0.0_dp, A, A, A, A, -A, -A, -A, A, -A, -A, -A, A], structure)
      options%total_charge = 1
      call run(structure, options, graph, chem, frag, err)
      call check(error,.not. err%has_error(), "ammonium at charge +1 was refused")
      if (allocated(error)) return
      call check(error, int(chem%formal_charge(1)), 1, "the nitrogen should carry +1")
   end subroutine test_ammonium

   subroutine test_nitromethane(error)
      type(error_type), allocatable, intent(out) :: error
      type(structure_t) :: structure
      type(options_t) :: options
      type(bond_graph_t) :: graph
      type(chemistry_t) :: chem
      type(fragmentation_t) :: frag
      type(error_t) :: err

      ! Acetate's frame with nitrogen in place of the carboxylate carbon. The
      ! nitro group is N(+) with one N=O and one N-O(-), neutral overall.
      call acetate(structure)
      structure%z(2) = 7
      structure%xyz(1, 2) = 1.49_dp
      call run(structure, options, graph, chem, frag, err)
      call check(error,.not. err%has_error(), "neutral nitromethane was refused")
      if (allocated(error)) return
      call check(error, int(chem%formal_charge(2)), 1, "the nitro nitrogen should carry +1")
      if (allocated(error)) return
      call check(error, int(sum(chem%formal_charge(3:4))), -1, "the nitro oxygens should carry -1 between them")
   end subroutine test_nitromethane

   subroutine test_benzene(error)
      type(error_type), allocatable, intent(out) :: error
      type(structure_t) :: structure
      type(options_t) :: options
      type(bond_graph_t) :: graph
      type(chemistry_t) :: chem
      type(fragmentation_t) :: frag
      type(error_t) :: err
      real(dp), parameter :: SIXTH_TURN = acos(0.5_dp)
      integer(default_int) :: k
      real(dp) :: angle

      structure%n_atoms = 12
      allocate (structure%z(12), structure%xyz(3, 12))
      do k = 1, 6
         angle = real(k - 1, dp)*SIXTH_TURN
         structure%z(k) = 6
         structure%z(k + 6) = 1
         structure%xyz(:, k) = [1.39_dp*cos(angle), 1.39_dp*sin(angle), 0.0_dp]
         structure%xyz(:, k + 6) = [2.48_dp*cos(angle), 2.48_dp*sin(angle), 0.0_dp]
      end do
      options%max_atoms = 4
      call run(structure, options, graph, chem, frag, err)
      call check(error,.not. err%has_error(), "benzene was refused")
      if (allocated(error)) return
      call check(error, all(chem%n_pi(1:6) == 1), "every ring carbon should hold one pi bond")
      if (allocated(error)) return
      call check(error, all(chem%bond_class == BOND_FIXED), "no bond of benzene may be cut")
      if (allocated(error)) return
      ! Asked for fragments of four atoms and given no bond to cut, the ring
      ! stays whole and is reported as oversized rather than broken.
      call check(error, frag%n_fragments == 1 .and. frag%n_oversized == 1, "benzene should stay whole")
   end subroutine test_benzene

   subroutine test_butane(error)
      type(error_type), allocatable, intent(out) :: error
      type(structure_t) :: structure
      type(options_t) :: options
      type(bond_graph_t) :: graph
      type(chemistry_t) :: chem
      type(fragmentation_t) :: frag
      type(error_t) :: err
      integer(default_int) :: b

      call butane(structure)
      options%max_atoms = 8
      call run(structure, options, graph, chem, frag, err)
      call check(error,.not. err%has_error(), "butane was refused")
      if (allocated(error)) return
      ! The two end bonds would each cut off a methyl by itself, so they are fixed.
      call check(error, int(count(chem%bond_class == BOND_CC_SP3)), 1, "only the central C-C bond may be cut")
      if (allocated(error)) return
      call check(error, int(size(frag%cut_bonds)), 1, "one cut makes two halves of seven atoms")
      if (allocated(error)) return
      b = frag%cut_bonds(1)
      call check(error, all(graph%bond(:, b) == [2, 3]), "the cut should be the central bond")
      if (allocated(error)) return
      call check(error, all(frag%n_atoms == 7), "the halves should be equal")
      if (allocated(error)) return
      ! Each half has 25 electrons of its own and one more from its cap.
      call check(error, all(frag%multiplicity == 1), "a capped half is a closed shell")
   end subroutine test_butane

   subroutine test_charge_refused(error)
      type(error_type), allocatable, intent(out) :: error
      type(structure_t) :: structure
      type(options_t) :: options
      type(bond_graph_t) :: graph
      type(chemistry_t) :: chem
      type(fragmentation_t) :: frag
      type(error_t) :: err

      ! Acetate is -1. Asked to treat it as neutral, the tool must say so
      ! rather than write a deck whose charges do not add up.
      call acetate(structure)
      call run(structure, options, graph, chem, frag, err)
      call check(error, err%has_error(), "a system charge that contradicts the formal charges was accepted")
   end subroutine test_charge_refused

   subroutine test_group_pairs(error)
      type(error_type), allocatable, intent(out) :: error
      type(structure_t) :: structure
      type(options_t) :: options
      type(bond_graph_t) :: graph
      type(chemistry_t) :: chem
      type(fragmentation_t) :: frag
      type(error_t) :: err

      ! Molecules are grouped two ways, filled to the bound and filled short
      ! of it, and the way that leaves fewer of them alone is kept, then the
      ! one with fewer groups. Waters in a row, 2.8 A apart, show both.

      ! A bound of six atoms fits two waters. Filled short, at five, nothing
      ! would be grouped at all; filled whole gives four pairs.
      call water_chain(8_default_int, structure)
      options%group_atoms = 6
      call run(structure, options, graph, chem, frag, err)
      call check(error,.not. err%has_error(), "the pipeline reported an error")
      if (allocated(error)) return
      call check(error, frag%n_fragments == 4 .and. all(frag%n_atoms == 6), &
                 "eight waters in groups of six atoms should give four pairs")
      if (allocated(error)) return

      ! A bound of twelve fits four. Nine waters filled whole are 4 + 4 + 1,
      ! one water alone; filled short they are 3 + 3 + 3, and that is kept.
      call water_chain(9_default_int, structure)
      options%group_atoms = 12
      call run(structure, options, graph, chem, frag, err)
      call check(error,.not. err%has_error(), "the pipeline reported an error")
      if (allocated(error)) return
      call check(error, all(frag%n_atoms > 3), "a water was left as a fragment by itself")
      if (allocated(error)) return
      call check(error, int(frag%n_fragments), 3, "nine waters should make three groups")
      if (allocated(error)) return

      ! Eight waters at the same bound leave none alone either way, 4 + 4 or
      ! 3 + 3 + 2, so the fewer groups win: filling short must not cost a
      ! group where it saves nothing.
      call water_chain(8_default_int, structure)
      call run(structure, options, graph, chem, frag, err)
      call check(error,.not. err%has_error(), "the pipeline reported an error")
      if (allocated(error)) return
      call check(error, frag%n_fragments == 2 .and. all(frag%n_atoms == 12), &
                 "eight waters in groups of twelve atoms should give two groups of four")
   end subroutine test_group_pairs

   subroutine test_fragment_count(error)
      type(error_type), allocatable, intent(out) :: error
      type(structure_t) :: structure
      type(options_t) :: options
      type(bond_graph_t) :: graph
      type(chemistry_t) :: chem
      type(fragmentation_t) :: frag
      type(error_t) :: err

      ! Eight waters in a row, wanted as four fragments: neighbours pair up.
      call water_chain(8_default_int, structure)
      options%n_fragments = 4
      call run(structure, options, graph, chem, frag, err)
      call check(error,.not. err%has_error(), "the pipeline reported an error")
      if (allocated(error)) return
      call check(error, int(frag%n_fragments), 4, "expected four fragments")
      if (allocated(error)) return
      call check(error, all(frag%n_atoms == 6), "each fragment should be two waters")
      if (allocated(error)) return
      call check(error, size(frag%cut_bonds) == 0, "grouping molecules cuts no bond")
   end subroutine test_fragment_count

   ! ------------------------------------------------------------------
   !  One cut bond per atom
   ! ------------------------------------------------------------------

   subroutine chain_graph(n, graph)
      !! A bare bond graph of n atoms in a row, enough for the repair to walk.
      integer(default_int), intent(in) :: n
      type(bond_graph_t), intent(out) :: graph
      integer(default_int) :: k
      integer(default_int), allocatable :: rows(:), cols(:)
      real(dp), allocatable :: vals(:)

      graph%n_atoms = n
      graph%n_bonds = n - 1
      allocate (rows(2*(n - 1)), cols(2*(n - 1)), vals(2*(n - 1)))
      do k = 1, n - 1
         rows(2*k - 1) = k
         cols(2*k - 1) = k + 1
         rows(2*k) = k + 1
         cols(2*k) = k
         vals(2*k - 1:2*k) = real(k, dp)
      end do
      call graph%adjacency%build_from_coo(n, n, rows, cols, vals)
   end subroutine chain_graph

   subroutine test_repair_lone_unit(error)
      type(error_type), allocatable, intent(out) :: error
      type(bond_graph_t) :: graph
      integer(default_int), parameter :: N = 3
      integer(default_int) :: n_left, n_changed
      integer(default_int) :: fragment(N)

      ! Three atoms, three fragments. The middle atom has two cut bonds and its
      ! fragment is that one atom, so the only cure is for a fragment to cease
      ! to exist. Refusing to empty a fragment once left this unrepaired, and
      ! the deck it produced gave an energy of 4.5e15 Hartree.
      call chain_graph(3_default_int, graph)
      fragment = [1, 2, 3]
      call limit_cuts_per_atom(graph, [1_default_int, 2_default_int, 3_default_int], 3_default_int, &
                               fragment, n_left, n_changed)
      call check(error, int(n_left), 0, "an atom is left with two cut bonds")
      if (allocated(error)) return
      call check(error, fragment(2) == fragment(1) .or. fragment(2) == fragment(3), &
                 "the middle atom should have joined a neighbour")
   end subroutine test_repair_lone_unit

   subroutine test_repair_branch(error)
      type(error_type), allocatable, intent(out) :: error
      type(bond_graph_t) :: graph
      integer(default_int), parameter :: N = 5
      integer(default_int) :: n_left, n_changed, k
      integer(default_int) :: fragment(N)

      ! Five atoms in a row cut as 2 + 1 + 2: the middle atom carries two cuts.
      ! One atom changing sides cures it, either the middle one joining a
      ! side or a neighbour joining the middle, and no fragment may pass three.
      call chain_graph(5_default_int, graph)
      fragment = [1, 1, 2, 3, 3]
      call limit_cuts_per_atom(graph, [(k, k=1, 5)], 3_default_int, fragment, n_left, n_changed)
      call check(error, int(n_left), 0, "an atom is left with two cut bonds")
      if (allocated(error)) return
      do k = 2, 4
         call check(error, fragment(k) == fragment(k - 1) .or. fragment(k) == fragment(k + 1), &
                    "an inner atom is cut on both sides")
         if (allocated(error)) return
      end do
      call check(error, int(n_changed), 1, "exactly one atom should have moved")
      if (allocated(error)) return
      do k = 1, 3
         call check(error, count(fragment == k) <= 3, "a fragment outgrew the bound")
         if (allocated(error)) return
      end do
   end subroutine test_repair_branch

   ! ------------------------------------------------------------------
   !  Adjusted frozen orbitals
   ! ------------------------------------------------------------------

   subroutine test_frozen_orbitals(error)
      type(error_type), allocatable, intent(out) :: error
      type(structure_t) :: structure
      type(options_t) :: options
      type(bond_graph_t) :: graph
      type(chemistry_t) :: chem
      type(fragmentation_t) :: frag
      type(error_t) :: err

      ! Butane cut in the middle. Both ends of the cut are four-coordinate
      ! carbons, so the detached one is the lower-numbered, atom 2: the choice
      ! metalquicha makes when a deck names none.
      call butane(structure)
      options%max_atoms = 8
      options%frozen_orbitals = .true.
      call build_bond_graph(structure, BOND_SCALE, graph, err)
      call assign_chemistry(structure, graph, .false., chem, frozen_orbitals=.true.)
      call fragment_structure(structure, graph, chem, options, frag, err)
      call check(error,.not. err%has_error(), "butane was refused")
      if (allocated(error)) return
      call check(error, allocated(frag%detached_atoms), "no detached atoms were recorded")
      if (allocated(error)) return
      call check(error, size(frag%detached_atoms) == 1 .and. size(frag%cut_bonds) == 1, "expected one cut")
      if (allocated(error)) return
      call check(error, int(frag%detached_atoms(1)), 2, "the detached atom should be carbon 2")
      if (allocated(error)) return
      ! One electron moves across the cut instead of two caps being added, so
      ! the halves are still closed shells.
      call check(error, all(frag%multiplicity == 1), "the halves should be singlets")
   end subroutine test_frozen_orbitals

   subroutine test_ring_bonds(error)
      type(error_type), allocatable, intent(out) :: error
      integer(default_int), parameter :: N = 8
      type(bond_graph_t) :: graph
      integer(default_int) :: rows(2*N), cols(2*N)
      integer(default_int) :: k
      real(dp) :: vals(2*N)
      logical, allocatable :: in_ring(:)

      ! A six-ring, atoms 1 to 6, with a tail of two, 6-7-8. metalquicha
      ! refuses a frozen-orbital cut on any bond whose atoms are joined
      ! another way, so every ring bond must be told from the tail's bridges.
      graph%n_atoms = N
      graph%n_bonds = N
      allocate (graph%bond(2, N))
      do k = 1, 6
         graph%bond(:, k) = [k, modulo(k, 6_default_int) + 1]
      end do
      graph%bond(:, 7) = [6, 7]
      graph%bond(:, 8) = [7, 8]
      do k = 1, N
         rows(2*k - 1) = graph%bond(1, k)
         cols(2*k - 1) = graph%bond(2, k)
         rows(2*k) = graph%bond(2, k)
         cols(2*k) = graph%bond(1, k)
         vals(2*k - 1:2*k) = real(k, dp)
      end do
      call graph%adjacency%build_from_coo(N, N, rows, cols, vals)
      in_ring = ring_bonds(graph)
      call check(error, all(in_ring(1:6)), "a bond of the ring was taken for a bridge")
      if (allocated(error)) return
      call check(error,.not. any(in_ring(7:8)), "a bond of the tail was taken for a ring bond")
   end subroutine test_ring_bonds

   subroutine test_cuts_apart(error)
      type(error_type), allocatable, intent(out) :: error
      integer(default_int), parameter :: N = 6
      type(bond_graph_t) :: graph
      integer(default_int) :: n_left, n_changed, k
      integer(default_int) :: fragment(N)

      ! Six atoms in a row cut as 2 + 2 + 2. The middle fragment's two atoms
      ! are bonded to each other and each carries a cut. With hydrogen caps
      ! that is allowed: no atom has two cuts.
      call chain_graph(N, graph)
      fragment = [1, 1, 2, 2, 3, 3]
      call limit_cuts_per_atom(graph, [(k, k=1, N)], 4_default_int, fragment, n_left, n_changed)
      call check(error, n_left == 0 .and. n_changed == 0, "caps should leave 2 + 2 + 2 alone")
      if (allocated(error)) return

      ! With frozen orbitals it is not: metalquicha's two-body expansion then
      ! omits a term of the order of a hartree. One atom changes sides, which
      ! leaves a single cut with nothing beside it.
      call limit_cuts_per_atom(graph, [(k, k=1, N)], 4_default_int, fragment, n_left, n_changed, apart=.true.)
      call check(error, int(n_left), 0, "two cuts are still at bonded atoms")
      if (allocated(error)) return
      do k = 2, N - 2
         ! Three atoms in a row in three different fragments would be two cuts in a row.
         call check(error,.not. (fragment(k) /= fragment(k - 1) .and. fragment(k + 1) /= fragment(k) &
                                 .and. fragment(k + 2) /= fragment(k + 1)), "cuts on consecutive bonds")
         if (allocated(error)) return
         call check(error,.not. (fragment(k) /= fragment(k - 1) .and. fragment(k + 1) == fragment(k) &
                                 .and. fragment(k + 2) /= fragment(k + 1)), "two cuts at bonded atoms")
         if (allocated(error)) return
      end do
   end subroutine test_cuts_apart

   ! ------------------------------------------------------------------
   !  Charges and spins the octet count must not guess
   ! ------------------------------------------------------------------

   subroutine test_phenoxide(error)
      type(error_type), allocatable, intent(out) :: error
      type(structure_t) :: structure
      type(options_t) :: options
      type(bond_graph_t) :: graph
      type(chemistry_t) :: chem
      type(fragmentation_t) :: frag
      type(error_t) :: err
      real(dp), parameter :: SIXTH_TURN = acos(0.5_dp)
      integer(default_int) :: k
      real(dp) :: angle

      ! Benzene with one hydrogen replaced by oxygen, listed first so that a
      ! matching taken in atom order would pair it with its carbon and leave a
      ! ring carbon short. The ring must keep its three pi bonds and the
      ! oxygen the charge, with nothing left to ask the user about.
      structure%n_atoms = 12
      allocate (structure%z(12), structure%xyz(3, 12))
      structure%z(1) = 8
      structure%xyz(:, 1) = [2.75_dp, 0.0_dp, 0.0_dp]
      do k = 1, 6
         angle = real(k - 1, dp)*SIXTH_TURN
         structure%z(k + 1) = 6
         structure%xyz(:, k + 1) = [1.39_dp*cos(angle), 1.39_dp*sin(angle), 0.0_dp]
         if (k == 1) cycle
         structure%z(k + 6) = 1
         structure%xyz(:, k + 6) = [2.48_dp*cos(angle), 2.48_dp*sin(angle), 0.0_dp]
      end do
      options%total_charge = -1
      call run(structure, options, graph, chem, frag, err)
      call check(error,.not. err%has_error(), "phenoxide at charge -1 was refused")
      if (allocated(error)) return
      call check(error, all(chem%octet_applies), "no atom of phenoxide should be beyond the octet count")
      if (allocated(error)) return
      call check(error, int(chem%formal_charge(1)), -1, "the oxygen should carry the charge")
      if (allocated(error)) return
      call check(error, int(frag%charge_by_difference), 0, "the charge should be found, not taken by difference")
   end subroutine test_phenoxide

   subroutine expect_charge(structure, charge, name, error)
      !! The octet count must place every atom of `structure` and find `charge`.
      type(structure_t), intent(in) :: structure
      integer(default_int), intent(in) :: charge
      character(len=*), intent(in) :: name
      type(error_type), allocatable, intent(out) :: error
      type(options_t) :: options
      type(bond_graph_t) :: graph
      type(chemistry_t) :: chem
      type(fragmentation_t) :: frag
      type(error_t) :: err

      options%total_charge = charge
      call run(structure, options, graph, chem, frag, err)
      call check(error,.not. err%has_error(), name//" was refused")
      if (allocated(error)) return
      call check(error, all(chem%octet_applies), name//": an atom was marked as beyond the octet count")
      if (allocated(error)) return
      call check(error, int(sum(chem%formal_charge)), int(charge), name//": the formal charges do not add up")
   end subroutine expect_charge

   subroutine test_charges_still_found(error)
      type(error_type), allocatable, intent(out) :: error
      type(structure_t) :: structure
      real(dp), parameter :: SIXTH_TURN = acos(0.5_dp)
      real(dp), parameter :: T = 0.84_dp
      integer(default_int) :: k
      real(dp) :: angle

      ! Each of these has an atom that looks like one the count cannot place,
      ! and is in fact counted correctly. A rule drawn too wide once refused
      ! them all, so that a cyanide or perchlorate salt needed every anion's
      ! charge spelled out.

      ! Cyanide: a terminal carbon one pi bond short carries a lone pair.
      call make_structure([6, 7], [0.0_dp, 0.0_dp, 0.0_dp, 1.17_dp, 0.0_dp, 0.0_dp], structure)
      call expect_charge(structure, -1_default_int, "cyanide", error)
      if (allocated(error)) return

      ! Hydrogen isocyanide: the same carbon, beside a positive nitrogen.
      call make_structure([1, 7, 6], [-1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                                      1.17_dp, 0.0_dp, 0.0_dp], structure)
      call expect_charge(structure, 0_default_int, "hydrogen isocyanide", error)
      if (allocated(error)) return

      ! Perchlorate: a halogen with four neighbours, all terminal oxygens.
      call make_structure([17, 8, 8, 8, 8], [0.0_dp, 0.0_dp, 0.0_dp, T, T, T, T, -T, -T, &
                                             -T, T, -T, -T, -T, T], structure)
      call expect_charge(structure, -1_default_int, "perchlorate", error)
      if (allocated(error)) return

      ! The ylide H2C=PH3: a three-coordinate carbon short of a partner,
      ! beside a four-coordinate phosphorus.
      call make_structure([15, 6, 1, 1, 1, 1, 1], &
                          [0.0_dp, 0.0_dp, 0.0_dp, 1.67_dp, 0.0_dp, 0.0_dp, &
                           -0.47_dp, 1.34_dp, 0.0_dp, -0.47_dp, -0.67_dp, 1.16_dp, -0.47_dp, -0.67_dp, -1.16_dp, &
                           2.21_dp, 0.94_dp, 0.0_dp, 2.21_dp, -0.94_dp, 0.0_dp], structure)
      call expect_charge(structure, 0_default_int, "the ylide", error)
      if (allocated(error)) return

      ! Pyridine N-oxide, oxygen first: the ring carbon left over takes the
      ! nitrogen's lone pair, and the oxygen keeps the negative charge.
      structure%n_atoms = 12
      deallocate (structure%z, structure%xyz)
      allocate (structure%z(12), structure%xyz(3, 12))
      structure%z(1) = 8
      structure%xyz(:, 1) = [2.69_dp, 0.0_dp, 0.0_dp]
      do k = 1, 6
         angle = real(k - 1, dp)*SIXTH_TURN
         structure%z(k + 1) = merge(7, 6, k == 1)
         structure%xyz(:, k + 1) = [1.39_dp*cos(angle), 1.39_dp*sin(angle), 0.0_dp]
         if (k == 1) cycle
         structure%z(k + 6) = 1
         structure%xyz(:, k + 6) = [2.48_dp*cos(angle), 2.48_dp*sin(angle), 0.0_dp]
      end do
      call expect_charge(structure, 0_default_int, "pyridine N-oxide", error)
   end subroutine test_charges_still_found

   subroutine test_anions_stay_negative(error)
      type(error_type), allocatable, intent(out) :: error
      type(structure_t) :: structure
      real(dp), parameter :: FIFTH_TURN = 1.2566370614359172_dp
      integer(default_int) :: k
      real(dp) :: angle

      ! An atom left short beside one with a lone pair used to take that pair,
      ! which turned an anion into a cation: nitrite came out as NO2(+) and
      ! every azolate two units too positive. Read alone they were refused by
      ! the total; beside a metal, or an error of the other sign, they were
      ! written wrong.

      ! Nitrite, bent: one N=O and one N-O(-).
      call make_structure([7, 8, 8], [0.0_dp, 0.0_dp, 0.0_dp, 0.65_dp, 1.05_dp, 0.0_dp, &
                                      0.65_dp, -1.05_dp, 0.0_dp], structure)
      call expect_charge(structure, -1_default_int, "nitrite", error)
      if (allocated(error)) return

      ! Hydroperoxide: the terminal oxygen keeps its charge.
      call make_structure([1, 8, 8], [-0.9_dp, 0.3_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                                      0.7_dp, -1.25_dp, 0.0_dp], structure)
      call expect_charge(structure, -1_default_int, "hydroperoxide", error)
      if (allocated(error)) return

      ! Pyrazolate: a five-ring of two adjacent nitrogens and three carbons,
      ! nitrogens first so the matching meets them before the carbons.
      deallocate (structure%z, structure%xyz)
      structure%n_atoms = 8
      allocate (structure%z(8), structure%xyz(3, 8))
      do k = 1, 5
         angle = real(k - 1, dp)*FIFTH_TURN
         structure%z(k) = merge(7, 6, k <= 2)
         structure%xyz(:, k) = [1.15_dp*cos(angle), 1.15_dp*sin(angle), 0.0_dp]
         if (k <= 2) cycle
         structure%z(k + 3) = 1
         structure%xyz(:, k + 3) = [2.23_dp*cos(angle), 2.23_dp*sin(angle), 0.0_dp]
      end do
      call expect_charge(structure, -1_default_int, "pyrazolate", error)
      if (allocated(error)) return

      ! Azide is linear, and there the central nitrogen does give its pair.
      call make_structure([7, 7, 7], [-1.17_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                                      1.17_dp, 0.0_dp, 0.0_dp], structure)
      call expect_charge(structure, -1_default_int, "azide", error)
   end subroutine test_anions_stay_negative

   subroutine test_difference_needs_total(error)
      type(error_type), allocatable, intent(out) :: error
      type(structure_t) :: structure
      type(options_t) :: options
      type(bond_graph_t) :: graph
      type(chemistry_t) :: chem
      type(fragmentation_t) :: frag
      type(error_t) :: err

      ! A fragment whose charge is taken by difference absorbs every error in
      ! the others and in the total. With the total merely defaulted to zero
      ! that is a guess, so the run must stop and ask.
      call make_structure([17, 9, 9, 9], [0.0_dp, 0.0_dp, 0.0_dp, 1.60_dp, 0.0_dp, 0.0_dp, &
                                          0.0_dp, 1.70_dp, 0.0_dp, 0.0_dp, -1.70_dp, 0.0_dp], structure)
      options%charge_stated = .false.
      call run(structure, options, graph, chem, frag, err)
      call check(error, err%has_error(), "a charge was taken by difference from a total nobody stated")
      if (allocated(error)) return
      options%charge_stated = .true.
      call run(structure, options, graph, chem, frag, err)
      call check(error,.not. err%has_error() .and. frag%charge_by_difference == 1, &
                 "with the total stated the charge should be taken by difference")
   end subroutine test_difference_needs_total

   subroutine test_angle_exclusion(error)
      type(error_type), allocatable, intent(out) :: error
      type(structure_t) :: structure
      type(bond_graph_t) :: graph
      type(error_t) :: err

      ! Three carbons, two bonds of 1.54 A and the third pair 1.80 A apart:
      ! inside 1.25 times the summed radii, as the bridgeheads of
      ! bicyclo[1.1.1]pentane are, and not a bond.
      call make_structure([6, 6, 6], [0.0_dp, 0.0_dp, 0.0_dp, 1.80_dp, 0.0_dp, 0.0_dp, &
                                      0.90_dp, 1.25_dp, 0.0_dp], structure)
      call build_bond_graph(structure, BOND_SCALE, graph, err)
      call check(error, int(graph%n_bonds), 2, "the stretched pair across the angle was bonded")
      if (allocated(error)) return

      ! A real three-membered ring keeps all three.
      call make_structure([6, 6, 6], [0.0_dp, 0.0_dp, 0.0_dp, 1.51_dp, 0.0_dp, 0.0_dp, &
                                      0.755_dp, 1.308_dp, 0.0_dp], structure)
      call build_bond_graph(structure, BOND_SCALE, graph, err)
      call check(error, int(graph%n_bonds), 3, "cyclopropane lost a bond")
   end subroutine test_angle_exclusion

   subroutine test_paths(error)
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err

      call check(error, normalised("out//d.json"), "out/d.json", "a doubled slash was kept")
      if (allocated(error)) return
      call check(error, normalised("./geo/./../g.xyz"), "g.xyz", "dot parts were kept")
      if (allocated(error)) return
      call check(error, normalised("../a/b/../c"), "../a/c", "a leading .. must stay")
      if (allocated(error)) return
      call check(error, normalised("/a/../../b"), "/b", "nothing lies above the root")
      if (allocated(error)) return

      ! Beside each other, however the directory is spelt: the file name alone.
      call check(error, path_from_deck(normalised("geo/g.xyz"), normalised("geo/./d.json"), err), "g.xyz", &
                 "a deck beside its geometry should name it by file name")
      if (allocated(error)) return
      ! An absolute geometry path is written as it is.
      call check(error, path_from_deck("/data/g.xyz", "out/d.json", err), "/data/g.xyz", &
                 "an absolute geometry path was changed")
      if (allocated(error)) return
      ! In another directory the geometry is named in full, never by counting
      ! steps out of the deck's directory.
      call check(error, index(path_from_deck("g.xyz", "out/d.json", err), "..") == 0, &
                 "a relative path was counted out of the deck's directory")
   end subroutine test_paths

   subroutine test_chlorine_trifluoride(error)
      type(error_type), allocatable, intent(out) :: error
      type(structure_t) :: structure
      type(options_t) :: options
      type(bond_graph_t) :: graph
      type(chemistry_t) :: chem
      type(fragmentation_t) :: frag
      type(error_t) :: err

      ! A halogen with three neighbours that are not oxygens shares electrons
      ! over three centres. The count would call the chlorine +2.
      call make_structure([17, 9, 9, 9], [0.0_dp, 0.0_dp, 0.0_dp, 1.60_dp, 0.0_dp, 0.0_dp, &
                                          0.0_dp, 1.70_dp, 0.0_dp, 0.0_dp, -1.70_dp, 0.0_dp], structure)
      call run(structure, options, graph, chem, frag, err)
      call check(error,.not. chem%octet_applies(1), "the chlorine should be beyond the octet count")
      if (allocated(error)) return
      ! Alone, it takes the system charge by difference.
      call check(error,.not. err%has_error() .and. frag%charge(1) == 0 .and. frag%charge_by_difference == 1, &
                 "ClF3 should be neutral by difference")
   end subroutine test_chlorine_trifluoride

   subroutine test_methyl_radical(error)
      type(error_type), allocatable, intent(out) :: error
      type(structure_t) :: structure
      type(options_t) :: options
      type(bond_graph_t) :: graph
      type(chemistry_t) :: chem
      type(fragmentation_t) :: frag
      type(error_t) :: err

      ! A carbon with three neighbours and no pi partner is a cation, an anion
      ! or a radical: the count cannot say, and used to answer -1 regardless.
      call make_structure([6, 1, 1, 1], &
                          [0.0_dp, 0.0_dp, 0.0_dp, 1.08_dp, 0.0_dp, 0.0_dp, &
                           -0.54_dp, 0.935_dp, 0.0_dp, -0.54_dp, -0.935_dp, 0.0_dp], structure)
      call run(structure, options, graph, chem, frag, err)
      call check(error, err%has_error(), "an odd electron count was accepted without --allow-open-shell")
      if (allocated(error)) return
      call check(error,.not. chem%octet_applies(1), "the carbon's charge should be marked unknown")
      if (allocated(error)) return

      ! Neutral by difference, and then the one flag is enough.
      options%allow_open_shell = .true.
      call run(structure, options, graph, chem, frag, err)
      call check(error,.not. err%has_error(), "the methyl radical needed more than --allow-open-shell")
      if (allocated(error)) return
      call check(error, frag%charge(1) == 0 .and. frag%multiplicity(1) == 2, "expected a neutral doublet")
   end subroutine test_methyl_radical

   subroutine test_dioxygen(error)
      type(error_type), allocatable, intent(out) :: error
      type(structure_t) :: structure
      type(options_t) :: options
      type(bond_graph_t) :: graph
      type(chemistry_t) :: chem
      type(fragmentation_t) :: frag
      type(error_t) :: err

      ! Sixteen electrons: parity says singlet, the molecule is a triplet.
      call make_structure([8, 8], [0.0_dp, 0.0_dp, 0.0_dp, 1.21_dp, 0.0_dp, 0.0_dp], structure)
      call run(structure, options, graph, chem, frag, err)
      call check(error,.not. err%has_error(), "O2 was refused")
      if (allocated(error)) return
      call check(error, int(frag%n_assumed_singlet), 1, "O2 written as a singlet should be flagged")
      if (allocated(error)) return

      allocate (options%multiplicity_atoms(1), options%multiplicity_values(1))
      options%multiplicity_atoms = 1
      options%multiplicity_values = 3
      call run(structure, options, graph, chem, frag, err)
      call check(error,.not. err%has_error(), "a stated triplet was refused")
      if (allocated(error)) return
      call check(error, frag%multiplicity(1) == 3 .and. frag%n_assumed_singlet == 0, "expected a stated triplet")
      if (allocated(error)) return

      options%multiplicity_values = 2
      call run(structure, options, graph, chem, frag, err)
      call check(error, err%has_error(), "a doublet with sixteen electrons was accepted")
   end subroutine test_dioxygen

end module test_frg_cases

program test_frg
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_frg_cases, only: collect_frg_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)

   stat = 0
   testsuites = [new_testsuite("fragmenter", collect_frg_tests)]
   do is = 1, size(testsuites)
      write (error_unit, "(a)") "Testing: "//testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do
   if (stat > 0) then
      write (error_unit, "(i0, a)") stat, " test(s) failed!"
      error stop 1
   end if
end program test_frg
