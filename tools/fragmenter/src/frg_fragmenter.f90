!! The fragmentation pipeline: molecules, cuts, groups, charges.
module frg_fragmenter
   !! Turns a bond graph and its chemistry into a list of fragments.
   use pic_types, only: dp, default_int, int64, int_index
   use pic_sorting, only: sort_index
   use pic_error, only: error_t, ERROR_VALIDATION
   use pic_csr, only: csr_t
   use pic_strings, only: to_string
   use frg_structure, only: structure_t
   use frg_elements, only: is_metal, is_ionic_metal
   use frg_bonding, only: bond_graph_t, chemistry_t, BOND_FIXED, N_BOND_CLASSES
   use frg_disjoint_set, only: disjoint_set_t
   use frg_spatial, only: neighbour_pairs
   use frg_partition, only: partition_graph, partition_greedy, absorb_small
   implicit none
   private

   public :: options_t, fragmentation_t, fragment_structure, limit_cuts_per_atom, merge_multiply_joined

   type :: options_t
      !! What the user asked for.
      integer(default_int) :: max_atoms = 0
         !! Largest fragment in atoms; zero cuts no bond
      integer(default_int) :: n_fragments = 0
         !! Wanted number of fragments; zero leaves it to `max_atoms`
      integer(default_int) :: group_atoms = 0
         !! Merge whole molecules into groups of at most this many atoms; zero merges none
      integer(default_int) :: total_charge = 0
         !! Charge of the whole system
      logical :: charge_stated = .true.
         !! Whether `total_charge` was given and not merely defaulted; a charge taken by difference needs it
      real(dp) :: contact_cutoff = 4.0_dp
         !! Distance in Angstrom under which two molecules count as neighbours
      logical :: frozen_orbitals = .false.
         !! Partition for adjusted frozen orbitals: two fragments may share one cut bond at most
      logical :: allow_open_shell = .false.
         !! Accept a fragment with an odd electron count as a doublet
      integer(default_int), allocatable :: charge_atoms(:)
         !! 1-based atoms naming the fragments whose charge the user states
      integer(default_int), allocatable :: charge_values(:)
         !! The charge stated for the fragment holding each of `charge_atoms`
      integer(default_int), allocatable :: multiplicity_atoms(:)
         !! 1-based atoms naming the fragments whose multiplicity the user states
      integer(default_int), allocatable :: multiplicity_values(:)
         !! The multiplicity stated for the fragment holding each of `multiplicity_atoms`
   end type options_t

   type :: fragmentation_t
      !! The fragments and how they were arrived at.
      integer(default_int) :: n_fragments = 0
         !! Number of fragments
      integer(default_int), allocatable :: fragment(:)
         !! Fragment of each atom, numbered by each fragment's lowest atom
      integer(default_int), allocatable :: n_atoms(:)
         !! Atoms in each fragment
      integer(default_int), allocatable :: charge(:)
         !! Charge of each fragment
      integer(default_int), allocatable :: multiplicity(:)
         !! Spin multiplicity of each fragment
      integer(default_int), allocatable :: cut_bonds(:)
         !! Index into the bond graph of each bond cut
      integer(default_int) :: cuts_by_class(N_BOND_CLASSES) = 0
         !! Number of bonds cut in each class
      integer(int64) :: cut_cost = 0
         !! Summed cost of the cut bonds, in thousandths
      integer(default_int) :: group_atoms_used = 0
         !! The bound on a group of whole molecules, or zero when none were grouped
      integer(default_int) :: max_atoms_used = 0
         !! The size bound in force, which a wanted fragment count determines
      integer(default_int) :: n_molecules_cut = 0
         !! Molecules that had to be cut
      integer(default_int) :: n_molecules_exact = 0
         !! Of those, how many were cut provably at the lowest cost
      integer(default_int) :: n_oversized = 0
         !! Fragments above the bound
      integer(default_int), allocatable :: detached_atoms(:)
         !! For adjusted frozen orbitals, the detached end of each cut bond, 1-based, parallel to `cut_bonds`
      integer(default_int) :: n_ring_merges = 0
         !! Fragments merged into a neighbour they were joined to by more than one cut bond
      integer(default_int) :: n_shared_caps = 0
         !! Atoms left carrying more than one cut bond, which no move could resolve
      integer(default_int) :: n_wanted = 0
         !! The fragment count asked for, or zero; grouping needs contacts, so more can remain
      integer(default_int) :: n_assumed_singlet = 0
         !! Fragments written as singlets that may not be: one holding a transition metal, or O2
      integer(default_int) :: charge_by_difference = 0
         !! Fragment whose charge was set from the total, or zero
      integer(default_int) :: charge_of_the_rest = 0
         !! Summed charge of every other fragment when one was set from the total
   end type fragmentation_t

   real(dp), parameter :: GROUP_FILL = 0.9_dp
      !! Share of the group bound that greedy grouping fills, the rest left for stragglers
   integer(default_int), parameter :: SEARCH_WINDOW = 16
      !! Size bounds tried on each side of the bisection's answer when a fragment count is asked for

contains

   subroutine fragment_structure(structure, graph, chem, options, frag, err)
      !! Partition the structure into fragments and give each a charge.
      type(structure_t), intent(in) :: structure
      type(bond_graph_t), intent(in) :: graph
      type(chemistry_t), intent(in) :: chem
      type(options_t), intent(in) :: options
      type(fragmentation_t), intent(out) :: frag
      type(error_t), intent(inout) :: err

      type(disjoint_set_t) :: units
      type(csr_t) :: unit_graph
      integer(default_int), allocatable :: unit_of(:), unit_weight(:), unit_molecule(:)
      integer(default_int), allocatable :: contact_i(:), contact_j(:)
      real(dp), allocatable :: contact_r(:), unit_centre(:, :)
      integer(default_int) :: n_units, b, i, lo, hi, mid, n_mid, floor_bound, best_bound, best_count

      ! Atoms joined by fixed bonds form the units no cut can separate.
      call units%init(graph%n_atoms)
      do b = 1, graph%n_bonds
         if (chem%bond_class(b) == BOND_FIXED) call units%merge(graph%bond(1, b), graph%bond(2, b))
      end do
      call units%labels(unit_of, n_units)
      allocate (unit_weight(n_units), unit_molecule(n_units), unit_centre(3, n_units))
      unit_weight = 0
      unit_centre = 0.0_dp
      do i = 1, graph%n_atoms
         unit_weight(unit_of(i)) = unit_weight(unit_of(i)) + 1
         unit_molecule(unit_of(i)) = graph%molecule(i)
         unit_centre(:, unit_of(i)) = unit_centre(:, unit_of(i)) + structure%xyz(:, i)
      end do
      do i = 1, n_units
         unit_centre(:, i) = unit_centre(:, i)/real(unit_weight(i), dp)
      end do
      call build_unit_graph(graph, chem, unit_of, n_units, unit_graph, err)
      if (err%has_error()) return

      if (options%n_fragments > 0 .and. (options%max_atoms > 0 .or. options%group_atoms > 0)) then
         call err%set(ERROR_VALIDATION, "a fragment count sets the size bound and the grouping itself; "// &
                      "give it without a maximum fragment size or a group size")
         return
      end if

      if (options%group_atoms > 0 .or. options%n_fragments > 0) then
         call neighbour_pairs(structure%xyz, options%contact_cutoff, contact_i, contact_j, contact_r)
      else
         allocate (contact_i(0), contact_j(0), contact_r(0))
      end if

      if (options%n_fragments > 0) then
         ! A bound below the largest uncuttable unit only makes that unit
         ! oversized. Bisection finds roughly where the count falls to the
         ! one asked for; the count is not monotone in the bound, and at some
         ! bounds an atom is left with two cut bonds, so the bounds around
         ! that point are then tried one by one and the best kept: no atom
         ! with two cuts, the most fragments not above the count, and of
         ! those the smallest bound.
         floor_bound = maxval(unit_weight)
         lo = floor_bound
         hi = max(floor_bound, graph%n_atoms)
         do while (lo < hi)
            mid = (lo + hi)/2
            call assemble(mid, mid, n_mid)
            if (n_mid <= options%n_fragments) then
               hi = mid
            else
               lo = mid + 1
            end if
         end do
         best_bound = 0
         best_count = 0
         do mid = max(floor_bound, lo - SEARCH_WINDOW), min(graph%n_atoms, lo + SEARCH_WINDOW)
            call assemble(mid, mid, n_mid)
            if (frag%n_shared_caps > 0 .or. n_mid > options%n_fragments) cycle
            if (n_mid > best_count) then
               best_count = n_mid
               best_bound = mid
            end if
         end do
         ! Nothing in the window qualifies: molecules that touch nothing keep
         ! the count above what was asked. The whole system as the bound is
         ! then the most that can be done.
         if (best_bound == 0) best_bound = max(floor_bound, graph%n_atoms)
         frag%max_atoms_used = best_bound
         frag%group_atoms_used = best_bound
         frag%n_wanted = options%n_fragments
         call assemble(best_bound, best_bound, n_mid)
      else
         frag%max_atoms_used = options%max_atoms
         frag%group_atoms_used = options%group_atoms
         call assemble(options%max_atoms, options%group_atoms, n_mid)
      end if

      call finish(structure, graph, chem, options, frag, err)

   contains

      subroutine assemble(max_atoms, group_atoms, n_found)
         !! Cut every molecule above `max_atoms`, then group whole molecules up to `group_atoms`.
         integer(default_int), intent(in) :: max_atoms, group_atoms
         integer(default_int), intent(out) :: n_found

         integer(default_int), allocatable :: unit_fragment(:), molecule_atoms(:), start(:), members(:)
         integer(default_int), allocatable :: local_of(:), local_weight(:), part(:), rows(:), cols(:)
         real(dp), allocatable :: vals(:), local_xyz(:, :)
         logical, allocatable :: whole(:)
         type(csr_t) :: local_graph
         type(error_t) :: local_err
         integer(default_int) :: m, u, v, p, k, n_local, n_edges, n_parts, n_total
         logical :: exact

         frag%n_molecules_cut = 0
         frag%n_molecules_exact = 0

         allocate (molecule_atoms(graph%n_molecules), start(graph%n_molecules + 1))
         molecule_atoms = 0
         start = 0
         do u = 1, n_units
            molecule_atoms(unit_molecule(u)) = molecule_atoms(unit_molecule(u)) + unit_weight(u)
            start(unit_molecule(u) + 1) = start(unit_molecule(u) + 1) + 1
         end do
         start(1) = 1
         do m = 1, graph%n_molecules
            start(m + 1) = start(m) + start(m + 1)
         end do
         allocate (members(n_units), local_of(n_units), unit_fragment(n_units))
         block
            integer(default_int), allocatable :: fill(:)
            fill = start(1:graph%n_molecules)
            do u = 1, n_units
               members(fill(unit_molecule(u))) = u
               fill(unit_molecule(u)) = fill(unit_molecule(u)) + 1
            end do
         end block

         allocate (whole(graph%n_molecules))
         n_total = 0
         do m = 1, graph%n_molecules
            n_local = start(m + 1) - start(m)
            whole(m) = max_atoms <= 0 .or. molecule_atoms(m) <= max_atoms .or. n_local == 1
            if (whole(m)) then
               n_total = n_total + 1
               unit_fragment(members(start(m):start(m + 1) - 1)) = n_total
               cycle
            end if

            n_edges = 0
            do k = 1, n_local
               u = members(start(m) + k - 1)
               local_of(u) = k
               n_edges = n_edges + unit_graph%row_ptr(u + 1) - unit_graph%row_ptr(u)
            end do
            allocate (rows(n_edges), cols(n_edges), vals(n_edges), local_weight(n_local), local_xyz(3, n_local))
            n_edges = 0
            do k = 1, n_local
               u = members(start(m) + k - 1)
               local_weight(k) = unit_weight(u)
               local_xyz(:, k) = unit_centre(:, u)
               do p = unit_graph%row_ptr(u), unit_graph%row_ptr(u + 1) - 1
                  n_edges = n_edges + 1
                  rows(n_edges) = k
                  cols(n_edges) = local_of(unit_graph%col_idx(p))
                  vals(n_edges) = unit_graph%values(p)
               end do
            end do
            call local_graph%build_from_coo(n_local, n_local, rows, cols, vals, local_err)
            call partition_graph(local_graph, local_weight, max_atoms, part, n_parts, exact, local_xyz)
            do k = 1, n_local
               unit_fragment(members(start(m) + k - 1)) = n_total + part(k)
            end do
            n_total = n_total + n_parts
            frag%n_molecules_cut = frag%n_molecules_cut + 1
            if (exact) frag%n_molecules_exact = frag%n_molecules_exact + 1
            deallocate (rows, cols, vals, local_weight, local_xyz, part)
         end do

         if (allocated(frag%fragment)) deallocate (frag%fragment)
         allocate (frag%fragment(graph%n_atoms))
         do v = 1, graph%n_atoms
            frag%fragment(v) = unit_fragment(unit_of(v))
         end do

         if (max_atoms > 0) then
            call limit_cuts_per_atom(graph, unit_of, max_atoms, frag%fragment, frag%n_shared_caps, k)
            ! A unit moved afterwards means the cut is no longer the one proved cheapest.
            if (k > 0) frag%n_molecules_exact = 0
         end if
         if (options%frozen_orbitals) then
            call merge_multiply_joined(graph, frag%fragment, frag%n_ring_merges)
            if (frag%n_ring_merges > 0) then
               ! The merges undid cuts: the proof no longer holds, and a
               ! merge may have removed both cuts an atom was left with.
               frag%n_molecules_exact = 0
               frag%n_shared_caps = atoms_with_two_cuts(graph, frag%fragment)
            end if
         end if
         if (group_atoms > 0) call group_molecules(group_atoms, whole, molecule_atoms, n_total)
         call renumber(frag%fragment, n_found)
         frag%n_fragments = n_found
      end subroutine assemble

      subroutine group_molecules(group_atoms, whole, molecule_atoms, n_total)
         !! Merge uncut molecules that touch, closest first, into groups within the bound.
         integer(default_int), intent(in) :: group_atoms
         logical, intent(in) :: whole(:)
         integer(default_int), intent(in) :: molecule_atoms(:)
         integer(default_int), intent(in) :: n_total

         integer(default_int), allocatable :: node_of(:), weight(:), rows(:), cols(:), part(:)
         real(dp), allocatable :: vals(:)
         type(csr_t) :: contacts
         type(error_t) :: local_err
         integer(default_int) :: m, k, n_nodes, n_edges, ma, mb, n_parts, v, n_short
         integer(default_int), allocatable :: short_part(:)

         allocate (node_of(graph%n_molecules))
         node_of = 0
         n_nodes = 0
         do m = 1, graph%n_molecules
            if (whole(m) .and. molecule_atoms(m) <= group_atoms) then
               n_nodes = n_nodes + 1
               node_of(m) = n_nodes
            end if
         end do
         if (n_nodes < 2) return
         allocate (weight(n_nodes))
         do m = 1, graph%n_molecules
            if (node_of(m) > 0) weight(node_of(m)) = molecule_atoms(m)
         end do

         allocate (rows(2*size(contact_i)), cols(2*size(contact_i)), vals(2*size(contact_i)))
         n_edges = 0
         do k = 1, int(size(contact_i), default_int)
            ma = node_of(graph%molecule(contact_i(k)))
            mb = node_of(graph%molecule(contact_j(k)))
            if (ma == 0 .or. mb == 0 .or. ma == mb) cycle
            ! A contact counts for more the closer it is.
            rows(n_edges + 1:n_edges + 2) = [ma, mb]
            cols(n_edges + 1:n_edges + 2) = [mb, ma]
            vals(n_edges + 1:n_edges + 2) = 1000.0_dp*(1.0_dp - contact_r(k)/options%contact_cutoff)
            n_edges = n_edges + 2
         end do
         call contacts%build_from_coo(n_nodes, n_nodes, rows(1:n_edges), cols(1:n_edges), vals(1:n_edges), local_err)
         ! Grouped two ways, and the better kept. Filled to the bound, a
         ! molecule whose neighbours are all taken is left by itself. Filled
         ! short of it, with such stragglers then let into a group beside
         ! them, there are fewer of those where a group holds many molecules,
         ! and more where it holds few, since every group gives up a place.
         ! Fewer molecules left alone wins, then fewer groups.
         call partition_greedy(contacts, weight, group_atoms, part, n_parts)
         call partition_greedy(contacts, weight, max(1_default_int, int(GROUP_FILL*real(group_atoms, dp), default_int)), &
                               short_part, n_short)
         call absorb_small(contacts, weight, group_atoms, short_part, n_short)
         if (n_alone(short_part, n_short) < n_alone(part, n_parts) .or. &
             (n_alone(short_part, n_short) == n_alone(part, n_parts) .and. n_short < n_parts)) then
            call move_alloc(short_part, part)
            n_parts = n_short
         end if

         ! Grouped molecules take labels past every existing one; the caller renumbers.
         do v = 1, graph%n_atoms
            m = graph%molecule(v)
            if (node_of(m) > 0) frag%fragment(v) = n_total + part(node_of(m))
         end do

      end subroutine group_molecules

   end subroutine fragment_structure

   pure function n_alone(labels, n_labels) result(n_single)
      !! Number of groups in `labels` that hold a single molecule.
      integer(default_int), intent(in) :: labels(:)
      integer(default_int), intent(in) :: n_labels
      integer(default_int) :: n_single
      integer(default_int), allocatable :: members(:)
      integer(default_int) :: q

      allocate (members(n_labels))
      members = 0
      do q = 1, int(size(labels), default_int)
         members(labels(q)) = members(labels(q)) + 1
      end do
      n_single = int(count(members == 1), default_int)
   end function n_alone

   subroutine build_unit_graph(graph, chem, unit_of, n_units, unit_graph, err)
      !! The graph whose nodes are uncuttable units and whose edges are the cuttable bonds.
      type(bond_graph_t), intent(in) :: graph
      type(chemistry_t), intent(in) :: chem
      integer(default_int), intent(in) :: unit_of(:)
      integer(default_int), intent(in) :: n_units
      type(csr_t), intent(out) :: unit_graph
         !! Symmetric; a value is the summed cost of the bonds between two units
      type(error_t), intent(inout) :: err

      integer(default_int), allocatable :: rows(:), cols(:)
      real(dp), allocatable :: vals(:)
      integer(default_int) :: b, n, ua, ub
      type(error_t) :: local

      n = 2*int(count(chem%bond_class /= BOND_FIXED), default_int)
      allocate (rows(n), cols(n), vals(n))
      n = 0
      do b = 1, graph%n_bonds
         if (chem%bond_class(b) == BOND_FIXED) cycle
         ua = unit_of(graph%bond(1, b))
         ub = unit_of(graph%bond(2, b))
         ! A cuttable bond inside one unit closes a ring of fixed bonds: cutting
         ! it separates nothing.
         if (ua == ub) cycle
         rows(n + 1:n + 2) = [ua, ub]
         cols(n + 1:n + 2) = [ub, ua]
         vals(n + 1:n + 2) = real(chem%bond_cost(b), dp)
         n = n + 2
      end do
      call unit_graph%build_from_coo(n_units, n_units, rows(1:n), cols(1:n), vals(1:n), local)
      if (local%has_error()) err = local
   end subroutine build_unit_graph

   subroutine merge_multiply_joined(graph, fragment, n_merged)
      !! Merge any two fragments joined by more than one cut bond.
      !!
      !! Such a pair is a ring cut in two places, which an adjusted frozen
      !! orbital cannot close: metalquicha refuses it by name.
      type(bond_graph_t), intent(in) :: graph
      integer(default_int), intent(inout) :: fragment(:)
         !! Fragment of each atom
      integer(default_int), intent(out) :: n_merged
         !! Number of merges made

      type(disjoint_set_t) :: joined
      integer(int64), allocatable :: key(:)
      integer(int_index), allocatable :: order(:)
      integer(default_int), allocatable :: cut(:)
      integer(default_int) :: b, k, n_cut, n_fragments, fa, fb, round_merges

      n_merged = 0
      n_fragments = maxval(fragment)
      allocate (cut(graph%n_bonds))
      do
         ! Each cut bond is keyed by the pair of fragments it joins; after
         ! sorting, a pair met twice shows as two equal keys side by side.
         n_cut = 0
         do b = 1, graph%n_bonds
            if (fragment(graph%bond(1, b)) == fragment(graph%bond(2, b))) cycle
            n_cut = n_cut + 1
            cut(n_cut) = b
         end do
         if (n_cut < 2) exit
         allocate (key(n_cut), order(n_cut))
         do k = 1, n_cut
            fa = fragment(graph%bond(1, cut(k)))
            fb = fragment(graph%bond(2, cut(k)))
            key(k) = int(min(fa, fb), int64)*int(n_fragments + 1, int64) + int(max(fa, fb), int64)
         end do
         call sort_index(key, order)
         call joined%init(n_fragments)
         round_merges = 0
         do k = 2, n_cut
            if (key(k) /= key(k - 1)) cycle
            fa = fragment(graph%bond(1, cut(order(k))))
            fb = fragment(graph%bond(2, cut(order(k))))
            if (joined%find(fa) == joined%find(fb)) cycle
            call joined%merge(fa, fb)
            round_merges = round_merges + 1
         end do
         deallocate (key, order)
         if (round_merges == 0) exit
         ! A merge can bring two other fragments to meet twice, hence the loop.
         do b = 1, graph%n_atoms
            fragment(b) = joined%find(fragment(b))
         end do
         n_merged = n_merged + round_merges
      end do
   end subroutine merge_multiply_joined

   pure function atoms_with_two_cuts(graph, fragment) result(n_atoms)
      !! Number of atoms with more than one bond leading out of their fragment.
      type(bond_graph_t), intent(in) :: graph
      integer(default_int), intent(in) :: fragment(:)
      integer(default_int) :: n_atoms
      integer(default_int) :: atom, p, n_cut

      n_atoms = 0
      do atom = 1, graph%n_atoms
         n_cut = 0
         do p = graph%adjacency%row_ptr(atom), graph%adjacency%row_ptr(atom + 1) - 1
            if (fragment(graph%adjacency%col_idx(p)) /= fragment(atom)) n_cut = n_cut + 1
         end do
         if (n_cut > 1) n_atoms = n_atoms + 1
      end do
   end function atoms_with_two_cuts

   subroutine limit_cuts_per_atom(graph, unit_of, max_atoms, fragment, n_left, n_changed)
      !! Move units between fragments until no atom carries more than one cut bond.
      !!
      !! An atom with two cut bonds is replaced by two caps, a fraction of a
      !! bond apart, in any fragment or union of fragments that holds both of
      !! its severed neighbours. A unit is moved only if that lowers the number
      !! of such atoms and the fragment left behind stays in one piece. The
      !! receiving fragment stays within the bound unless nothing else works.
      type(bond_graph_t), intent(in) :: graph
      integer(default_int), intent(in) :: unit_of(:)
         !! Uncuttable unit of each atom
      integer(default_int), intent(in) :: max_atoms
      integer(default_int), intent(inout) :: fragment(:)
         !! Fragment of each atom
      integer(default_int), intent(out) :: n_left
         !! Atoms still carrying more than one cut bond when no move helps
      integer(default_int), intent(out) :: n_changed
         !! Atoms that ended in a different fragment

      integer(default_int), parameter :: MAX_PASSES = 50
      integer(default_int), parameter :: TABU_PASSES = 5
      integer(default_int), allocatable :: size_of(:), start(:), members(:), fill(:)
      integer(default_int), allocatable :: last_moved(:), best_fragment(:), original(:)
      integer(default_int) :: pass, x, n_units, n_moved, u, stage, bound, clock, best_total

      n_units = maxval(unit_of)
      allocate (start(n_units + 1), members(graph%n_atoms))
      start = 0
      do x = 1, graph%n_atoms
         start(unit_of(x) + 1) = start(unit_of(x) + 1) + 1
      end do
      start(1) = 1
      do u = 1, n_units
         start(u + 1) = start(u) + start(u + 1)
      end do
      fill = start(1:n_units)
      do x = 1, graph%n_atoms
         members(fill(unit_of(x))) = x
         fill(unit_of(x)) = fill(unit_of(x)) + 1
      end do

      allocate (size_of(maxval(fragment)))
      size_of = 0
      do x = 1, graph%n_atoms
         size_of(fragment(x)) = size_of(fragment(x)) + 1
      end do

      allocate (last_moved(n_units))
      last_moved = -TABU_PASSES
      clock = 0

      ! Three stages. Moves that help, within the bound. Then moves that help,
      ! letting a fragment outgrow the bound: colliding caps break the
      ! calculation, a few atoms too many only slow it. Then moves that merely
      ! shift the problem to a neighbour, from where it can often be resolved;
      ! a unit just moved is held still for a while so these cannot cycle, and
      ! the best arrangement seen is the one kept.
      original = fragment
      best_fragment = fragment
      best_total = total_excess()
      do stage = 1, 3
         bound = merge(max_atoms, huge(max_atoms) - graph%n_atoms, stage == 1)
         do pass = 1, MAX_PASSES
            clock = clock + 1
            n_moved = 0
            do x = 1, graph%n_atoms
               if (excess(x) == 0) cycle
               call improve(x, merge(0, 1, stage == 3))
            end do
            if (total_excess() < best_total) then
               best_total = total_excess()
               best_fragment = fragment
            end if
            if (n_moved == 0 .or. best_total == 0) exit
         end do
         if (best_total == 0) exit
      end do
      fragment = best_fragment
      n_left = 0
      do x = 1, graph%n_atoms
         if (excess(x) > 0) n_left = n_left + 1
      end do
      n_changed = int(count(fragment /= original), default_int)

   contains

      function total_excess() result(total)
         !! Cut bonds beyond one per atom, summed over every atom.
         integer(default_int) :: total
         integer(default_int) :: atom

         total = 0
         do atom = 1, graph%n_atoms
            total = total + excess(atom)
         end do
      end function total_excess

      subroutine improve(x, least_gain)
         !! Make the best allowed move around atom `x`, if one gains at least `least_gain`.
         integer(default_int), intent(in) :: x, least_gain
         integer(default_int) :: y, p, best_unit, best_to, best_gain, gain, trial, candidate, destination

         best_gain = least_gain - 1
         best_unit = 0
         best_to = 0
         do p = graph%adjacency%row_ptr(x), graph%adjacency%row_ptr(x + 1) - 1
            y = graph%adjacency%col_idx(p)
            if (fragment(y) == fragment(x)) cycle
            do trial = 1, 2
               ! Either the severed neighbour's unit comes over, or this atom's unit goes to it.
               candidate = merge(unit_of(y), unit_of(x), trial == 1)
               destination = merge(fragment(x), fragment(y), trial == 1)
               if (clock - last_moved(candidate) < TABU_PASSES) cycle
               if (.not. may_move(candidate, destination)) cycle
               gain = gain_of_move(candidate, destination)
               if (gain > best_gain) then
                  best_gain = gain
                  best_unit = candidate
                  best_to = destination
               end if
            end do
         end do
         if (best_unit == 0) return
         call move_unit(best_unit, best_to)
         last_moved(best_unit) = clock
         n_moved = n_moved + 1
      end subroutine improve

      pure function excess(atom) result(n)
         !! Cut bonds at `atom` beyond the one allowed.
         integer(default_int), intent(in) :: atom
         integer(default_int) :: n
         integer(default_int) :: r

         n = -1
         do r = graph%adjacency%row_ptr(atom), graph%adjacency%row_ptr(atom + 1) - 1
            if (fragment(graph%adjacency%col_idx(r)) /= fragment(atom)) n = n + 1
         end do
         n = max(n, 0_default_int)
      end function excess

      function local_excess(moved) result(total)
         !! Summed excess over the atoms of unit `moved` and their neighbours.
         integer(default_int), intent(in) :: moved
         integer(default_int) :: total
         integer(default_int) :: k, r, atom, other

         total = 0
         do k = start(moved), start(moved + 1) - 1
            atom = members(k)
            total = total + excess(atom)
            do r = graph%adjacency%row_ptr(atom), graph%adjacency%row_ptr(atom + 1) - 1
               other = graph%adjacency%col_idx(r)
               ! A neighbour inside the unit is counted in its own turn.
               if (unit_of(other) /= moved) total = total + excess(other)
            end do
         end do
      end function local_excess

      function may_move(moved, destination) result(ok)
         !! Whether unit `moved` fits in `destination` and leaves its own fragment in one piece.
         integer(default_int), intent(in) :: moved, destination
         logical :: ok

         ok = size_of(destination) + start(moved + 1) - start(moved) <= bound
         if (ok) ok = stays_connected(moved, fragment(members(start(moved))))
      end function may_move

      function gain_of_move(moved, destination) result(gained)
         !! How far moving unit `moved` to `destination` lowers the excess; negative if it raises it.
         integer(default_int), intent(in) :: moved, destination
         integer(default_int) :: gained
         integer(default_int) :: source, before

         source = fragment(members(start(moved)))
         before = local_excess(moved)
         call move_unit(moved, destination)
         gained = before - local_excess(moved)
         call move_unit(moved, source)
      end function gain_of_move

      subroutine move_unit(moved, destination)
         !! Put every atom of unit `moved` in fragment `destination`.
         integer(default_int), intent(in) :: moved, destination
         integer(default_int) :: k, source

         source = fragment(members(start(moved)))
         do k = start(moved), start(moved + 1) - 1
            fragment(members(k)) = destination
         end do
         size_of(source) = size_of(source) - (start(moved + 1) - start(moved))
         size_of(destination) = size_of(destination) + (start(moved + 1) - start(moved))
      end subroutine move_unit

      function stays_connected(moved, home) result(connected)
         !! Whether what is left of fragment `home` without unit `moved` is in one piece; nothing left counts.
         integer(default_int), intent(in) :: moved, home
         logical :: connected
         integer(default_int), allocatable :: queue(:)
         logical, allocatable :: seen(:)
         integer(default_int) :: head, tail, a, b, r, n_rest, k

         n_rest = size_of(home) - (start(moved + 1) - start(moved))
         ! A fragment the unit was all of simply ceases to exist.
         connected = n_rest < 1
         if (connected) return
         allocate (queue(n_rest), seen(graph%n_atoms))
         seen = .false.
         tail = 0
         ! Any atom of the fragment next to the unit is a place to start from.
         seed: do k = start(moved), start(moved + 1) - 1
            do r = graph%adjacency%row_ptr(members(k)), graph%adjacency%row_ptr(members(k) + 1) - 1
               b = graph%adjacency%col_idx(r)
               if (fragment(b) == home .and. unit_of(b) /= moved) then
                  tail = 1
                  queue(1) = b
                  seen(b) = .true.
                  exit seed
               end if
            end do
         end do seed
         head = 1
         do while (head <= tail)
            a = queue(head)
            do r = graph%adjacency%row_ptr(a), graph%adjacency%row_ptr(a + 1) - 1
               b = graph%adjacency%col_idx(r)
               if (seen(b) .or. fragment(b) /= home .or. unit_of(b) == moved) cycle
               seen(b) = .true.
               tail = tail + 1
               queue(tail) = b
            end do
            head = head + 1
         end do
         connected = tail == n_rest
      end function stays_connected

   end subroutine limit_cuts_per_atom

   pure subroutine renumber(label, n_labels)
      !! Renumber labels densely, in the order of each label's lowest atom.
      integer(default_int), intent(inout) :: label(:)
      integer(default_int), intent(out) :: n_labels
      integer(default_int), allocatable :: new_label(:)
      integer(default_int) :: i

      allocate (new_label(maxval(label)))
      new_label = 0
      n_labels = 0
      do i = 1, int(size(label), default_int)
         if (new_label(label(i)) == 0) then
            n_labels = n_labels + 1
            new_label(label(i)) = n_labels
         end if
         label(i) = new_label(label(i))
      end do
   end subroutine renumber

   subroutine finish(structure, graph, chem, options, frag, err)
      !! Count the cuts, and give every fragment a size, a charge and a multiplicity.
      type(structure_t), intent(in) :: structure
      type(bond_graph_t), intent(in) :: graph
      type(chemistry_t), intent(in) :: chem
      type(options_t), intent(in) :: options
      type(fragmentation_t), intent(inout) :: frag
      type(error_t), intent(inout) :: err

      integer(default_int), allocatable :: electrons(:), cuts(:)
      logical, allocatable :: unknown(:), stated(:), is_group(:), charge_given(:)
      integer(default_int), allocatable :: first_molecule(:)
      integer(default_int) :: i, b, f, k, n_cut, n_unknown, known_sum, bond_kind

      allocate (frag%n_atoms(frag%n_fragments), frag%charge(frag%n_fragments))
      allocate (frag%multiplicity(frag%n_fragments), electrons(frag%n_fragments))
      allocate (unknown(frag%n_fragments))
      frag%n_atoms = 0
      frag%charge = 0
      electrons = 0
      unknown = .false.
      do i = 1, graph%n_atoms
         f = frag%fragment(i)
         frag%n_atoms(f) = frag%n_atoms(f) + 1
         frag%charge(f) = frag%charge(f) + chem%formal_charge(i)
         electrons(f) = electrons(f) + structure%z(i)
         if (.not. chem%octet_applies(i)) unknown(f) = .true.
      end do

      allocate (cuts(graph%n_bonds))
      n_cut = 0
      frag%cuts_by_class = 0
      frag%cut_cost = 0
      do b = 1, graph%n_bonds
         if (frag%fragment(graph%bond(1, b)) == frag%fragment(graph%bond(2, b))) cycle
         n_cut = n_cut + 1
         cuts(n_cut) = b
         bond_kind = chem%bond_class(b)
         frag%cuts_by_class(bond_kind) = frag%cuts_by_class(bond_kind) + 1
         frag%cut_cost = frag%cut_cost + chem%bond_cost(b)
         ! Each end of a cut bond is closed with a hydrogen, one electron more.
         electrons(frag%fragment(graph%bond(1, b))) = electrons(frag%fragment(graph%bond(1, b))) + 1
         electrons(frag%fragment(graph%bond(2, b))) = electrons(frag%fragment(graph%bond(2, b))) + 1
      end do
      frag%cut_bonds = cuts(1:n_cut)

      ! The detached end of a cut is its four-coordinate atom, and where both
      ! are, the lower-numbered one: metalquicha's own default, written out so
      ! that the two programs cannot disagree about a neighbour.
      if (options%frozen_orbitals) then
         allocate (frag%detached_atoms(n_cut))
         do k = 1, n_cut
            i = graph%bond(1, cuts(k))
            f = graph%bond(2, cuts(k))
            frag%detached_atoms(k) = merge(f, i, graph%degree(f) == 4 .and. graph%degree(i) /= 4)
         end do
      end if

      ! A fragment of several whole molecules is a group, and answers to the
      ! group bound; any other answers to the size bound. Where a
      ! fragment count was asked for, the bound was the search's own and nobody's limit.
      frag%n_oversized = 0
      if (frag%max_atoms_used > 0 .and. frag%n_wanted == 0) then
         allocate (first_molecule(frag%n_fragments), is_group(frag%n_fragments))
         first_molecule = 0
         is_group = .false.
         do i = 1, graph%n_atoms
            f = frag%fragment(i)
            if (first_molecule(f) == 0) first_molecule(f) = graph%molecule(i)
            if (graph%molecule(i) /= first_molecule(f)) is_group(f) = .true.
         end do
         do f = 1, frag%n_fragments
            if (frag%n_atoms(f) > merge(max(frag%group_atoms_used, frag%max_atoms_used), frag%max_atoms_used, &
                                        is_group(f))) frag%n_oversized = frag%n_oversized + 1
         end do
      end if

      ! A charge the user states settles its fragment, whatever the count said.
      allocate (charge_given(frag%n_fragments))
      charge_given = .false.
      if (allocated(options%charge_atoms)) then
         do k = 1, int(size(options%charge_atoms), default_int)
            if (options%charge_atoms(k) < 1 .or. options%charge_atoms(k) > graph%n_atoms) then
               call err%set(ERROR_VALIDATION, "a stated fragment charge names atom "// &
                            to_string(options%charge_atoms(k) - 1)//", which does not exist")
               return
            end if
            f = frag%fragment(options%charge_atoms(k))
            if (charge_given(f) .and. frag%charge(f) /= options%charge_values(k)) then
               call err%set(ERROR_VALIDATION, "fragment "//to_string(f - 1)//" is given two charges, "// &
                            to_string(frag%charge(f))//" and "//to_string(options%charge_values(k))// &
                            "; a stated charge is that of the whole fragment holding the atom named")
               return
            end if
            frag%charge(f) = options%charge_values(k)
            charge_given(f) = .true.
            unknown(f) = .false.
         end do
      end if

      ! Where the octet count does not apply, one fragment can take whatever
      ! charge the rest leave over; with more than one there is no telling how
      ! to share it.
      n_unknown = int(count(unknown), default_int)
      known_sum = sum(frag%charge, mask=.not. unknown)
      if (n_unknown > 1) then
         call err%set(ERROR_VALIDATION, to_string(n_unknown)//" fragments hold a transition metal or a "// &
                      "multi-centre bond, so their charges cannot be told from the geometry and are not "// &
                      "guessed; state all but one with --fragment-charge (first atoms: "//first_atoms()//")")
         return
      end if
      if (n_unknown == 1) then
         f = findloc(unknown, .true., dim=1)
         ! Taken by difference, this fragment absorbs any error in the others
         ! and in the total. A total that was never stated is not a basis for it.
         if (.not. options%charge_stated) then
            call err%set(ERROR_VALIDATION, "the charge of fragment "//to_string(f - 1)//" (first atom "// &
                         to_string(findloc(frag%fragment, f, dim=1) - 1)//") cannot be told from the geometry; "// &
                         "state the system charge with --charge, the others add up to "//to_string(known_sum)// &
                         ", or state this one with --fragment-charge")
            return
         end if
         frag%charge(f) = options%total_charge - known_sum
         frag%charge_by_difference = f
         frag%charge_of_the_rest = known_sum
      else if (known_sum /= options%total_charge) then
         call err%set(ERROR_VALIDATION, "the formal charges found add up to "//to_string(known_sum)// &
                      " but the system charge is "//to_string(options%total_charge)// &
                      "; one of the two is wrong. Run with -v to see which atoms were given a charge")
         return
      end if

      if (options%frozen_orbitals .and. frag%n_fragments < 2) then
         call err%set(ERROR_VALIDATION, "the structure ends as one fragment, and a fragment molecular orbital "// &
                      "expansion needs two; lower the size bound or run it unfragmented")
         return
      end if
      if (frag%n_shared_caps > 0) then
         call err%set(ERROR_VALIDATION, to_string(frag%n_shared_caps)//" atoms are left with more than one cut "// &
                      "bond, whose caps would coincide; raise the size bound")
         return
      end if

      allocate (stated(frag%n_fragments))
      stated = .false.
      frag%multiplicity = 1
      if (allocated(options%multiplicity_atoms)) then
         do k = 1, int(size(options%multiplicity_atoms), default_int)
            if (options%multiplicity_atoms(k) < 1 .or. options%multiplicity_atoms(k) > graph%n_atoms) then
               call err%set(ERROR_VALIDATION, "a stated multiplicity names atom "// &
                            to_string(options%multiplicity_atoms(k) - 1)//", which does not exist")
               return
            end if
            f = frag%fragment(options%multiplicity_atoms(k))
            if (options%multiplicity_values(k) < 1 .or. &
                options%multiplicity_values(k) - 1 > electrons(f) - frag%charge(f) .or. &
                mod(electrons(f) - frag%charge(f) + options%multiplicity_values(k), 2) == 0) then
               call err%set(ERROR_VALIDATION, "multiplicity "//to_string(options%multiplicity_values(k))// &
                            " is impossible for fragment "//to_string(f - 1)//" with "// &
                            to_string(electrons(f) - frag%charge(f))//" electrons")
               return
            end if
            frag%multiplicity(f) = options%multiplicity_values(k)
            stated(f) = .true.
         end do
      end if

      frag%n_assumed_singlet = 0
      do f = 1, frag%n_fragments
         if (stated(f)) cycle
         if (mod(electrons(f) - frag%charge(f), 2) == 0) then
            ! An even count says nothing about the spin of a metal centre or of O2.
            if (maybe_open(f)) frag%n_assumed_singlet = frag%n_assumed_singlet + 1
            cycle
         end if
         if (.not. options%allow_open_shell) then
            call err%set(ERROR_VALIDATION, "fragment "//to_string(f - 1)//" has an odd number of electrons "// &
                         "at charge "//to_string(frag%charge(f))//"; pass --allow-open-shell to make it a doublet, "// &
                         "or --fragment-charge "//to_string(findloc(frag%fragment, f, dim=1) - 1)// &
                         ":<charge> if that charge is wrong")
            return
         end if
         frag%multiplicity(f) = 2
      end do

   contains

      function maybe_open(g) result(open_shell)
         !! Whether fragment `g` holds a transition metal or is an O2 molecule.
         integer(default_int), intent(in) :: g
         logical :: open_shell
         integer(default_int) :: atom, n_oxygen

         open_shell = .false.
         n_oxygen = 0
         do atom = 1, graph%n_atoms
            if (frag%fragment(atom) /= g) cycle
            if (is_metal(structure%z(atom)) .and. .not. is_ionic_metal(structure%z(atom))) open_shell = .true.
            if (structure%z(atom) == 8) n_oxygen = n_oxygen + 1
         end do
         if (frag%n_atoms(g) == 2 .and. n_oxygen == 2) open_shell = .true.
      end function maybe_open

      function first_atoms() result(list)
         !! The lowest atom, 0-based, of each fragment whose charge is unknown.
         character(len=:), allocatable :: list
         integer(default_int) :: g

         list = ""
         do g = 1, frag%n_fragments
            if (.not. unknown(g)) cycle
            if (len(list) > 0) list = list//", "
            list = list//to_string(findloc(frag%fragment, g, dim=1) - 1)
         end do
      end function first_atoms

   end subroutine finish

end module frg_fragmenter
