!! The covalent bond graph, formal charges, and which bonds may be cut.
module frg_bonding
   !! Everything the fragmenter decides from the geometry alone.
   !!
   !! Bonds come from covalent radii. Formal charges come from an octet count
   !! over a Lewis structure found by matching. A bond may be cut only when it
   !! belongs to a named class; every other bond is fixed.
   use pic_types, only: dp, default_int
   use pic_error, only: error_t, ERROR_VALIDATION
   use pic_strings, only: to_string
   use pic_csr, only: csr_t
   use pic_graph, only: connected_components
   use frg_elements, only: covalent_radius, valence_electrons, is_metal, is_ionic_metal
   use frg_structure, only: structure_t
   use frg_spatial, only: neighbour_pairs
   implicit none
   private

   public :: bond_graph_t, chemistry_t
   public :: build_bond_graph, assign_chemistry, bond_class_name, ring_bonds
   public :: BOND_FIXED, BOND_CC_SP3, BOND_CC_SP3_SP2, BOND_SI_O, BOND_SI_C, BOND_SI_SI, BOND_C_HETERO
   public :: BOND_BACKBONE
   public :: N_BOND_CLASSES

   integer(default_int), parameter :: BOND_FIXED = 0
      !! Never cut
   integer(default_int), parameter :: BOND_CC_SP3 = 1
      !! Between two four-coordinate carbons
   integer(default_int), parameter :: BOND_CC_SP3_SP2 = 2
      !! Between a four-coordinate carbon and an unsaturated one
   integer(default_int), parameter :: BOND_SI_O = 3
      !! Between four-coordinate silicon and two-coordinate oxygen
   integer(default_int), parameter :: BOND_SI_C = 4
      !! Between four-coordinate silicon and four-coordinate carbon
   integer(default_int), parameter :: BOND_SI_SI = 5
      !! Between two four-coordinate silicons
   integer(default_int), parameter :: BOND_C_HETERO = 6
      !! Between a four-coordinate carbon and a saturated N, O or S; cut only on request
   integer(default_int), parameter :: BOND_BACKBONE = 7
      !! Between the alpha carbon of a peptide and its amide carbon
   integer(default_int), parameter :: N_BOND_CLASSES = 7
      !! Number of cuttable classes

   ! Cost of cutting one bond of each class, in thousandths. Integers so that
   ! two partitions compare exactly and the choice between them cannot turn on
   ! rounding.
   integer(default_int), parameter :: CLASS_COST(N_BOND_CLASSES) = &
                                      [1000, 1500, 2000, 1500, 1000, 3000, 500]

   real(dp), parameter :: ANGLE_SCALE = 1.15_dp
      !! Two atoms with a common neighbour are bonded only within this multiple of their summed radii
   real(dp), parameter :: LINEAR_COSINE = -0.866_dp
      !! Cosine of 150 degrees: a two-coordinate atom opened wider than that is taken as linear
   real(dp), parameter :: MIN_SEPARATION = 0.1_dp
      !! Two atoms closer than this, in Angstrom, are a mistake in the geometry
   integer(default_int), parameter :: SMALL_RING = 8
      !! A carbon-carbon bond in a ring of at most this many atoms is fixed
   integer(default_int), parameter :: MAX_PI_PER_BOND = 2
      !! A bond carries at most a triple

   type :: bond_graph_t
      !! Covalent bonds of a structure.
      integer(default_int) :: n_atoms = 0
         !! Number of atoms
      integer(default_int) :: n_bonds = 0
         !! Number of bonds
      integer(default_int), allocatable :: bond(:, :)
         !! Atoms of each bond, shape `(2, n_bonds)`, lower index first, 1-based
      real(dp), allocatable :: length(:)
         !! Length of each bond in Angstrom
      type(csr_t) :: adjacency
         !! Symmetric atom adjacency; the stored value is the bond's index
      integer(default_int), allocatable :: degree(:)
         !! Number of bonded neighbours of each atom
      integer(default_int) :: n_molecules = 0
         !! Number of connected components
      integer(default_int), allocatable :: molecule(:)
         !! Molecule of each atom, numbered by each molecule's lowest atom
   end type bond_graph_t

   type :: chemistry_t
      !! What the rules concluded about each atom and bond.
      integer(default_int), allocatable :: n_pi(:)
         !! Pi bonds at each atom in the Lewis structure found
      integer(default_int), allocatable :: formal_charge(:)
         !! Formal charge of each atom; zero where `octet_applies` is false
      logical, allocatable :: octet_applies(:)
         !! Whether the octet count means anything for each atom: false for a
         !! transition metal, a multi-centre bond, a lone hydrogen, a two- or
         !! three-coordinate carbon left short of a pi partner, and a halogen
         !! or noble gas with several neighbours that are not all oxygens
      integer(default_int), allocatable :: bond_class(:)
         !! Class of each bond, `BOND_FIXED` or one of the cuttable classes
      integer(default_int), allocatable :: bond_cost(:)
         !! Cost of cutting each bond in thousandths; zero for a fixed bond
   end type chemistry_t

contains

   pure function bond_class_name(bond_kind) result(name)
      !! Human-readable name of a bond class.
      integer(default_int), intent(in) :: bond_kind
      character(len=:), allocatable :: name

      select case (bond_kind)
      case (BOND_CC_SP3)
         name = "C(sp3)-C(sp3)"
      case (BOND_CC_SP3_SP2)
         name = "C(sp3)-C(unsaturated)"
      case (BOND_SI_O)
         name = "Si-O"
      case (BOND_SI_C)
         name = "Si-C(sp3)"
      case (BOND_SI_SI)
         name = "Si-Si"
      case (BOND_C_HETERO)
         name = "C(sp3)-N/O/S"
      case (BOND_BACKBONE)
         name = "peptide C(alpha)-C(=O)"
      case default
         name = "fixed"
      end select
   end function bond_class_name

   subroutine build_bond_graph(structure, bond_scale, graph, err)
      !! Bond two atoms closer than `bond_scale` times the sum of their covalent radii.
      !!
      !! Two metals are bonded only inside the plain sum of their radii, and an
      !! alkali or alkaline-earth atom is never bonded: it is a bare ion.
      type(structure_t), intent(in) :: structure
      real(dp), intent(in) :: bond_scale
         !! Tolerance on the sum of the covalent radii, dimensionless
      type(bond_graph_t), intent(out) :: graph
      type(error_t), intent(inout) :: err

      integer(default_int), allocatable :: pair_i(:), pair_j(:), rows(:), cols(:)
      real(dp), allocatable :: distance(:), vals(:)
      logical, allocatable :: keep(:)
      integer(default_int) :: n, k, b, zi, zj
      real(dp) :: max_radius, limit
      type(error_t) :: local

      n = structure%n_atoms
      graph%n_atoms = n
      max_radius = 0.0_dp
      do k = 1, n
         max_radius = max(max_radius, covalent_radius(structure%z(k)))
      end do

      call neighbour_pairs(structure%xyz, 2.0_dp*bond_scale*max_radius, pair_i, pair_j, distance)
      if (size(distance) > 0) then
         k = int(minloc(distance, dim=1), default_int)
         if (distance(k) < MIN_SEPARATION) then
            call err%set(ERROR_VALIDATION, "atoms "//to_string(pair_i(k) - 1)//" and "//to_string(pair_j(k) - 1)// &
                         " are at the same place")
            return
         end if
      end if
      allocate (keep(size(pair_i)))
      do k = 1, int(size(pair_i), default_int)
         zi = structure%z(pair_i(k))
         zj = structure%z(pair_j(k))
         limit = covalent_radius(zi) + covalent_radius(zj)
         if (.not. (is_metal(zi) .and. is_metal(zj))) limit = bond_scale*limit
         keep(k) = distance(k) < limit .and. .not. (is_ionic_metal(zi) .or. is_ionic_metal(zj))
      end do
      call drop_long_bonds_across_an_angle(structure, pair_i, pair_j, distance, keep)

      graph%n_bonds = int(count(keep), default_int)
      allocate (graph%bond(2, graph%n_bonds), graph%length(graph%n_bonds), graph%degree(n))
      allocate (rows(2*graph%n_bonds), cols(2*graph%n_bonds), vals(2*graph%n_bonds))
      graph%degree = 0
      b = 0
      do k = 1, int(size(pair_i), default_int)
         if (.not. keep(k)) cycle
         b = b + 1
         graph%bond(:, b) = [pair_i(k), pair_j(k)]
         graph%length(b) = distance(k)
         graph%degree(pair_i(k)) = graph%degree(pair_i(k)) + 1
         graph%degree(pair_j(k)) = graph%degree(pair_j(k)) + 1
         rows(2*b - 1) = pair_i(k)
         cols(2*b - 1) = pair_j(k)
         rows(2*b) = pair_j(k)
         cols(2*b) = pair_i(k)
         vals(2*b - 1:2*b) = real(b, dp)
      end do

      call graph%adjacency%build_from_coo(n, n, rows, cols, vals, local)
      if (.not. local%has_error()) then
         call connected_components(graph%adjacency, graph%molecule, graph%n_molecules, local)
      end if
      if (local%has_error()) err = local
   end subroutine build_bond_graph

   function ring_bonds(graph) result(in_ring)
      !! For each bond, whether its two atoms are also joined by another path.
      !!
      !! A bond that is not in a ring is a bridge: removing it splits its
      !! molecule in two. Found in one depth-first pass, without recursion so
      !! that a long chain cannot exhaust the stack.
      type(bond_graph_t), intent(in) :: graph
      logical, allocatable :: in_ring(:)

      integer(default_int), allocatable :: found(:), low(:), stack(:), via(:), next(:)
      integer(default_int) :: root, top, clock, u, v, p, b

      allocate (in_ring(graph%n_bonds), found(graph%n_atoms), low(graph%n_atoms))
      allocate (stack(graph%n_atoms), via(graph%n_atoms), next(graph%n_atoms))
      in_ring = .true.
      found = 0
      clock = 0
      do root = 1, graph%n_atoms
         if (found(root) /= 0) cycle
         top = 1
         stack(1) = root
         via(root) = 0
         next(root) = graph%adjacency%row_ptr(root)
         clock = clock + 1
         found(root) = clock
         low(root) = clock
         do while (top > 0)
            u = stack(top)
            p = next(u)
            if (p < graph%adjacency%row_ptr(u + 1)) then
               next(u) = p + 1
               v = graph%adjacency%col_idx(p)
               b = nint(graph%adjacency%values(p), default_int)
               ! Not back along the bond this atom was reached by.
               if (b == via(u)) cycle
               if (found(v) /= 0) then
                  low(u) = min(low(u), found(v))
               else
                  clock = clock + 1
                  found(v) = clock
                  low(v) = clock
                  via(v) = b
                  next(v) = graph%adjacency%row_ptr(v)
                  top = top + 1
                  stack(top) = v
               end if
            else
               ! Done with u: nothing below it reaches above it, so the bond
               ! it was reached by is a bridge.
               top = top - 1
               if (via(u) == 0) cycle
               if (low(u) > found(stack(top))) in_ring(via(u)) = .false.
               low(stack(top)) = min(low(stack(top)), low(u))
            end if
         end do
      end do
   end function ring_bonds

   subroutine drop_long_bonds_across_an_angle(structure, pair_i, pair_j, distance, keep)
      !! Unmark a stretched bond between two atoms that share a bonded neighbour.
      !!
      !! Two atoms bonded to a third can come within the bonding distance of
      !! each other without being bonded: the bridgeheads of
      !! bicyclo[1.1.1]pentane, the phosphorus atoms of a pyrophosphate. A
      !! real three-membered ring has bonds near the sum of the radii, so only
      !! a pair beyond `ANGLE_SCALE` times that sum is dropped.
      type(structure_t), intent(in) :: structure
      integer(default_int), intent(in) :: pair_i(:), pair_j(:)
      real(dp), intent(in) :: distance(:)
      logical, intent(inout) :: keep(:)

      integer(default_int), allocatable :: start(:), neighbour(:), fill(:)
      logical, allocatable :: drop(:)
      integer(default_int) :: n, k, p, q, i, j

      n = structure%n_atoms
      allocate (start(n + 1), drop(size(keep)))
      start = 0
      do k = 1, int(size(keep), default_int)
         if (.not. keep(k)) cycle
         start(pair_i(k) + 1) = start(pair_i(k) + 1) + 1
         start(pair_j(k) + 1) = start(pair_j(k) + 1) + 1
      end do
      start(1) = 1
      do i = 1, n
         start(i + 1) = start(i) + start(i + 1)
      end do
      allocate (neighbour(start(n + 1) - 1))
      fill = start(1:n)
      do k = 1, int(size(keep), default_int)
         if (.not. keep(k)) cycle
         neighbour(fill(pair_i(k))) = pair_j(k)
         fill(pair_i(k)) = fill(pair_i(k)) + 1
         neighbour(fill(pair_j(k))) = pair_i(k)
         fill(pair_j(k)) = fill(pair_j(k)) + 1
      end do

      ! Decided for every pair against the same bonds, then applied at once,
      ! so the outcome does not depend on the order of the pairs.
      drop = .false.
      do k = 1, int(size(keep), default_int)
         if (.not. keep(k)) cycle
         i = pair_i(k)
         j = pair_j(k)
         if (distance(k) <= ANGLE_SCALE*(covalent_radius(structure%z(i)) + covalent_radius(structure%z(j)))) cycle
         do p = start(i), start(i + 1) - 1
            do q = start(j), start(j + 1) - 1
               if (neighbour(p) == neighbour(q)) drop(k) = .true.
            end do
         end do
      end do
      keep = keep .and. .not. drop
   end subroutine drop_long_bonds_across_an_angle

   subroutine assign_chemistry(structure, graph, allow_polar_cuts, chem, frozen_orbitals)
      !! Find a Lewis structure, the formal charges it implies, and the cuttable bonds.
      type(structure_t), intent(in) :: structure
      type(bond_graph_t), intent(in) :: graph
      logical, intent(in) :: allow_polar_cuts
         !! Whether a bond of class `BOND_C_HETERO` may be cut
      type(chemistry_t), intent(out) :: chem
      logical, intent(in), optional :: frozen_orbitals
         !! Keep only the cuts an adjusted frozen orbital can close: an sp3 carbon to detach, and no ring bond

      integer(default_int), allocatable :: deficiency(:), capacity(:)
      logical, allocatable :: in_ring(:)
      logical :: only_frozen
      integer(default_int) :: n, i, b, z, nb, need, bond_kind

      n = graph%n_atoms
      allocate (deficiency(n), capacity(n))
      do i = 1, n
         call pi_capacity(structure%z(i), graph%degree(i), is_linear(i), deficiency(i), capacity(i))
      end do
      call match_pi_bonds(graph, structure%z, deficiency, capacity, chem%n_pi)

      allocate (chem%formal_charge(n), chem%octet_applies(n))
      chem%octet_applies = .true.
      do i = 1, n
         z = structure%z(i)
         nb = graph%degree(i)
         if (is_ionic_metal(z)) then
            chem%formal_charge(i) = merge(1, 2, any(z == [3, 11, 19, 37, 55]))
         else if (is_metal(z) .or. (z == 1 .and. nb /= 1) .or. (z >= 5 .and. z <= 9 .and. nb > 4) &
                  .or. short_carbon(i) .or. beyond_octet(i)) then
            ! A count of electron pairs has no answer here: a multi-centre bond
            ! (a bridging hydrogen, a five-coordinate carbon); a lone hydrogen;
            ! a two- or three-coordinate carbon short of a pi partner, which is
            ! a cation, an anion or a radical alike; a halogen or noble gas
            ! with several neighbours that are not all oxygens; sulfur with
            ! three oxygens and nothing else, which is SO3 and sulfite alike.
            chem%formal_charge(i) = 0
            chem%octet_applies(i) = .false.
         else
            ! Electrons the atom wants around it: a duet for H and He, a sextet
            ! for three-coordinate B and Al, otherwise an octet or, past four
            ! neighbours, a pair per bond.
            if (z <= 2) then
               need = 2
            else if ((z == 5 .or. z == 13) .and. nb <= 3) then
               need = 6
            else
               need = max(8, 2*nb)
            end if
            chem%formal_charge(i) = valence_electrons(z) - need + nb + chem%n_pi(i)
         end if
      end do

      only_frozen = .false.
      if (present(frozen_orbitals)) only_frozen = frozen_orbitals
      if (only_frozen) in_ring = ring_bonds(graph)
      allocate (chem%bond_class(graph%n_bonds), chem%bond_cost(graph%n_bonds))
      do b = 1, graph%n_bonds
         bond_kind = classify_bond(structure, graph, chem%n_pi, deficiency, b)
         if (bond_kind == BOND_C_HETERO .and. .not. allow_polar_cuts) bond_kind = BOND_FIXED
         if (only_frozen) then
            ! A frozen orbital needs an sp3 carbon to detach, and metalquicha
            ! refuses a cut on any bond whose atoms are joined another way.
            if (.not. any(bond_kind == [BOND_CC_SP3, BOND_CC_SP3_SP2, BOND_BACKBONE])) bond_kind = BOND_FIXED
            if (in_ring(b)) bond_kind = BOND_FIXED
         end if
         chem%bond_class(b) = bond_kind
         chem%bond_cost(b) = 0
         if (bond_kind /= BOND_FIXED) chem%bond_cost(b) = CLASS_COST(bond_kind)
      end do

   contains

      pure function is_linear(atom) result(linear)
         !! Whether `atom` has exactly two neighbours and they lie on a line through it.
         integer(default_int), intent(in) :: atom
         logical :: linear
         integer(default_int) :: first
         real(dp) :: u(3), v(3)

         linear = graph%degree(atom) == 2
         if (.not. linear) return
         first = graph%adjacency%row_ptr(atom)
         u = structure%xyz(:, graph%adjacency%col_idx(first)) - structure%xyz(:, atom)
         v = structure%xyz(:, graph%adjacency%col_idx(first + 1)) - structure%xyz(:, atom)
         linear = dot_product(u, v) < LINEAR_COSINE*norm2(u)*norm2(v)
      end function is_linear

      pure function short_carbon(atom) result(unknown)
         !! Whether `atom` is a carbon left short of a pi partner whose charge the count cannot tell.
         !!
         !! A terminal carbon short of one is read as carrying a lone pair,
         !! which is right for cyanide, an isocyanide and carbon monoxide. So
         !! is a three-coordinate carbon beside a four-coordinate nitrogen or
         !! phosphorus, or a sulfur with three or four neighbours: an ylide. Any other is a
         !! cation, an anion or a radical.
         integer(default_int), intent(in) :: atom
         logical :: unknown
         integer(default_int) :: p, other

         unknown = structure%z(atom) == 6 .and. chem%n_pi(atom) < deficiency(atom) .and. graph%degree(atom) /= 1
         if (.not. unknown .or. graph%degree(atom) /= 3) return
         do p = graph%adjacency%row_ptr(atom), graph%adjacency%row_ptr(atom + 1) - 1
            other = graph%adjacency%col_idx(p)
            if (any(structure%z(other) == [7, 15]) .and. graph%degree(other) == 4) unknown = .false.
            if (structure%z(other) == 16 .and. graph%degree(other) >= 3) unknown = .false.
         end do
      end function short_carbon

      pure function beyond_octet(atom) result(beyond)
         !! Whether the count fails at `atom`: a hypervalent halogen or noble gas, or sulfur in SO3.
         !!
         !! A halogen or noble gas with several neighbours is counted correctly
         !! when they are all terminal oxygens, as in perchlorate or XeO4, and
         !! not otherwise: triiodide, XeF2 and ClF3 share electrons over three centres.
         integer(default_int), intent(in) :: atom
         logical :: beyond
         integer(default_int) :: p, other, za, n_terminal_o

         za = structure%z(atom)
         n_terminal_o = 0
         do p = graph%adjacency%row_ptr(atom), graph%adjacency%row_ptr(atom + 1) - 1
            other = graph%adjacency%col_idx(p)
            if (structure%z(other) == 8 .and. graph%degree(other) == 1) n_terminal_o = n_terminal_o + 1
         end do
         if (za == 16) then
            beyond = graph%degree(atom) == 3 .and. n_terminal_o == 3
         else
            beyond = any(za == [9, 17, 35, 53, 85, 2, 10, 18, 36, 54, 86]) .and. graph%degree(atom) >= 2 &
                     .and. n_terminal_o < graph%degree(atom)
         end if
      end function beyond_octet

   end subroutine assign_chemistry

   pure subroutine pi_capacity(z, nb, linear, deficiency, capacity)
      !! How many pi bonds an atom needs to reach its normal valence, and how many it can hold.
      !!
      !! The capacity exceeds the deficiency by one for an atom with a lone pair
      !! to give: an amide nitrogen, the nitrogen of a nitro group. A
      !! two-coordinate nitrogen gives its pair only when it is linear, as in
      !! an azide or an isocyanide; bent, as in pyridine, an azolate or
      !! nitrite, it keeps it.
      integer(default_int), intent(in) :: z
      integer(default_int), intent(in) :: nb
         !! Number of bonded neighbours
      logical, intent(in) :: linear
         !! Whether the atom has two neighbours on a line through it
      integer(default_int), intent(out) :: deficiency, capacity
      integer(default_int) :: normal
      logical :: donor

      select case (z)
      case (6)
         normal = 4
         donor = .false.
      case (7)
         normal = 3
         donor = .true.
      case (8)
         normal = 2
         donor = .true.
      case (15)
         normal = 3
         donor = .false.
      case (16)
         normal = 2
         donor = .true.
      case default
         normal = 0
         donor = .false.
      end select
      deficiency = max(0, normal - nb)
      capacity = deficiency
      if (z == 7 .and. nb == 2 .and. .not. linear) donor = .false.
      if (donor .and. nb <= normal) capacity = capacity + 1
   end subroutine pi_capacity

   subroutine match_pi_bonds(graph, z_of, deficiency, capacity, n_pi)
      !! Place as many pi bonds as the deficient atoms can take.
      !!
      !! A pi bond needs a deficient atom at one end at least, and each atom
      !! holds no more than its capacity. The count is the largest that uses
      !! the fewest lone pairs.
      ! TODO(mqc): the augmenting search ignores blossoms, so on an odd ring it
      ! can stop one pi bond short of the maximum; the molecule's formal charge
      ! then comes out two too negative and the total-charge check rejects the run.
      type(bond_graph_t), intent(in) :: graph
      integer(default_int), intent(in) :: z_of(:)
         !! Atomic number of each atom
      integer(default_int), intent(in) :: deficiency(:), capacity(:)
      integer(default_int), allocatable, intent(out) :: n_pi(:)

      integer(default_int), allocatable :: order(:), limit(:)
      logical, allocatable :: visited(:), oxide_n(:)
      logical :: carbon_only, ends_anywhere
      integer(default_int) :: i, phase, pass

      allocate (n_pi(graph%n_atoms), order(graph%n_bonds), visited(graph%n_atoms))
      n_pi = 0
      order = 0
      ends_anywhere = .true.
      allocate (oxide_n(graph%n_atoms))
      oxide_n = .false.
      ! Deficient atoms pair with each other first. Only an atom still short
      ! after that draws on a neighbour's lone pair, which is what keeps an
      ! aromatic ring from being written as a set of iminium ions.
      do phase = 1, 2
         if (phase == 1) then
            limit = deficiency
         else
            limit = capacity
         end if
         ! Three passes. Carbons pair with carbons; then carbons with anything;
         ! then the other atoms. A search never takes a pi bond away from an
         ! atom that has one, so whatever must stay short is an oxygen or a
         ! nitrogen, which can carry the charge, and not a carbon: phenoxide
         ! keeps its ring, and in pyridine N-oxide the ring carbon takes the
         ! nitrogen's pair while the oxygen stays negative.
         do pass = 1, 3
            carbon_only = pass == 1 .and. phase == 1
            if (pass == 1 .and. phase == 2) cycle
            do i = 1, graph%n_atoms
               if ((pass < 3) .neqv. (z_of(i) == 6)) cycle
               do while (n_pi(i) < deficiency(i))
                  visited = .false.
                  if (.not. augment(i)) exit
                  n_pi(i) = n_pi(i) + 1
                  ! A carbon accepts one lone pair and no more: a carbene
                  ! between two nitrogens is not a dication.
                  if (phase == 2 .and. z_of(i) == 6) exit
               end do
            end do
         end do
      end do

      ! Two N-oxide nitrogens joined through a conjugated carbon skeleton, as
      ! in pyrazine or bipyridine dioxide: the carbons can all pair among
      ! themselves, which would leave two negative oxygens and nothing
      ! positive. Each such nitrogen gives its pair along a path to the other.
      do i = 1, graph%n_atoms
         oxide_n(i) = z_of(i) == 7 .and. graph%degree(i) == 3 .and. n_pi(i) == 0 .and. has_short_oxygen(i)
      end do
      limit = capacity
      carbon_only = .false.
      ends_anywhere = .false.
      do i = 1, graph%n_atoms
         if (.not. oxide_n(i) .or. n_pi(i) > 0) cycle
         visited = .false.
         if (augment(i)) n_pi(i) = n_pi(i) + 1
      end do

   contains

      pure function has_short_oxygen(atom) result(has)
         !! Whether `atom` carries a terminal oxygen still short of a pi bond.
         integer(default_int), intent(in) :: atom
         logical :: has
         integer(default_int) :: r, other

         has = .false.
         do r = graph%adjacency%row_ptr(atom), graph%adjacency%row_ptr(atom + 1) - 1
            other = graph%adjacency%col_idx(r)
            if (z_of(other) == 8 .and. graph%degree(other) == 1 .and. n_pi(other) < deficiency(other)) has = .true.
         end do
      end function has_short_oxygen

      recursive function augment(atom) result(found)
         !! Give `atom` one more pi bond, rearranging the others if need be.
         !!
         !! On success some bond at `atom` has gained a pi bond and the atom at
         !! the far end of the rearrangement has had its count raised; the
         !! caller raises the count of `atom` itself.
         integer(default_int), intent(in) :: atom
         logical :: found
         integer(default_int) :: p, q, other, b, b2, third

         found = .false.
         visited(atom) = .true.
         ! First an atom with room, so a rearrangement happens only when needed.
         do p = graph%adjacency%row_ptr(atom), graph%adjacency%row_ptr(atom + 1) - 1
            other = graph%adjacency%col_idx(p)
            b = nint(graph%adjacency%values(p), default_int)
            if (visited(other) .or. .not. may_hold_pi(atom, other, b)) cycle
            if (n_pi(other) < limit(other) .and. (ends_anywhere .or. oxide_n(other))) then
               order(b) = order(b) + 1
               n_pi(other) = n_pi(other) + 1
               found = .true.
               return
            end if
         end do
         do p = graph%adjacency%row_ptr(atom), graph%adjacency%row_ptr(atom + 1) - 1
            other = graph%adjacency%col_idx(p)
            b = nint(graph%adjacency%values(p), default_int)
            if (visited(other) .or. .not. may_hold_pi(atom, other, b)) cycle
            visited(other) = .true.
            do q = graph%adjacency%row_ptr(other), graph%adjacency%row_ptr(other + 1) - 1
               third = graph%adjacency%col_idx(q)
               b2 = nint(graph%adjacency%values(q), default_int)
               if (visited(third) .or. order(b2) == 0) cycle
               ! Take the pi bond `other` has with `third`, if `third` can find another.
               if (augment(third)) then
                  order(b2) = order(b2) - 1
                  order(b) = order(b) + 1
                  found = .true.
                  return
               end if
            end do
         end do
      end function augment

      pure function may_hold_pi(a, c, b) result(ok)
         !! Whether bond `b` between atoms `a` and `c` can take one more pi bond.
         integer(default_int), intent(in) :: a, c, b
         logical :: ok

         ok = limit(a) > 0 .and. limit(c) > 0 .and. order(b) < MAX_PI_PER_BOND &
              .and. (deficiency(a) > 0 .or. deficiency(c) > 0)
         if (carbon_only) ok = ok .and. z_of(a) == 6 .and. z_of(c) == 6
         ! A lone pair goes to a carbon freely. Between two other atoms it goes
         ! only where a known group is written that way; otherwise the atom
         ! left short keeps a negative charge, as the oxygen of nitrite, of a
         ! peroxide or of a hydroxamate does.
         if (ok .and. z_of(a) /= 6 .and. z_of(c) /= 6 .and. .not. (deficiency(a) > 0 .and. deficiency(c) > 0)) then
            if (deficiency(a) > 0) then
               ok = gives_to_heteroatom(c, a)
            else
               ok = gives_to_heteroatom(a, c)
            end if
         end if
      end function may_hold_pi

      pure function gives_to_heteroatom(donor, taker) result(gives)
         !! Whether the saturated atom `donor` may share its lone pair with the heteroatom `taker`.
         !!
         !! Yes for the centre of a nitro group, of ozone or of sulfur dioxide:
         !! an atom with two or more terminal oxygens or sulfurs. Yes for a
         !! three-coordinate nitrogen towards an atom that is not terminal, as
         !! in an azoxy group. No towards a terminal atom otherwise: an N-oxide
         !! oxygen stays negative.
         integer(default_int), intent(in) :: donor, taker
         logical :: gives
         integer(default_int) :: r, other, n_terminal

         n_terminal = 0
         do r = graph%adjacency%row_ptr(donor), graph%adjacency%row_ptr(donor + 1) - 1
            other = graph%adjacency%col_idx(r)
            if (any(z_of(other) == [8, 16]) .and. graph%degree(other) == 1) n_terminal = n_terminal + 1
         end do
         gives = n_terminal >= 2 .or. (z_of(donor) == 7 .and. graph%degree(donor) == 3 .and. graph%degree(taker) >= 2)
      end function gives_to_heteroatom

   end subroutine match_pi_bonds

   function classify_bond(structure, graph, n_pi, deficiency, b) result(bond_kind)
      !! The class of bond `b`: a cuttable one only when it matches a named pattern.
      type(structure_t), intent(in) :: structure
      type(bond_graph_t), intent(in) :: graph
      integer(default_int), intent(in) :: n_pi(:), deficiency(:)
      integer(default_int), intent(in) :: b
      integer(default_int) :: bond_kind

      integer(default_int) :: i, j, zi, zj, tmp
      logical :: sat_i, sat_j, unsat_i, unsat_j

      bond_kind = BOND_FIXED
      i = graph%bond(1, b)
      j = graph%bond(2, b)
      ! Order the pair so the lighter element comes first.
      if (structure%z(i) > structure%z(j)) then
         tmp = i
         i = j
         j = tmp
      end if
      zi = structure%z(i)
      zj = structure%z(j)

      ! An atom whose only other neighbours are hydrogens has nothing to be a
      ! fragment with: cutting it off leaves a hydroxyl or a methyl by itself.
      if (heavy_neighbours(structure, graph, i) < 2 .or. heavy_neighbours(structure, graph, j) < 2) return

      unsat_i = n_pi(i) > 0 .or. deficiency(i) > 0
      unsat_j = n_pi(j) > 0 .or. deficiency(j) > 0
      sat_i = saturated(zi, graph%degree(i)) .and. .not. unsat_i
      sat_j = saturated(zj, graph%degree(j)) .and. .not. unsat_j

      if (zi == 6 .and. zj == 6) then
         if (sat_i .and. sat_j) then
            bond_kind = BOND_CC_SP3
         else if (sat_i .and. unsat_j .and. graph%degree(j) == 3) then
            bond_kind = merge(BOND_BACKBONE, BOND_CC_SP3_SP2, is_backbone(i, j))
         else if (sat_j .and. unsat_i .and. graph%degree(i) == 3) then
            bond_kind = merge(BOND_BACKBONE, BOND_CC_SP3_SP2, is_backbone(j, i))
         end if
         if (bond_kind /= BOND_FIXED) then
            if (in_small_ring(graph, i, j)) bond_kind = BOND_FIXED
         end if
      else if (zi == 6 .and. sat_i .and. sat_j .and. any(zj == [7, 8, 16])) then
         bond_kind = BOND_C_HETERO
         if (in_small_ring(graph, i, j)) bond_kind = BOND_FIXED
      else if (zi == 6 .and. zj == 14 .and. sat_i .and. sat_j) then
         bond_kind = BOND_SI_C
      else if (zi == 8 .and. zj == 14 .and. sat_i .and. sat_j) then
         bond_kind = BOND_SI_O
      else if (zi == 14 .and. zj == 14 .and. sat_i .and. sat_j) then
         bond_kind = BOND_SI_SI
      end if

   contains

      pure function is_backbone(alpha, carbonyl) result(backbone)
         !! Whether `alpha` carries a nitrogen and `carbonyl` is an amide carbon.
         !!
         !! That is the alpha carbon to carbonyl bond of a peptide, and not the
         !! bond to a side-chain amide, whose sp3 carbon has no nitrogen.
         integer(default_int), intent(in) :: alpha, carbonyl
         logical :: backbone
         integer(default_int) :: p, other
         logical :: alpha_n, amide_n, amide_o

         alpha_n = .false.
         amide_n = .false.
         amide_o = .false.
         do p = graph%adjacency%row_ptr(alpha), graph%adjacency%row_ptr(alpha + 1) - 1
            if (structure%z(graph%adjacency%col_idx(p)) == 7) alpha_n = .true.
         end do
         do p = graph%adjacency%row_ptr(carbonyl), graph%adjacency%row_ptr(carbonyl + 1) - 1
            other = graph%adjacency%col_idx(p)
            if (structure%z(other) == 7) amide_n = .true.
            if (structure%z(other) == 8 .and. graph%degree(other) == 1) amide_o = .true.
         end do
         backbone = alpha_n .and. amide_n .and. amide_o
      end function is_backbone

   end function classify_bond

   pure function heavy_neighbours(structure, graph, atom) result(n)
      !! Number of bonded neighbours of `atom` that are not hydrogen.
      type(structure_t), intent(in) :: structure
      type(bond_graph_t), intent(in) :: graph
      integer(default_int), intent(in) :: atom
      integer(default_int) :: n
      integer(default_int) :: p

      n = 0
      do p = graph%adjacency%row_ptr(atom), graph%adjacency%row_ptr(atom + 1) - 1
         if (structure%z(graph%adjacency%col_idx(p)) /= 1) n = n + 1
      end do
   end function heavy_neighbours

   pure function saturated(z, nb) result(full)
      !! Whether an atom has exactly the neighbours of its normal, neutral valence.
      integer(default_int), intent(in) :: z, nb
      logical :: full

      select case (z)
      case (6, 14)
         full = nb == 4
      case (7)
         full = nb == 3
      case (8, 16)
         full = nb == 2
      case default
         full = .false.
      end select
   end function saturated

   function in_small_ring(graph, i, j) result(ring)
      !! Whether bonded atoms `i` and `j` share a ring of at most `SMALL_RING` atoms.
      type(bond_graph_t), intent(in) :: graph
      integer(default_int), intent(in) :: i, j
      logical :: ring

      integer(default_int), allocatable :: queue(:), depth(:)
      integer(default_int) :: head, tail, u, v, p

      ! Breadth-first from i, not along the bond itself; j within SMALL_RING - 1
      ! steps closes a ring that small. The search touches a neighbourhood, so
      ! the visited set is a short list rather than an array over every atom.
      allocate (queue(64), depth(64))
      ring = .false.
      queue(1) = i
      depth(1) = 0
      head = 1
      tail = 1
      do while (head <= tail)
         u = queue(head)
         if (depth(head) < SMALL_RING - 1) then
            do p = graph%adjacency%row_ptr(u), graph%adjacency%row_ptr(u + 1) - 1
               v = graph%adjacency%col_idx(p)
               if (u == i .and. v == j) cycle
               if (v == j) then
                  ring = .true.
                  return
               end if
               if (any(queue(1:tail) == v)) cycle
               if (tail == size(queue)) then
                  call grow(queue)
                  call grow(depth)
               end if
               tail = tail + 1
               queue(tail) = v
               depth(tail) = depth(head) + 1
            end do
         end if
         head = head + 1
      end do
   end function in_small_ring

   pure subroutine grow(array)
      !! Double the capacity of an integer array, keeping its contents.
      integer(default_int), allocatable, intent(inout) :: array(:)
      integer(default_int), allocatable :: bigger(:)

      allocate (bigger(2*size(array)))
      bigger(1:size(array)) = array
      call move_alloc(bigger, array)
   end subroutine grow

end module frg_bonding
