!! Resolving the energy of formation: what the atoms pay and what sharing returns
module mqc_czt_ieda_formation
   !! Section 5 of Del Angel Cruz, Gordon and Ruedenberg, "Atoms and Bonds as
   !! Synergisms of Interacting Electrons and Nuclei. The Origin of Chemical
   !! Bonds in Polyatomic Molecules", J. Am. Chem. Soc. 147, 42262 (2025).
   !! `mqc_czt_ieda` resolves an energy onto atoms and atom pairs and projects
   !! the no-sharing wave function `Psi0`; this module takes the two wave
   !! functions' density matrices over the quasi-atomic orbitals and resolves
   !! the energy of formation into the seven contributions of the paper's
   !! Table 1.
   !!
   !! Four things are built here.
   !!
   !! * The **molecule-adapted atomic orbitals** (MAAO, the paper's QUAO*,
   !!   Section 3.2): each atom's oriented quasi-atomic orbitals projected on
   !!   the span of that atom's own precursors -- the singular vectors that
   !!   matched its free-atom minimal basis, before anything was made
   !!   orthogonal between atoms -- and orthogonalised symmetrically inside
   !!   the atom. Orthonormal within an atom, not between atoms.
   !! * The **resolution of one wave function's energy**, eqs 4.15 to 4.31,
   !!   into intra-atomic, Coulombic and interference parts, with the kinetic,
   !!   nucleus-electron and electron-electron parts apart.
   !! * The **three intra-atomic steps** from a free atom to a quasi-atom of
   !!   `Psi0`, eqs 5.16 to 5.21. All four energies along the way are the same
   !!   expression, `intra_atomic_parts`, with `Psi0`'s density matrices; only
   !!   the orbitals change, from the free atom's to the MAAOs to the QUAOs.
   !! * The **table**, and its checks.
   !!
   !! **The free atom's orbitals correspond to the molecule's one to one**, or
   !! `Psi0`'s density matrices could not be put on them. The paper asks for
   !! them "symmetry adapted to the hybridization of the QUAOs"; here that is
   !! the free atom's minimal orbitals rotated by the orthogonal factor of
   !! their overlap with the atom's MAAOs, core and valence separately. See
   !! `free_atom_hybrids`.
   !!
   !! Every atom-level number here is a sum over one atom's orbitals, so none
   !! of them changes under a rotation inside an atom: the orientation of the
   !! quasi-atomic orbitals moves individual orbitals and no entry of the
   !! tables.
   use pic_types, only: dp
   use pic_blas_interfaces, only: pic_gemm
   use pic_lapack_interfaces, only: pic_syev
   use pic_io, only: to_char
   use pic_logger, only: logger => global_logger
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_aambs, only: aambs_element_counts
   use mqc_czt_integrals, only: czt_molecule_t, atom_ao_blocks
   use mqc_czt_mp2, only: transform_block
   use mqc_czt_quao, only: quao_result_t
   use mqc_czt_ieda, only: nuclear_attraction_per_atom, quao_nuclear_attraction, &
                           nuclear_repulsion_pairs
   use mqc_czt_angular_form, only: cartesian_form
   use mqc_czt_free_atom, only: free_atom_t, free_atom_provider_t
   use mqc_ieda_formation_types, only: ieda_formation_t, IEDA_N_STEPS, &
                                       IEDA_N_PARTS, IEDA_N_SHELLS, IEDA_N_COLUMNS, &
                                       IEDA_ROW_PROMOTION, IEDA_ROW_ORBITAL, &
                                       IEDA_ROW_EXCLUSION, IEDA_ROW_COULOMB, &
                                       IEDA_ROW_SHARING_INTRA, &
                                       IEDA_ROW_SHARING_COULOMB, &
                                       IEDA_ROW_INTERFERENCE, IEDA_KINETIC, &
                                       IEDA_NUCLEAR, IEDA_REPULSION, IEDA_VALENCE, &
                                       IEDA_CORE_VALENCE, IEDA_CORE, &
                                       IEDA_ENERGY_COLUMN, IEDA_KINETIC_COLUMN, &
                                       IEDA_POTENTIAL_COLUMN
   implicit none
   private

   public :: valence_densities_t
   public :: state_resolution_t
   public :: quao_operators_t
   public :: adapted_atomic_orbitals
   public :: free_atom_hybrids
   public :: intra_atomic_parts
   public :: resolve_state
   public :: state_energy
   public :: resolve_formation
   public :: free_atom_basis_t
   public :: print_formation_resolution

   real(dp), parameter :: TO_MILLIHARTREE = 1000.0_dp
   real(dp), parameter :: TOL_ENERGY = 1.0e-8_dp
      !! Hartree. How far a resolved energy may sit from the energy of the wave
      !! function it resolves, and the seven rows from the energy of formation,
      !! before the resolution is refused. Every one of these is a regrouping,
      !! so what this allows is the convergence of the CI and rounding.
   real(dp), parameter :: TOL_ORTHONORMAL = 1.0e-8_dp
   real(dp), parameter :: MIN_CORRESPONDENCE = 0.5_dp
      !! Smallest singular value the overlap of a free atom's minimal
      !! orbitals with the atom's molecule-adapted ones may have, and that of
      !! the atom's quasi-atomic orbitals with the space it claims. Orbitals
      !! that correspond overlap by 0.9 or more, and 0.84 is the lowest met
      !! in a molecule whose table made sense (CaO in def2-SVP). KF and GaF
      !! with a valence orbital counted as core came through at 0.10 and
      !! 0.16 and printed rows of tens of hartree that cancelled.
   real(dp), parameter :: KINETIC_FLOOR = 1.0e-12_dp
      !! Hartree. A kinetic energy of formation smaller than this gives no
      !! virial ratio worth printing.
   real(dp), parameter :: PRINTED_ZERO = 5.0e-4_dp
      !! Millihartree. Half a unit of the last of the three decimals the
      !! tables print: anything smaller is shown as zero, without a sign.
   real(dp), parameter :: MIN_SINGULAR = 0.1_dp
      !! Smallest singular value an overlap may have and still define an
      !! orthogonal factor worth the name. Corresponding orbitals overlap by
      !! 0.9 or more; an overlap this far gone means one set has no counterpart
      !! in the other.

   type :: free_atom_basis_t
      !! What the free atoms are counted by
      character(len=:), allocatable :: minimal_basis
         !! The atomic minimal basis the quasi-atomic orbitals were built on:
         !! each atom is held to that set's core and valence counts.
         !! Unallocated is the default set.
      integer, allocatable :: charges(:)
         !! (n_atoms) the charge each atom has free and in `Psi0`. Unallocated
         !! is every atom neutral. An atom with one is a bare hydrogen nucleus,
         !! whose energy is zero; no other ion has a free atom here.
   contains
      procedure :: destroy => free_atom_basis_destroy
   end type free_atom_basis_t

   type :: valence_densities_t
      !! The density matrices the resolution is built from
      !!
      !! Spin-summed, over the valence quasi-atomic orbitals in their order,
      !! `dm2(p,q,r,s) = <E_pq E_rs - delta_qr E_ps>` as `mqc_rdm` writes it.
      real(dp), allocatable :: dm1(:, :)
         !! (n_valence, n_valence) of `Psi`
      real(dp), allocatable :: dm2(:, :, :, :)
      real(dp), allocatable :: dm1_zero(:, :)
         !! (n_valence, n_valence) of `Psi0`
      real(dp), allocatable :: dm2_zero(:, :, :, :)
      real(dp) :: energy = 0.0_dp
         !! `E(Psi)` as the CI reported it, hartree
      real(dp) :: energy_zero = 0.0_dp
         !! `E(Psi0)` as rebuilt from its density matrices
      real(dp) :: neutral_weight = 0.0_dp
         !! Squared norm of the projection before renormalising
      real(dp) :: s_squared = 0.0_dp
         !! `<S^2>` of `Psi`, from `dm2`
   end type valence_densities_t

   type :: quao_operators_t
      !! The Hamiltonian over a set of quasi-atomic orbitals, and whose they are
      !!
      !! What `resolve_state` contracts a wave function's density matrices
      !! with. The orbitals are orthonormal, the core ones first.
      real(dp), allocatable :: kinetic(:, :)
         !! (n, n) over the quasi-atomic orbitals
      real(dp), allocatable :: attraction(:, :, :)
         !! (n, n, n_atoms) attraction to each nucleus
      real(dp), allocatable :: repulsion(:, :, :, :)
         !! (n, n, n, n) `[pq|rs]`
      integer, allocatable :: atom_of(:)
         !! (n) the atom of each orbital, 1-based
      integer :: n_core = 0
         !! How many leading orbitals are core
      real(dp), allocatable :: charges(:)
         !! (n_atoms) nuclear charges
      real(dp), allocatable :: nuclear(:, :)
         !! (n_atoms, n_atoms) `Z_A Z_B / R_AB`, zero diagonal
   end type quao_operators_t

   type :: state_resolution_t
      !! One wave function's energy, resolved. Hartree.
      !!
      !! **Every pair array holds the whole pair energy in both `(A,B)` and
      !! `(B,A)`**, the convention of `mqc_czt_ieda`, so a total over pairs is
      !! half the sum of the array. `state_energy` is where that is written.
      real(dp), allocatable :: intra(:, :, :)
         !! (IEDA_N_PARTS, IEDA_N_SHELLS, n_atoms), eqs 4.15 to 4.21
      real(dp), allocatable :: coulomb(:, :, :)
         !! (IEDA_N_PARTS, n_atoms, n_atoms), eqs 4.22 to 4.25 less the
         !! nuclear repulsion: one atom's density in another's nuclear field,
         !! and the repulsion of two atomic charge clouds with the exchange
         !! that involves a core. The kinetic slot is zero.
      real(dp), allocatable :: nuclear(:, :)
         !! (n_atoms, n_atoms) `Z_A Z_B / R_AB`
      real(dp), allocatable :: exchange(:, :)
         !! (n_atoms, n_atoms) the valence two-electron terms over two
         !! interatomic distributions on the same two atoms, `[AB|AB]` and
         !! `[AB|BA]`. Interference for a wave function that shares (eq 4.28,
         !! last line); for `Psi0`, where they are all the interatomic
         !! exchange there is, the paper absorbs them in the Coulombic energy.
         !! Kept apart so either reading can be taken.
      real(dp), allocatable :: interference(:, :, :)
         !! (IEDA_N_PARTS, n_atoms, n_atoms), eqs 4.26 to 4.31 less
         !! `exchange`
   end type state_resolution_t

   type :: solved_atom_t
      !! A free atom already solved, and the basis it was solved in
      type(free_atom_t) :: atom
      integer, allocatable :: bas(:, :)
      real(dp), allocatable :: env(:)
      logical :: cartesian = .false.
   end type solved_atom_t

contains

   subroutine free_atom_basis_destroy(this)
      !! Give back the name and the charges
      class(free_atom_basis_t), intent(inout) :: this

      if (allocated(this%minimal_basis)) deallocate (this%minimal_basis)
      if (allocated(this%charges)) deallocate (this%charges)
   end subroutine free_atom_basis_destroy

   subroutine adapted_atomic_orbitals(quao, overlap, n_atoms, adapted, smallest, error)
      !! The molecule-adapted atomic orbitals, the paper's QUAO* set
      !!
      !! For each atom: its quasi-atomic orbitals projected on the span of its
      !! own precursors and orthogonalised symmetrically among themselves.
      !! With `B` an orthonormal basis of that span and `c = B^T S Q` the
      !! atom's orbitals in it, the result is `B c (c^T c)^(-1/2)`: the
      !! orthonormal basis of the span closest to the quasi-atomic orbitals.
      !! Nothing is done between atoms, so two atoms' sets overlap.
      type(quao_result_t), intent(in) :: quao
         !! With `precursors` filled, which `quasi_atomic_orbitals` does
      real(dp), intent(in) :: overlap(:, :)      !! (n_ao, n_ao)
      integer, intent(in) :: n_atoms
      real(dp), allocatable, intent(out) :: adapted(:, :)
         !! (n_ao, n_quao), column for column the orbital `quao%orbitals` holds
      real(dp), intent(out) :: smallest
         !! The smallest singular value of any atom's `c`: how much of the
         !! worst-placed combination of an atom's orbitals lies in its own span
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: span(:, :), own(:, :), work(:, :), metric(:, :)
      real(dp), allocatable :: root(:, :), basis(:, :), inside(:, :), factor(:, :)
      integer, allocatable :: mine(:)
      real(dp) :: this_smallest
      integer :: n, n_ao, a, m, i

      smallest = 1.0_dp
      if (error%has_error()) return
      n = quao%n_quao
      n_ao = size(quao%orbitals, 1)
      if (.not. allocated(quao%precursors)) then
         call error%set(ERROR_VALIDATION, "the quasi-atomic orbitals came without "// &
                        "their per-atom precursors, which the molecule-adapted "// &
                        "orbitals are projected on.")
         return
      end if
      if (size(quao%precursors, 1) /= n_ao .or. size(quao%precursors, 2) /= n .or. &
          size(overlap, 1) /= n_ao .or. size(overlap, 2) /= n_ao) then
         call error%set(ERROR_VALIDATION, "the quasi-atomic orbitals, their precursors "// &
                        "and the overlap are not in one basis.")
         return
      end if

      allocate (adapted(n_ao, n))
      adapted = 0.0_dp
      do a = 1, n_atoms
         mine = pack([(i, i=1, n)], quao%atom_of(1:n) == a)
         m = size(mine)
         if (m == 0) cycle
         span = quao%precursors(:, mine)
         own = quao%orbitals(:, mine)

         allocate (work(n_ao, m), metric(m, m), basis(n_ao, m), inside(m, m))
         call pic_gemm(overlap, span, work)
         call pic_gemm(span, work, metric, transa="T")
         call inverse_square_root(metric, root, error)
         if (error%has_error()) then
            call error%add_context("atom "//to_char(a)//"'s precursor orbitals")
            return
         end if
         call pic_gemm(span, root, basis)

         call pic_gemm(overlap, own, work)
         call pic_gemm(basis, work, inside, transa="T")
         call orthogonal_factor(inside, factor, this_smallest, error)
         if (error%has_error()) then
            call error%add_context("atom "//to_char(a)//": a quasi-atomic orbital "// &
                                   "lies outside the span of its own atom's precursors")
            return
         end if
         smallest = min(smallest, this_smallest)
         call pic_gemm(basis, factor, work)
         adapted(:, mine) = work
         deallocate (work, metric, basis, inside, root, factor)
         if (this_smallest < MIN_CORRESPONDENCE) then
            call error%set(ERROR_VALIDATION, "the quasi-atomic orbitals of atom "// &
                           to_char(a)//" overlap the orbitals it claims of the valence "// &
                           "space by only "//to_char(this_smallest)//" in their worst "// &
                           "direction. They are not that atom's orbitals, so there is no "// &
                           "molecule-adapted atom to resolve the energy of formation "// &
                           "from. Occupation-restricted subspaces that cut across the "// &
                           "atoms do this: localize over the complete valence space with "// &
                           "properties.bonding_analysis.restrict_localization: false.")
            return
         end if
      end do
   end subroutine adapted_atomic_orbitals

   subroutine free_atom_hybrids(cross, n_core, rotation, smallest, error)
      !! The rotation that gives a free atom's orbitals the molecule's hybridisation
      !!
      !! `cross` is the overlap of the free atom's minimal orbitals (rows) with
      !! the atom's molecule-adapted orbitals (columns), both core first. The
      !! rotation is its orthogonal factor, `cross (cross^T cross)^(-1/2)`,
      !! taken in the core block and the valence block separately, so that
      !! free orbital `a` after rotation is the combination of the free atom's
      !! orbitals closest to adapted orbital `a` and a core orbital stays one.
      !!
      !! Where the precursors were built against these same free-atom
      !! orbitals this is exactly the rotation that carries an atom's
      !! precursors into its adapted orbitals, applied to their free-atom
      !! partners: the paper's free-atom orbitals "symmetry adapted to the
      !! hybridization". It does not depend on how the free atom's shells are
      !! oriented or ordered within a block.
      real(dp), intent(in) :: cross(:, :)      !! (n_minimal, n_minimal)
      integer, intent(in) :: n_core
      real(dp), allocatable, intent(out) :: rotation(:, :)
         !! (n_minimal, n_minimal), orthogonal, block diagonal
      real(dp), intent(out) :: smallest
         !! The smallest singular value of either block
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: factor(:, :)
      real(dp) :: block_smallest
      integer :: n

      smallest = 1.0_dp
      if (error%has_error()) return
      n = size(cross, 1)
      if (size(cross, 2) /= n .or. n_core < 0 .or. n_core > n) then
         call error%set(ERROR_VALIDATION, "a free atom and its atom in the molecule "// &
                        "have different numbers of minimal orbitals, so there is no "// &
                        "one-to-one correspondence between them.")
         return
      end if

      allocate (rotation(n, n))
      rotation = 0.0_dp
      if (n_core > 0) then
         call orthogonal_factor(cross(1:n_core, 1:n_core), factor, block_smallest, error)
         if (error%has_error()) then
            call error%add_context("the free atom's core orbitals have no "// &
                                   "counterpart among the molecule-adapted ones")
            return
         end if
         rotation(1:n_core, 1:n_core) = factor
         smallest = min(smallest, block_smallest)
      end if
      if (n > n_core) then
         call orthogonal_factor(cross(n_core + 1:n, n_core + 1:n), factor, &
                                block_smallest, error)
         if (error%has_error()) then
            call error%add_context("the free atom's valence orbitals have no "// &
                                   "counterpart among the molecule-adapted ones")
            return
         end if
         rotation(n_core + 1:n, n_core + 1:n) = factor
         smallest = min(smallest, block_smallest)
      end if
      if (smallest < MIN_CORRESPONDENCE) then
         call error%set(ERROR_VALIDATION, "a free atom's minimal orbitals overlap "// &
                        "the atom's molecule-adapted ones by only "//to_char(smallest)// &
                        " in their worst direction, where orbitals that correspond "// &
                        "overlap by 0.9. The atom in the molecule does not hold the "// &
                        "shells its free atom does, core for core and valence for "// &
                        "valence, so the adaptation steps between the two would be "// &
                        "large numbers that cancel and mean nothing.")
         return
      end if
   end subroutine free_atom_hybrids

   pure function intra_atomic_parts(kinetic, attraction, repulsion, n_core, charge, &
                                    dm1, dm2) result(parts)
      !! The energy inside one atom, eqs 4.15 to 4.21
      !!
      !! Over any orthonormal set of that atom's orbitals, core first, with the
      !! core doubly occupied and the valence carrying `dm1` and `dm2`:
      !!
      !!     T(core)     = 2 sum_c T_cc
      !!     T(val)      = sum_vv' dm1_vv' T_vv'
      !!     V(core)     = 2 sum_c V_cc + sum_cc' (2 [cc|c'c'] - [cc'|c'c])
      !!     V(core-val) = sum_vv' dm1_vv' ( (Z_core/Z) V_vv'
      !!                                     + sum_c (2 [vv'|cc] - [vc|cv']) )
      !!     V(val)      = sum_vv' dm1_vv' (Z_val/Z) V_vv'
      !!                   + (1/2) sum dm2_vv'v''v''' [vv'|v''v''']
      !!
      !! `Z_core` is twice the core orbital count: the valence electrons'
      !! attraction to their own nucleus is divided between the charge the
      !! core screens and the charge it does not.
      real(dp), intent(in) :: kinetic(:, :)
         !! (n, n) over the atom's orbitals
      real(dp), intent(in) :: attraction(:, :)
         !! (n, n) attraction to the atom's own nucleus
      real(dp), intent(in) :: repulsion(:, :, :, :)
         !! (n, n, n, n) `[pq|rs]`
      integer, intent(in) :: n_core
      real(dp), intent(in) :: charge
         !! The nuclear charge
      real(dp), intent(in) :: dm1(:, :)
         !! (n - n_core, n - n_core)
      real(dp), intent(in) :: dm2(:, :, :, :)
      real(dp) :: parts(IEDA_N_PARTS, IEDA_N_SHELLS)
         !! (kinetic, nucleus-electron, electron-electron) by (valence,
         !! core-valence, core), hartree

      real(dp) :: own, core_share
      integer :: n_valence, c, d, p, q, r, s

      parts = 0.0_dp
      n_valence = size(kinetic, 1) - n_core
      core_share = 2.0_dp*real(n_core, dp)/charge

      do c = 1, n_core
         parts(IEDA_KINETIC, IEDA_CORE) = parts(IEDA_KINETIC, IEDA_CORE) &
                                          + 2.0_dp*kinetic(c, c)
         parts(IEDA_NUCLEAR, IEDA_CORE) = parts(IEDA_NUCLEAR, IEDA_CORE) &
                                          + 2.0_dp*attraction(c, c)
         do d = 1, n_core
            parts(IEDA_REPULSION, IEDA_CORE) = parts(IEDA_REPULSION, IEDA_CORE) &
                                               + 2.0_dp*repulsion(c, c, d, d) &
                                               - repulsion(c, d, d, c)
         end do
      end do

      own = 0.0_dp
      do q = 1, n_valence
         do p = 1, n_valence
            parts(IEDA_KINETIC, IEDA_VALENCE) = parts(IEDA_KINETIC, IEDA_VALENCE) &
                                                + dm1(p, q)*kinetic(n_core + p, n_core + q)
            own = own + dm1(p, q)*attraction(n_core + p, n_core + q)
            do c = 1, n_core
               parts(IEDA_REPULSION, IEDA_CORE_VALENCE) = &
                  parts(IEDA_REPULSION, IEDA_CORE_VALENCE) + dm1(p, q)* &
                  (2.0_dp*repulsion(n_core + p, n_core + q, c, c) &
                   - repulsion(n_core + p, c, c, n_core + q))
            end do
         end do
      end do
      parts(IEDA_NUCLEAR, IEDA_CORE_VALENCE) = core_share*own
      parts(IEDA_NUCLEAR, IEDA_VALENCE) = (1.0_dp - core_share)*own

      do s = 1, n_valence
         do r = 1, n_valence
            do q = 1, n_valence
               do p = 1, n_valence
                  parts(IEDA_REPULSION, IEDA_VALENCE) = &
                     parts(IEDA_REPULSION, IEDA_VALENCE) + 0.5_dp*dm2(p, q, r, s)* &
                     repulsion(n_core + p, n_core + q, n_core + r, n_core + s)
               end do
            end do
         end do
      end do
   end function intra_atomic_parts

   subroutine resolve_state(operators, dm1, dm2, resolved, error)
      !! One wave function's energy as intra-atomic, Coulombic and interference
      !!
      !! Eqs 4.15 to 4.31, summed onto atoms and atom pairs. A term is filed by
      !! the atoms of the density-matrix element that weights it:
      !!
      !! * the core is doubly occupied and diagonal, so a core orbital brings
      !!   one atom, and with it both the Coulomb and the exchange integral it
      !!   appears in -- which is why the exchange between one atom's valence
      !!   and another's core is Coulombic here (eq 4.24) and not interference;
      !! * a valence one-particle element `dm1(v,v')` is intra-atomic or
      !!   Coulombic when `v` and `v'` share an atom and interference when
      !!   they do not, whichever nucleus or core orbital it meets;
      !! * a valence two-particle element `dm2(p,q,r,s)` weights `[pq|rs]`:
      !!   both distributions on one atom is intra-atomic, each on its own atom
      !!   is Coulombic, and everything else is interference, apart from the
      !!   two-centre exchange terms kept in `exchange`.
      !!
      !! An interference term over two distributions on different atom pairs
      !! is divided evenly between the two pairs.
      type(quao_operators_t), intent(in) :: operators
         !! Every component allocated, over one set of orbitals and atoms
      real(dp), intent(in) :: dm1(:, :)
         !! (n - n_core, n - n_core) the valence density matrices
      real(dp), intent(in) :: dm2(:, :, :, :)
      type(state_resolution_t), intent(out) :: resolved
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: core_charge(:)
      real(dp) :: w, share
      integer :: n, n_core, n_valence, n_atoms, p, q, r, s, c, d, k, a, b, ac, ad

      if (error%has_error()) return
      if (.not. allocated(operators%kinetic) .or. .not. allocated(operators%attraction) &
          .or. .not. allocated(operators%repulsion) .or. .not. allocated(operators%atom_of) &
          .or. .not. allocated(operators%charges) .or. .not. allocated(operators%nuclear)) then
         call error%set(ERROR_VALIDATION, "an energy resolution was handed integrals "// &
                        "over the quasi-atomic orbitals with a piece missing.")
         return
      end if
      n = size(operators%kinetic, 1)
      n_core = operators%n_core
      n_valence = n - n_core
      n_atoms = size(operators%charges)
      associate (kinetic => operators%kinetic, attraction => operators%attraction, &
                 repulsion => operators%repulsion, atom_of => operators%atom_of, &
                 charges => operators%charges, nuclear => operators%nuclear)
         if (size(atom_of) /= n .or. size(attraction, 1) /= n .or. &
             size(attraction, 3) /= n_atoms .or. size(repulsion, 1) /= n .or. &
             size(dm1, 1) /= n_valence .or. size(dm2, 1) /= n_valence .or. &
             size(nuclear, 1) /= n_atoms) then
            call error%set(ERROR_VALIDATION, "the integrals, the density matrices and the "// &
                           "orbital-to-atom map of an energy resolution describe "// &
                           "different numbers of orbitals or atoms.")
            return
         end if
         if (n_core < 0 .or. n_valence < 0 .or. minval(atom_of) < 1 .or. &
             maxval(atom_of) > n_atoms) then
            call error%set(ERROR_VALIDATION, "an orbital of an energy resolution is "// &
                           "assigned to an atom outside the molecule.")
            return
         end if

         allocate (resolved%intra(IEDA_N_PARTS, IEDA_N_SHELLS, n_atoms))
         allocate (resolved%coulomb(IEDA_N_PARTS, n_atoms, n_atoms))
         allocate (resolved%interference(IEDA_N_PARTS, n_atoms, n_atoms))
         allocate (resolved%exchange(n_atoms, n_atoms), core_charge(n_atoms))
         resolved%intra = 0.0_dp
         resolved%coulomb = 0.0_dp
         resolved%interference = 0.0_dp
         resolved%exchange = 0.0_dp
         resolved%nuclear = nuclear
         core_charge = 0.0_dp
         do c = 1, n_core
            core_charge(atom_of(c)) = core_charge(atom_of(c)) + 2.0_dp
         end do

         ! ---- the core, on its own and against every nucleus -------------------
         do c = 1, n_core
            a = atom_of(c)
            resolved%intra(IEDA_KINETIC, IEDA_CORE, a) = &
               resolved%intra(IEDA_KINETIC, IEDA_CORE, a) + 2.0_dp*kinetic(c, c)
            do k = 1, n_atoms
               w = 2.0_dp*attraction(c, c, k)
               if (k == a) then
                  resolved%intra(IEDA_NUCLEAR, IEDA_CORE, a) = &
                     resolved%intra(IEDA_NUCLEAR, IEDA_CORE, a) + w
               else
                  call deposit(resolved%coulomb(IEDA_NUCLEAR, :, :), a, k, w)
               end if
            end do
            do d = 1, n_core
               b = atom_of(d)
               w = 2.0_dp*repulsion(c, c, d, d) - repulsion(c, d, d, c)
               if (a == b) then
                  resolved%intra(IEDA_REPULSION, IEDA_CORE, a) = &
                     resolved%intra(IEDA_REPULSION, IEDA_CORE, a) + w
               else
                  call deposit(resolved%coulomb(IEDA_REPULSION, :, :), a, b, w)
               end if
            end do
         end do

         ! ---- one valence density element against everything one-electron ------
         do q = 1, n_valence
            b = atom_of(n_core + q)
            do p = 1, n_valence
               a = atom_of(n_core + p)
               w = dm1(p, q)*kinetic(n_core + p, n_core + q)
               if (a == b) then
                  resolved%intra(IEDA_KINETIC, IEDA_VALENCE, a) = &
                     resolved%intra(IEDA_KINETIC, IEDA_VALENCE, a) + w
               else
                  call deposit(resolved%interference(IEDA_KINETIC, :, :), a, b, w)
               end if

               do k = 1, n_atoms
                  w = dm1(p, q)*attraction(n_core + p, n_core + q, k)
                  if (a /= b) then
                     call deposit(resolved%interference(IEDA_NUCLEAR, :, :), a, b, w)
                  else if (k == a) then
                     share = core_charge(a)/charges(a)
                     resolved%intra(IEDA_NUCLEAR, IEDA_CORE_VALENCE, a) = &
                        resolved%intra(IEDA_NUCLEAR, IEDA_CORE_VALENCE, a) + share*w
                     resolved%intra(IEDA_NUCLEAR, IEDA_VALENCE, a) = &
                        resolved%intra(IEDA_NUCLEAR, IEDA_VALENCE, a) + (1.0_dp - share)*w
                  else
                     call deposit(resolved%coulomb(IEDA_NUCLEAR, :, :), a, k, w)
                  end if
               end do

               ! The mean field of each core orbital, Coulomb and exchange
               ! together, labelled by the atom that core orbital sits on.
               do c = 1, n_core
                  k = atom_of(c)
                  w = dm1(p, q)*(2.0_dp*repulsion(n_core + p, n_core + q, c, c) &
                                 - repulsion(n_core + p, c, c, n_core + q))
                  if (a /= b) then
                     call deposit(resolved%interference(IEDA_REPULSION, :, :), a, b, w)
                  else if (k == a) then
                     resolved%intra(IEDA_REPULSION, IEDA_CORE_VALENCE, a) = &
                        resolved%intra(IEDA_REPULSION, IEDA_CORE_VALENCE, a) + w
                  else
                     call deposit(resolved%coulomb(IEDA_REPULSION, :, :), a, k, w)
                  end if
               end do
            end do
         end do

         ! ---- the valence two-particle density ---------------------------------
         do s = 1, n_valence
            ad = atom_of(n_core + s)
            do r = 1, n_valence
               ac = atom_of(n_core + r)
               do q = 1, n_valence
                  b = atom_of(n_core + q)
                  do p = 1, n_valence
                     a = atom_of(n_core + p)
                     w = 0.5_dp*dm2(p, q, r, s)* &
                         repulsion(n_core + p, n_core + q, n_core + r, n_core + s)
                     if (a == b .and. ac == ad) then
                        if (a == ac) then
                           resolved%intra(IEDA_REPULSION, IEDA_VALENCE, a) = &
                              resolved%intra(IEDA_REPULSION, IEDA_VALENCE, a) + w
                        else
                           call deposit(resolved%coulomb(IEDA_REPULSION, :, :), a, ac, w)
                        end if
                     else if (a /= b .and. ac /= ad .and. &
                              ((a == ac .and. b == ad) .or. (a == ad .and. b == ac))) then
                        call deposit(resolved%exchange, a, b, w)
                     else if (a /= b .and. ac /= ad) then
                        call deposit(resolved%interference(IEDA_REPULSION, :, :), a, b, 0.5_dp*w)
                        call deposit(resolved%interference(IEDA_REPULSION, :, :), ac, ad, 0.5_dp*w)
                     else if (a /= b) then
                        call deposit(resolved%interference(IEDA_REPULSION, :, :), a, b, w)
                     else
                        call deposit(resolved%interference(IEDA_REPULSION, :, :), ac, ad, w)
                     end if
                  end do
               end do
            end do
         end do
      end associate
   end subroutine resolve_state

   pure subroutine deposit(pair, a, b, value)
      !! Charge `value` to the pair `{a,b}`
      !!
      !! Written into both `(a,b)` and `(b,a)`: each holds the whole pair
      !! energy, which is the sum of every term charged to the pair in either
      !! order, and `state_energy` halves the array.
      real(dp), intent(inout) :: pair(:, :)
      integer, intent(in) :: a, b
      real(dp), intent(in) :: value

      pair(a, b) = pair(a, b) + value
      pair(b, a) = pair(b, a) + value
   end subroutine deposit

   pure function state_energy(resolved) result(energy)
      !! Add a resolution back up: the energy of the wave function it resolves
      type(state_resolution_t), intent(in) :: resolved
      real(dp) :: energy

      energy = sum(resolved%intra) + 0.5_dp*(sum(resolved%coulomb) + sum(resolved%nuclear) &
                                             + sum(resolved%exchange) &
                                             + sum(resolved%interference))
   end function state_energy

   subroutine resolve_formation(mol, atomic_numbers, coordinates, quao, n_core, &
                                densities, provider, counted_by, formation, error)
      !! The energy of formation resolved into the paper's seven contributions
      !!
      !! `E(Psi) - sum_A E_A^f`, as eqs 5.7, 5.11 and 5.22 divide it:
      !!
      !!     E(conf-adapt) + E(orb-adapt) + E(excl) + E(Psi0, Coulombic)
      !!       + E(sh, intra) + E(sh, coul) + E(interference)
      !!
      !! Refuses rather than returns a table that does not add up: each
      !! resolved energy is held against the energy of its wave function, the
      !! quasi-atom of `Psi0` is reached by two routes that must agree, `Psi0`
      !! must have no interference, and the rows must sum to the energy of
      !! formation.
      type(czt_molecule_t), intent(in), target :: mol
      integer, intent(in) :: atomic_numbers(:)
      real(dp), intent(in) :: coordinates(:, :)     !! (3, n_atoms), Bohr
      type(quao_result_t), intent(in) :: quao
         !! Core and valence quasi-atomic orbitals, core first, with their
         !! precursors: what `combine_quao_sets` returns
      integer, intent(in) :: n_core
         !! How many leading orbitals of `quao` are core
      type(valence_densities_t), intent(in) :: densities
      class(free_atom_provider_t), intent(in) :: provider
      type(free_atom_basis_t), intent(in) :: counted_by
      type(ieda_formation_t), intent(out) :: formation
      type(error_t), intent(inout) :: error

      type(state_resolution_t) :: shared, apart
      type(quao_operators_t) :: ops
      type(solved_atom_t), allocatable :: solved(:)
      type(czt_molecule_t) :: atom_mol, wide
      real(dp), allocatable :: wide_overlap(:, :), to_wide(:, :), carried(:, :)
      integer, allocatable :: wide_offsets(:), wide_counts(:)
      integer :: n_free
      real(dp), allocatable :: overlap(:, :), kinetic_ao(:, :), attraction_ao(:, :, :)
      real(dp), allocatable :: packed(:, :), work(:, :), adapted(:, :)
      real(dp), allocatable :: mine_c(:, :), kin_a(:, :), att_a(:, :), eri_a(:, :, :, :)
      real(dp), allocatable :: dm1_a(:, :), dm2_a(:, :, :, :), cross(:, :), rotation(:, :)
      real(dp), allocatable :: kin_f(:, :), att_f(:, :), eri_f(:, :, :, :)
      real(dp), allocatable :: own_rows(:, :), half(:, :), own_field(:, :)
      integer, allocatable :: mine(:), valence_of(:), offsets(:), counts(:)
      real(dp) :: in_quao(IEDA_N_PARTS, IEDA_N_SHELLS), in_adapted(IEDA_N_PARTS, IEDA_N_SHELLS)
      real(dp) :: promoted(IEDA_N_PARTS, IEDA_N_SHELLS)
      real(dp) :: charge, this_smallest, residual, coulomb_apart
      integer :: n, n_ao, n_atoms, n_valence, a, i, m, n_core_a, n_solved, k
      integer :: core_orbitals, valence_orbitals
      logical :: bare_nucleus

      if (error%has_error()) return
      n = quao%n_quao
      n_ao = mol%nao
      n_atoms = size(atomic_numbers)
      n_valence = n - n_core

      if (size(quao%orbitals, 1) /= n_ao .or. size(coordinates, 2) /= n_atoms) then
         call error%set(ERROR_VALIDATION, "the quasi-atomic orbitals, the molecule and "// &
                        "the coordinates handed to the formation resolution do not "// &
                        "describe one system.")
         return
      end if
      if (.not. allocated(densities%dm1) .or. .not. allocated(densities%dm2) .or. &
          .not. allocated(densities%dm1_zero) .or. .not. allocated(densities%dm2_zero)) then
         call error%set(ERROR_VALIDATION, "the formation resolution needs the density "// &
                        "matrices of the valence wave function and of its no-sharing "// &
                        "projection, and was handed fewer.")
         return
      end if
      if (size(densities%dm1, 1) /= n_valence .or. size(densities%dm1_zero, 1) /= n_valence) then
         call error%set(ERROR_VALIDATION, "the density matrices are over "// &
                        to_char(size(densities%dm1, 1))//" orbitals and there are "// &
                        to_char(n_valence)//" valence quasi-atomic orbitals.")
         return
      end if
      if (mol%necpbas > 0) then
         call error%set(ERROR_VALIDATION, "the formation resolution is all-electron: "// &
                        "an effective core potential leaves no core to resolve and "// &
                        "no free atom of the same Hamiltonian to measure against.")
         return
      end if
      ! Every atom has to carry exactly its minimal basis, or its free atom
      ! has a different number of orbitals and nothing corresponds.
      do a = 1, n_atoms
         if (atomic_numbers(a) < 1) then
            call error%set(ERROR_VALIDATION, "centre "//to_char(a)//" has no nucleus, "// &
                           "so it has no free atom to be measured against.")
            return
         end if
         call aambs_element_counts(atomic_numbers(a), core_orbitals, valence_orbitals, &
                                   error, counted_by%minimal_basis)
         if (error%has_error()) return
         if (count(quao%atom_of(1:n_core) == a) /= core_orbitals .or. &
             count(quao%atom_of(n_core + 1:n) == a) /= valence_orbitals) then
            call error%set(ERROR_VALIDATION, "atom "//to_char(a)//" holds "// &
                           to_char(count(quao%atom_of(1:n_core) == a))//" core and "// &
                           to_char(count(quao%atom_of(n_core + 1:n) == a))// &
                           " valence quasi-atomic orbitals where its minimal basis "// &
                           "has "//to_char(core_orbitals)//" and "// &
                           to_char(valence_orbitals)//". The adaptation split needs "// &
                           "every atom to keep its own minimal set, which a "// &
                           "localization confined to occupation-restricted subspaces "// &
                           "does not guarantee.")
            return
         end if
      end do

      ! ---- integrals over the quasi-atomic orbitals -------------------------
      call mol%overlap(overlap)
      call mol%kinetic(kinetic_ao)
      call nuclear_attraction_per_atom(mol, atomic_numbers, coordinates, attraction_ao, &
                                       error)
      if (error%has_error()) return
      call quao_nuclear_attraction(quao, attraction_ao, ops%attraction, error)
      if (error%has_error()) return
      allocate (work(n_ao, n), ops%kinetic(n, n))
      call pic_gemm(kinetic_ao, quao%orbitals, work)
      call pic_gemm(quao%orbitals, work, ops%kinetic, transa="T")
      deallocate (work)
      call mol%eris_packed(packed, screen_tol=0.0_dp)
      call transform_block(packed, quao%orbitals, quao%orbitals, quao%orbitals, &
                           quao%orbitals, ops%repulsion)
      call nuclear_repulsion_pairs(atomic_numbers, coordinates, ops%nuclear, error)
      if (error%has_error()) return
      ops%charges = real(atomic_numbers, dp)
      ops%atom_of = quao%atom_of(1:n)
      ops%n_core = n_core

      ! ---- both wave functions, resolved ------------------------------------
      call resolve_state(ops, densities%dm1, densities%dm2, shared, error)
      call resolve_state(ops, densities%dm1_zero, densities%dm2_zero, apart, error)
      if (error%has_error()) return

      residual = state_energy(shared) - densities%energy
      if (abs(residual) > TOL_ENERGY) then
         call error%set(ERROR_VALIDATION, "the resolution of E(Psi) into intra-atomic, "// &
                        "Coulombic and interference parts misses the energy of the "// &
                        "wave function by "//to_char(residual)//" hartree. It is a "// &
                        "regrouping of that energy over the quasi-atomic orbitals.")
         return
      end if
      residual = state_energy(apart) - densities%energy_zero
      if (abs(residual) > TOL_ENERGY) then
         call error%set(ERROR_VALIDATION, "the resolution of E(Psi0) misses the energy "// &
                        "of the no-sharing wave function by "//to_char(residual)// &
                        " hartree.")
         return
      end if
      ! Eq 5.9: with no electron shared there is nothing between two atoms but
      ! Coulombic interaction and the exchange that antisymmetry brings.
      if (maxval(abs(apart%interference)) > TOL_ENERGY) then
         call error%set(ERROR_VALIDATION, "the no-sharing wave function has "// &
                        to_char(maxval(abs(apart%interference)))//" hartree of "// &
                        "interference in an atom pair. A wave function built of "// &
                        "neutral atoms has none, so it was not projected in the "// &
                        "orbitals these density matrices are over.")
         return
      end if

      ! ---- the molecule-adapted orbitals, and atom by atom ------------------
      call adapted_atomic_orbitals(quao, overlap, n_atoms, adapted, &
                                   formation%adapted_overlap, error)
      if (error%has_error()) return

      allocate (offsets(n_atoms), counts(n_atoms))
      call atom_ao_blocks(mol, offsets, counts)
      allocate (formation%atom_steps(IEDA_N_PARTS, IEDA_N_SHELLS, IEDA_N_STEPS, n_atoms))
      allocate (formation%free_energy(n_atoms), solved(n_atoms))
      ! From the molecule's resolution, not from the one-atom expression the
      ! steps below are built from, so that the two agreeing is a statement.
      formation%quasi_atom_energy = [(sum(apart%intra(:, :, a)), a=1, n_atoms)]
      formation%free_overlap = 1.0_dp
      n_solved = 0
      allocate (formation%atom_charges(n_atoms))
      formation%atom_charges = 0
      if (allocated(counted_by%charges)) formation%atom_charges = counted_by%charges

      do a = 1, n_atoms
         mine = pack([(i, i=1, n)], quao%atom_of(1:n) == a)
         m = size(mine)
         n_core_a = count(mine <= n_core)
         valence_of = mine(n_core_a + 1:m) - n_core
         charge = ops%charges(a)
         dm1_a = densities%dm1_zero(valence_of, valence_of)
         dm2_a = densities%dm2_zero(valence_of, valence_of, valence_of, valence_of)

         ! The quasi-atom of Psi0 over its own orbitals. `resolve_state`
         ! reached the same number through the molecule's loops.
         in_quao = intra_atomic_parts(ops%kinetic(mine, mine), &
                                      ops%attraction(mine, mine, a), &
                                      ops%repulsion(mine, mine, mine, mine), n_core_a, &
                                      charge, dm1_a, dm2_a)
         if (maxval(abs(in_quao - apart%intra(:, :, a))) > TOL_ENERGY) then
            call error%set(ERROR_VALIDATION, "atom "//to_char(a)//"'s energy in the "// &
                           "no-sharing wave function comes out differently from the "// &
                           "one-atom expression and from the molecule's resolution, "// &
                           "by "//to_char(maxval(abs(in_quao - apart%intra(:, :, a))))// &
                           " hartree.")
            return
         end if

         ! The same expression over the molecule-adapted orbitals, eq 5.17.
         mine_c = adapted(:, mine)
         allocate (work(n_ao, m), kin_a(m, m), att_a(m, m))
         call pic_gemm(kinetic_ao, mine_c, work)
         call pic_gemm(mine_c, work, kin_a, transa="T")
         own_field = attraction_ao(:, :, a)
         call pic_gemm(own_field, mine_c, work)
         call pic_gemm(mine_c, work, att_a, transa="T")
         call transform_block(packed, mine_c, mine_c, mine_c, mine_c, eri_a)
         in_adapted = intra_atomic_parts(kin_a, att_a, eri_a, n_core_a, charge, dm1_a, dm2_a)
         deallocate (kin_a, att_a, eri_a)

         bare_nucleus = formation%atom_charges(a) /= 0
         if (bare_nucleus) then
            ! No electron in Psi0 and none in the free atom, so there is
            ! nothing to promote, modify or exclude.
            if (formation%atom_charges(a) /= atomic_numbers(a) .or. m == 0 .or. &
                maxval(abs(dm1_a)) > TOL_ENERGY) then
               call error%set(ERROR_VALIDATION, "atom "//to_char(a)//" was to be measured "// &
                              "against a bare nucleus, and it has electrons free or in "// &
                              "the no-sharing wave function.")
               return
            end if
            formation%free_energy(a) = 0.0_dp
            formation%atom_steps(:, :, :, a) = 0.0_dp
            deallocate (work)
            cycle
         end if

         ! The free atom, solved once for each element in each basis.
         call mol%atom_subset(a, atom_mol, error)
         if (error%has_error()) return
         k = find_solved(solved, n_solved, atomic_numbers(a), atom_mol)
         if (k == 0) then
            n_solved = n_solved + 1
            k = n_solved
            call provider%solve(atom_mol, atomic_numbers(a), solved(k)%atom, error)
            if (error%has_error()) return
            solved(k)%bas = atom_mol%bas
            solved(k)%env = atom_mol%env
            solved(k)%cartesian = atom_mol%cartesian
         end if
         call atom_mol%destroy()
         associate (free => solved(k)%atom)
            if (free%cartesian .and. .not. mol%cartesian .and. .not. allocated(to_wide)) then
               ! The molecule's functions written in their Cartesian form,
               ! which holds the free atom's: where the two sets of orbitals
               ! have an overlap.
               call cartesian_form(mol, wide, to_wide, error)
               if (error%has_error()) return
               call wide%overlap(wide_overlap)
               allocate (wide_offsets(n_atoms), wide_counts(n_atoms))
               call atom_ao_blocks(wide, wide_offsets, wide_counts)
            end if
            n_free = counts(a)
            if (free%cartesian .and. .not. mol%cartesian) n_free = wide_counts(a)
            call check_free_atom(free, a, n_core_a, m - n_core_a, n_free, error)
            if (error%has_error()) return

            ! The free atom's orbitals given this atom's hybridisation, and
            ! Psi0's density matrices put on them: eq 5.20.
            allocate (cross(m, m), half(n_free, m))
            if (free%cartesian .and. .not. mol%cartesian) then
               own_rows = wide_overlap(wide_offsets(a) + 1:wide_offsets(a) + n_free, :)
               allocate (carried(wide%nao, m))
               call pic_gemm(to_wide, mine_c, carried)
               call pic_gemm(own_rows, carried, half)
               deallocate (carried)
            else
               own_rows = overlap(offsets(a) + 1:offsets(a) + counts(a), :)
               call pic_gemm(own_rows, mine_c, half)
            end if
            call pic_gemm(free%orbitals, half, cross, transa="T")
            call free_atom_hybrids(cross, n_core_a, rotation, this_smallest, error)
            if (error%has_error()) then
               call error%add_context("atom "//to_char(a))
               return
            end if
            formation%free_overlap = min(formation%free_overlap, this_smallest)
            call rotate_integrals(rotation, free%kinetic, free%attraction, &
                                  free%repulsion, kin_f, att_f, eri_f)
            promoted = intra_atomic_parts(kin_f, att_f, eri_f, n_core_a, charge, &
                                          dm1_a, dm2_a)
            deallocate (cross, half, rotation, kin_f, att_f, eri_f, work)

            formation%free_energy(a) = free%energy
            formation%atom_steps(:, :, IEDA_ROW_PROMOTION, a) = promoted - free%parts
            formation%atom_steps(:, :, IEDA_ROW_ORBITAL, a) = in_adapted - promoted
            formation%atom_steps(:, :, IEDA_ROW_EXCLUSION, a) = in_quao - in_adapted
         end associate
      end do

      ! ---- the table ---------------------------------------------------------
      formation%rows = 0.0_dp
      do k = 1, IEDA_N_STEPS
         formation%rows(:, k) = columns(sum(formation%atom_steps(:, :, k, :), dim=3))
      end do
      ! No kinetic part: the kinetic slot of the Coulombic array is zero.
      coulomb_apart = 0.5_dp*(sum(apart%coulomb) + sum(apart%nuclear) + sum(apart%exchange))
      formation%rows(IEDA_ENERGY_COLUMN, IEDA_ROW_COULOMB) = coulomb_apart
      formation%rows(IEDA_POTENTIAL_COLUMN, IEDA_ROW_COULOMB) = coulomb_apart
      formation%rows(:, IEDA_ROW_SHARING_INTRA) = &
         columns(sum(shared%intra - apart%intra, dim=3))
      formation%rows(IEDA_ENERGY_COLUMN, IEDA_ROW_SHARING_COULOMB) = &
         0.5_dp*(sum(shared%coulomb) + sum(shared%nuclear)) - coulomb_apart
      formation%rows(IEDA_POTENTIAL_COLUMN, IEDA_ROW_SHARING_COULOMB) = &
         formation%rows(IEDA_ENERGY_COLUMN, IEDA_ROW_SHARING_COULOMB)
      formation%rows(IEDA_KINETIC_COLUMN, IEDA_ROW_INTERFERENCE) = &
         0.5_dp*sum(shared%interference(IEDA_KINETIC, :, :))
      formation%rows(IEDA_POTENTIAL_COLUMN, IEDA_ROW_INTERFERENCE) = &
         0.5_dp*(sum(shared%interference(IEDA_NUCLEAR, :, :)) &
                 + sum(shared%interference(IEDA_REPULSION, :, :)) + sum(shared%exchange))
      formation%rows(IEDA_ENERGY_COLUMN, IEDA_ROW_INTERFERENCE) = &
         formation%rows(IEDA_KINETIC_COLUMN, IEDA_ROW_INTERFERENCE) &
         + formation%rows(IEDA_POTENTIAL_COLUMN, IEDA_ROW_INTERFERENCE)

      formation%no_sharing = sum(formation%rows(:, IEDA_ROW_PROMOTION:IEDA_ROW_COULOMB), dim=2)
      formation%sharing = sum(formation%rows(:, IEDA_ROW_SHARING_INTRA:IEDA_ROW_INTERFERENCE), &
                              dim=2)
      formation%formation = formation%no_sharing + formation%sharing
      formation%energy = densities%energy
      formation%energy_no_sharing = densities%energy_zero
      formation%s_squared = max(densities%s_squared, 0.0_dp)
      formation%neutral_weight = densities%neutral_weight
      formation%free_atom = provider%describe()

      residual = formation%formation(IEDA_ENERGY_COLUMN) &
                 - (densities%energy - sum(formation%free_energy))
      if (abs(residual) > TOL_ENERGY) then
         call error%set(ERROR_VALIDATION, "the seven contributions miss the energy of "// &
                        "formation by "//to_char(residual)//" hartree, so a free atom "// &
                        "or a step between it and its quasi-atom was not accounted "// &
                        "for consistently.")
         return
      end if
      residual = formation%no_sharing(IEDA_ENERGY_COLUMN) &
                 - (densities%energy_zero - sum(formation%free_energy))
      if (abs(residual) > TOL_ENERGY) then
         call error%set(ERROR_VALIDATION, "the four no-sharing contributions miss "// &
                        "E(Psi0) less the free atoms by "//to_char(residual)// &
                        " hartree.")
         return
      end if
      formation%available = .true.
   end subroutine resolve_formation

   pure function columns(parts) result(row)
      !! (E, T, V) of a set of parts by shell
      real(dp), intent(in) :: parts(IEDA_N_PARTS, IEDA_N_SHELLS)
      real(dp) :: row(IEDA_N_COLUMNS)

      row(IEDA_KINETIC_COLUMN) = sum(parts(IEDA_KINETIC, :))
      row(IEDA_POTENTIAL_COLUMN) = sum(parts(IEDA_NUCLEAR, :)) + sum(parts(IEDA_REPULSION, :))
      row(IEDA_ENERGY_COLUMN) = row(IEDA_KINETIC_COLUMN) + row(IEDA_POTENTIAL_COLUMN)
   end function columns

   pure function find_solved(solved, n_solved, atomic_number, atom_mol) result(found)
      !! Position of a free atom already solved for this element and basis, or 0
      type(solved_atom_t), intent(in) :: solved(:)
      integer, intent(in) :: n_solved, atomic_number
      type(czt_molecule_t), intent(in) :: atom_mol
      integer :: found

      integer :: i

      found = 0
      do i = 1, n_solved
         if (solved(i)%atom%atomic_number /= atomic_number) cycle
         if (solved(i)%cartesian .neqv. atom_mol%cartesian) cycle
         if (size(solved(i)%bas, 2) /= size(atom_mol%bas, 2)) cycle
         if (size(solved(i)%env) /= size(atom_mol%env)) cycle
         if (any(solved(i)%bas /= atom_mol%bas)) cycle
         if (any(solved(i)%env /= atom_mol%env)) cycle
         found = i
         return
      end do
   end function find_solved

   subroutine check_free_atom(free, atom, n_core, n_valence, n_functions, error)
      !! Whether a provider's free atom is one this atom can be measured against
      type(free_atom_t), intent(in) :: free
      integer, intent(in) :: atom, n_core, n_valence, n_functions
      type(error_t), intent(inout) :: error

      integer :: m

      if (error%has_error()) return
      m = n_core + n_valence
      if (free%n_core /= n_core .or. free%n_valence /= n_valence) then
         call error%set(ERROR_VALIDATION, "the free atom for atom "//to_char(atom)// &
                        " has "//to_char(free%n_core)//" core and "// &
                        to_char(free%n_valence)//" valence orbitals, and the atom in "// &
                        "the molecule "//to_char(n_core)//" and "//to_char(n_valence)//".")
         return
      end if
      if (.not. allocated(free%orbitals) .or. .not. allocated(free%kinetic) .or. &
          .not. allocated(free%attraction) .or. .not. allocated(free%repulsion)) then
         call error%set(ERROR_VALIDATION, "the free atom for atom "//to_char(atom)// &
                        " came without its orbitals or the integrals over them.")
         return
      end if
      if (size(free%orbitals, 1) /= n_functions .or. size(free%orbitals, 2) /= m .or. &
          size(free%kinetic, 1) /= m .or. size(free%attraction, 1) /= m .or. &
          size(free%repulsion, 1) /= m) then
         call error%set(ERROR_VALIDATION, "the free atom for atom "//to_char(atom)// &
                        " is not in the functions that atom brings to the molecule, "// &
                        "or its integrals are not over its orbitals.")
         return
      end if
      if (abs(sum(free%parts) - free%energy) > TOL_ENERGY) then
         call error%set(ERROR_VALIDATION, "the free atom for atom "//to_char(atom)// &
                        " has parts that do not sum to its energy, by "// &
                        to_char(sum(free%parts) - free%energy)//" hartree.")
         return
      end if
   end subroutine check_free_atom

   subroutine rotate_integrals(rotation, kinetic, attraction, repulsion, kinetic_out, &
                               attraction_out, repulsion_out)
      !! Carry integrals from a set of orbitals to a rotation of the set
      !!
      !! New orbital `a` is `sum_alpha old_alpha rotation(alpha, a)`.
      real(dp), intent(in) :: rotation(:, :)           !! (m, m)
      real(dp), intent(in) :: kinetic(:, :), attraction(:, :)
      real(dp), intent(in) :: repulsion(:, :, :, :)
      real(dp), allocatable, intent(out) :: kinetic_out(:, :), attraction_out(:, :)
      real(dp), allocatable, intent(out) :: repulsion_out(:, :, :, :)

      real(dp), allocatable :: work(:, :), cur(:, :, :, :), nxt(:, :, :, :)
      integer :: m, p, q, r, s, t, step

      m = size(rotation, 1)
      allocate (work(m, m), kinetic_out(m, m), attraction_out(m, m))
      call pic_gemm(kinetic, rotation, work)
      call pic_gemm(rotation, work, kinetic_out, transa="T")
      call pic_gemm(attraction, rotation, work)
      call pic_gemm(rotation, work, attraction_out, transa="T")

      ! One index at a time: contract the first, then cycle the indices so the
      ! next one is first. Four turns bring them back in order.
      allocate (cur(m, m, m, m), nxt(m, m, m, m))
      cur = repulsion
      do step = 1, 4
         nxt = 0.0_dp
         do s = 1, m
            do r = 1, m
               do q = 1, m
                  do t = 1, m
                     do p = 1, m
                        nxt(q, r, s, p) = nxt(q, r, s, p) + rotation(t, p)*cur(t, q, r, s)
                     end do
                  end do
               end do
            end do
         end do
         cur = nxt
      end do
      call move_alloc(cur, repulsion_out)
   end subroutine rotate_integrals

   subroutine inverse_square_root(matrix, root, error)
      !! `A^(-1/2)` of a small symmetric positive definite matrix
      real(dp), intent(in) :: matrix(:, :)
      real(dp), allocatable, intent(out) :: root(:, :)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: vectors(:, :), values(:), scaled(:, :)
      integer :: n, i, info

      if (error%has_error()) return
      n = size(matrix, 1)
      allocate (vectors(n, n), values(n), scaled(n, n), root(n, n))
      vectors = matrix
      call pic_syev(vectors, values, jobz="V", uplo="U", info=info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "a metric could not be diagonalized (info = "// &
                        to_char(info)//").")
         return
      end if
      if (values(1) < MIN_SINGULAR**2) then
         call error%set(ERROR_VALIDATION, "a set of orbitals is close to linearly "// &
                        "dependent (smallest metric eigenvalue "//to_char(values(1))//").")
         return
      end if
      do i = 1, n
         scaled(:, i) = vectors(:, i)/sqrt(values(i))
      end do
      call pic_gemm(scaled, vectors, root, transb="T")
   end subroutine inverse_square_root

   subroutine orthogonal_factor(matrix, factor, smallest, error)
      !! The orthogonal matrix closest to a square one: `M (M^T M)^(-1/2)`
      !!
      !! The orthogonal factor of the polar decomposition, the same matrix as
      !! `(M M^T)^(-1/2) M`. Refused when `M` is close to singular, where the
      !! factor stops being determined by `M`.
      real(dp), intent(in) :: matrix(:, :)      !! (n, n)
      real(dp), allocatable, intent(out) :: factor(:, :)
      real(dp), intent(out) :: smallest
         !! The smallest singular value of `matrix`
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: gram(:, :), values(:), scaled(:, :), root(:, :)
      integer :: n, i, info

      smallest = 0.0_dp
      if (error%has_error()) return
      n = size(matrix, 1)
      allocate (gram(n, n), values(n), scaled(n, n), root(n, n), factor(n, n))
      call pic_gemm(matrix, matrix, gram, transa="T")
      call pic_syev(gram, values, jobz="V", uplo="U", info=info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "an overlap could not be diagonalized "// &
                        "(info = "//to_char(info)//").")
         return
      end if
      smallest = sqrt(max(values(1), 0.0_dp))
      if (smallest < MIN_SINGULAR) then
         call error%set(ERROR_VALIDATION, "two sets of orbitals that should correspond "// &
                        "one to one overlap by only "//to_char(smallest)//" in their "// &
                        "worst direction.")
         return
      end if
      do i = 1, n
         scaled(:, i) = gram(:, i)/sqrt(values(i))
      end do
      call pic_gemm(scaled, gram, root, transb="T")
      call pic_gemm(matrix, root, factor)
      ! Orthogonal by construction; this catches a factor built from a
      ! transposed Gram matrix, which is orthogonal only for a normal `M`.
      call pic_gemm(factor, factor, gram, transa="T")
      do i = 1, n
         gram(i, i) = gram(i, i) - 1.0_dp
      end do
      if (maxval(abs(gram)) > TOL_ORTHONORMAL) then
         call error%set(ERROR_VALIDATION, "an orthogonal factor came out not "// &
                        "orthogonal, by "//to_char(maxval(abs(gram)))//".")
         return
      end if
   end subroutine orthogonal_factor

   subroutine print_formation_resolution(formation, element_symbols)
      !! The paper's Tables 1, 5 and 6 for this molecule, in millihartree
      type(ieda_formation_t), intent(in) :: formation
      character(len=*), intent(in) :: element_symbols(:)

      character(len=200) :: line
      character(len=12) :: label
      real(dp) :: total(IEDA_N_PARTS, IEDA_N_SHELLS), merged(IEDA_N_COLUMNS)
      integer :: a, k, shell, n_atoms

      if (.not. formation%available) return
      n_atoms = size(formation%free_energy)

      call logger%info("")
      call logger%info("  resolution of the energy of formation")
      call logger%info("     Del Angel Cruz, Gordon, Ruedenberg, J. Am. Chem. Soc. 147, "// &
                       "42262 (2025), Table 1")
      call logger%info("     free atoms: "//formation%free_atom)
      if (allocated(formation%atom_charges)) then
         do a = 1, n_atoms
            if (formation%atom_charges(a) == 0) cycle
            call logger%info("     atom "//to_char(a)//" ("// &
                             trim(adjustl(element_symbols(a)))//") as a bare nucleus")
         end do
      end if
      call logger%info("")
      call logger%info("       interaction                                      E"// &
                       "            T            V")
      call logger%info("     quasi-atom adaptations, no sharing")
      call table_row("configurational promotion", formation%rows(:, IEDA_ROW_PROMOTION), .true.)
      call table_row("orbital modification", formation%rows(:, IEDA_ROW_ORBITAL), .true.)
      call logger%info("     quasi-atoms in the molecule, no sharing")
      call table_row("antisymmetry exclusion", formation%rows(:, IEDA_ROW_EXCLUSION), .true.)
      call table_row("Coulombic interaction", formation%rows(:, IEDA_ROW_COULOMB), .false.)
      call logger%info("     electron sharing between quasi-atoms")
      call table_row("intra-atomic energy change", &
                     formation%rows(:, IEDA_ROW_SHARING_INTRA), .true.)
      call table_row("Coulombic interaction change", &
                     formation%rows(:, IEDA_ROW_SHARING_COULOMB), .false.)
      merged = formation%rows(:, IEDA_ROW_SHARING_INTRA) &
               + formation%rows(:, IEDA_ROW_SHARING_COULOMB)
      call table_row("   the two together", merged, .true.)
      call table_row("interference", formation%rows(:, IEDA_ROW_INTERFERENCE), .true.)
      call logger%info("")
      call table_row("no sharing, Psi0 less the free atoms", formation%no_sharing, .true.)
      call table_row("sharing, Psi less Psi0", formation%sharing, .true.)
      call table_row("energy of formation", formation%formation, .true.)
      call logger%info("     millihartree")

      call logger%info("")
      write (line, "(4x,a28,f18.10,a)") "E(Psi)", formation%energy, " hartree"
      call logger%info(trim(line))
      write (line, "(4x,a28,f18.10,a)") "E(Psi0)", formation%energy_no_sharing, " hartree"
      call logger%info(trim(line))
      write (line, "(4x,a28,f18.10,a)") "free atoms", sum(formation%free_energy), " hartree"
      call logger%info(trim(line))
      ! Eq 6.3. Two only where the wave function and the free atoms are both
      ! variationally optimised and the geometry is the equilibrium one.
      if (abs(formation%formation(IEDA_KINETIC_COLUMN)) > KINETIC_FLOOR) then
         write (line, "(4x,a28,f12.4,a)") "virial ratio of formation", &
            -formation%formation(IEDA_POTENTIAL_COLUMN) &
            /formation%formation(IEDA_KINETIC_COLUMN), &
            "   -V/T, 2 at a variational minimum (eq 6.3)"
         call logger%info(trim(line))
      end if
      write (line, "(4x,a28,f12.4)") "QUAO on its adapted orbital", formation%adapted_overlap
      call logger%info(trim(line)//"   smallest singular value of the overlap")
      write (line, "(4x,a28,f12.4)") "free atom on adapted orbital", formation%free_overlap
      call logger%info(trim(line)//"   smallest singular value of the overlap")

      call logger%info("")
      call logger%info("  intra-atomic adaptation, free atom to quasi-atom of Psi0 "// &
                       "(Table 5)")
      call logger%info("    atom      step                               E            T"// &
                       "            V       V(n-e)       V(e-e)")
      do a = 1, n_atoms
         write (label, "(a,i0)") trim(adjustl(element_symbols(a)))//" ", a
         total = 0.0_dp
         do k = 1, IEDA_N_STEPS
            call step_row(label, step_title(k), formation%atom_steps(:, :, k, a))
            total = total + formation%atom_steps(:, :, k, a)
            label = ""
         end do
         call step_row(label, "free atom to quasi-atom", total)
      end do
      call logger%info("     millihartree")

      ! Table 6: only worth printing where there is a core to tell apart.
      if (any(abs(formation%atom_steps(:, IEDA_CORE_VALENCE:IEDA_CORE, :, :)) > 0.0_dp)) then
         call logger%info("")
         call logger%info("  the same by shell (Table 6)")
         call logger%info("    atom      step                    shell                    E"// &
                          "            T       V(n-e)       V(e-e)")
         do a = 1, n_atoms
            if (.not. any(abs(formation%atom_steps(:, IEDA_CORE_VALENCE:IEDA_CORE, :, a)) &
                          > 0.0_dp)) cycle
            write (label, "(a,i0)") trim(adjustl(element_symbols(a)))//" ", a
            do k = 1, IEDA_N_STEPS
               do shell = 1, IEDA_N_SHELLS
                  write (line, "(4x,a10,a24,a14,4f13.3)") label(1:10), step_title(k), &
                     shell_title(shell), &
                     shown(sum(formation%atom_steps(:, shell, k, a))), &
                     shown(formation%atom_steps(IEDA_KINETIC, shell, k, a)), &
                     shown(formation%atom_steps(IEDA_NUCLEAR, shell, k, a)), &
                     shown(formation%atom_steps(IEDA_REPULSION, shell, k, a))
                  call logger%info(trim(line))
                  label = ""
               end do
            end do
         end do
         call logger%info("     millihartree")
      end if

   contains

      subroutine table_row(title, row, has_kinetic)
         !! One line of Table 1
         character(len=*), intent(in) :: title
         real(dp), intent(in) :: row(IEDA_N_COLUMNS)
         logical, intent(in) :: has_kinetic

         character(len=200) :: text
         character(len=38) :: name

         ! Assigned to a fixed length first: `a38` on a shorter string pads on
         ! the left and the names would end up flush right.
         name = title
         if (has_kinetic) then
            write (text, "(7x,a38,3f13.3)") name, shown(row)
         else
            write (text, "(7x,a38,f13.3,13x,f13.3)") name, &
               shown(row(IEDA_ENERGY_COLUMN)), shown(row(IEDA_POTENTIAL_COLUMN))
         end if
         call logger%info(trim(text))
      end subroutine table_row

      subroutine step_row(atom_label, title, parts)
         !! One line of Table 5
         character(len=*), intent(in) :: atom_label, title
         real(dp), intent(in) :: parts(IEDA_N_PARTS, IEDA_N_SHELLS)

         character(len=200) :: text
         character(len=10) :: atom_name
         character(len=24) :: name
         real(dp) :: row(IEDA_N_COLUMNS)

         atom_name = atom_label
         name = title
         row = columns(parts)
         write (text, "(4x,a10,a24,5f13.3)") atom_name, name, shown(row), &
            shown(sum(parts(IEDA_NUCLEAR, :))), shown(sum(parts(IEDA_REPULSION, :)))
         call logger%info(trim(text))
      end subroutine step_row

   end subroutine print_formation_resolution

   pure function step_title(step) result(title)
      !! The printed name of an intra-atomic step
      integer, intent(in) :: step
      character(len=24) :: title

      select case (step)
      case (IEDA_ROW_PROMOTION)
         title = "promotion"
      case (IEDA_ROW_ORBITAL)
         title = "orbital modification"
      case (IEDA_ROW_EXCLUSION)
         title = "exclusion"
      case default
         title = "unknown"
      end select
   end function step_title

   elemental function shown(value) result(printed)
      !! A hartree value in millihartree, with what rounds to zero made zero
      !!
      !! Three decimals are printed, so anything under half a microhartree is
      !! a zero, and a negative one would be printed with its sign.
      real(dp), intent(in) :: value
      real(dp) :: printed

      printed = value*TO_MILLIHARTREE
      if (abs(printed) < PRINTED_ZERO) printed = 0.0_dp
   end function shown

   pure function shell_title(shell) result(title)
      !! The printed name of a shell
      integer, intent(in) :: shell
      character(len=14) :: title

      select case (shell)
      case (IEDA_VALENCE)
         title = "valence"
      case (IEDA_CORE_VALENCE)
         title = "core-valence"
      case (IEDA_CORE)
         title = "core"
      case default
         title = "unknown"
      end select
   end function shell_title

end module mqc_czt_ieda_formation
