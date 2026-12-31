!! Bonding analysis on a converged wave function
module mqc_czt_bonding
   !! One entry point that takes a converged set of molecular orbitals and
   !! produces the quasi-atomic bonding picture: atomic populations and charges,
   !! then every orbital pair worth reporting with its bond order, its kinetic
   !! bond order and what kind of orbital each end is.
   !!
   !! The pipeline itself lives in `mqc_aambs`, `mqc_czt_quao` and
   !! `mqc_czt_quao_report`. What is here is the assembly: which spaces to
   !! build, in what order, and what to hand to the report.
   !!
   !! **This is a Hartree-Fock analysis unless a correlated density is passed.**
   !! `quasi_atomic_orbitals` accepts one, through `occupations`; without it
   !! what is analysed is the reference determinant, closed shell or, with a
   !! `multiplicity` above one, restricted open shell.
   use pic_types, only: dp, int64
   use pic_blas_interfaces, only: pic_gemm
   use pic_io, only: to_char
   use pic_logger, only: logger => global_logger
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_aambs, only: aambs_dimensions, aambs_dimensions_t, aambs_element_counts, &
                        aambs_set_hamiltonian, aambs_set_name, &
                        aambs_correlating_set, AAMBS_HAMILTONIAN_SFX2C1E
   use mqc_czt_correlating, only: correlating_result_t, &
                                  quasi_atomic_correlating_orbitals, &
                                  summarize_correlating, print_correlating_report
   use mqc_quao_correlating_types, only: quao_correlating_t
   use mqc_czt_integrals, only: czt_molecule_t, mixed_basis_overlap, subshell_layout
   use mqc_czt_quao, only: build_aambs_molecule, build_correlating_molecule, &
                           mo_aambs_overlap, &
                           valence_virtual_orbitals, vvo_result_t, &
                           aambs_atom_ranges, quasi_atomic_orbitals, &
                           quao_result_t, orient_quasi_atomic_orbitals, &
                           kinetic_bond_orders
   use mqc_czt_core_space, only: core_shells_t, projected_orbitals_t, core_trial_t, &
                                 core_departure_t, pick_core_orbitals, &
                                 select_core_orbitals, check_core_space, &
                                 CORE_FROM_DENSITY, CORE_FROM_VALENCE_SHELL, &
                                 CORE_FROM_ACTIVE_SPACE, CORE_UNMOVED
   use mqc_elements, only: core_orbital_count
   use mqc_czt_confinement, only: confinement_t, measure_confinement, &
                                  check_confinement, report_confinement
   use mqc_czt_lone_pair_space, only: atomic_claims_t, settled_partition_t, &
                                      settle_partition, rests_on_convergence
   use mqc_physical_constants, only: HARTREE_TO_KCALMOL
   use mqc_timing, only: timing_report_t
   use mqc_czt_atomic_guess, only: free_atom_energies
   use mqc_czt_casci, only: active_space_integrals, run_czt_casci, run_czt_ormas_ci, &
                            casci_result_t
   use mqc_rdm, only: active_space_rdms, rdm_energy, spin_squared, spin_square_of_density
   use mqc_determinants, only: link_table_t, build_link_table, n_strings
   use mqc_ci_transform, only: string_rotation_matrix, transform_ci_vector, &
                               rotation_is_orthogonal, orthogonality_defect, &
                               scatter_restricted_ci, gather_restricted_ci, &
                               rotation_stays_within, transform_restricted_ci, &
                               MAX_RECTANGLE
   use mqc_ormas_space, only: ormas_space_t, describes_a_cas
   use mqc_davidson, only: tall_store
   use mqc_ormas_memory, only: ormas_memory_t, plan_ormas_memory
   use mqc_ormas_partition, only: leaves_the_space
   use mqc_ormas_ci, only: ormas_density_matrices
   use mqc_czt_ieda, only: kinetic_decomposition, print_kinetic_decomposition, &
                           nuclear_attraction_per_atom, quao_nuclear_attraction, &
                           nuclear_decomposition, print_nuclear_decomposition, &
                           combine_quao_sets, quao_interference, kinetic_total, &
                           quao_eris, two_electron_decomposition, &
                           print_two_electron_decomposition, &
                           nuclear_repulsion_pairs, print_total_decomposition, &
                           print_interatomic_split, screened_nucleus_split, &
                           project_no_sharing, project_no_sharing_restricted, &
                           active_cumulant, quao_projection, transform_cumulant
   use mqc_czt_ieda_formation, only: valence_densities_t, resolve_formation, free_atom_basis_t, &
                                     print_formation_resolution
   use mqc_czt_free_atom, only: free_atom_provider_t
   use mqc_czt_mcscf_free_atom, only: free_atom_kind, make_free_atom_provider, &
                                      check_mcscf_free_atoms, FREE_ATOM_UHF
   use mqc_ieda_formation_types, only: ieda_formation_t
   use mqc_czt_quao_report, only: quao_labels_t, label_quasi_atomic_orbitals, &
                                  print_quao_report, build_quao_rows, quao_type_name
   use mqc_cube_config, only: cube_config_t, CUBE_NONE, CUBE_OCCUPIED, CUBE_ALL, &
                              CUBE_LISTED
   use mqc_czt_cube, only: cube_grid_t, build_cube_grid, orbitals_on_grid, &
                           write_cube, write_cube_orbitals, cube_square_norm, &
                           orbitals_per_pass, fix_orbital_phase, &
                           MAX_ORBITALS_PER_FILE_BYTES
   use mqc_czt_molden, only: write_molden
   use mqc_quao_rows, only: quao_rows_t
   implicit none
   private

   public :: run_quao_analysis
   public :: solve_in_partition   ! For the unit tests
   public :: choose_partition     ! For the unit tests
   public :: check_quao_request
   public :: quao_request_t
   public :: check_complete_valence_space
   public :: refuse_resolved_restriction
   public :: BONDING_NONE, BONDING_GMS_QUAO
   public :: NO_SHARING_CI_TRANSFORM, NO_SHARING_CI_RESOLVE
   public :: bonding_analysis_kind
   public :: bonding_analysis_name
   public :: no_sharing_ci_kind
   public :: valence_wavefunction_t

   integer, parameter :: BONDING_NONE = 0
   integer, parameter :: BONDING_GMS_QUAO = 1
      !! The Ruedenberg quasi-atomic analysis, with labels and thresholds chosen
      !! to reproduce GAMESS's, against which it was validated. Named for that
      !! reference rather than the papers, because only the underlying
      !! quantities are defined in the papers.

   real(dp), parameter :: SUM_RULE_TOL = 1.0e-6_dp
      !! The population analysis must account for every electron. Loose next to
      !! the others because it is a sum over the whole molecule, so it carries
      !! the rounding of every term in it.

   real(dp), parameter :: SPAN_TOL = 1.0e-6_dp
      !! How far the valence virtual space may fall short of spanning what the
      !! minimal basis asks for before the analysis is refused.

   real(dp), parameter :: BALANCE_TOL = 1.0e-8_dp
      !! A decomposition has to add back up to the thing it decomposed. Tighter
      !! than the sum rule above: these compare a handful of terms rather than a
      !! sum over the molecule.

   real(dp), parameter :: CUBE_OCCUPIED_MIN = 0.4_dp
      !! Occupation at which `cube.orbitals = "occupied"` starts to include an
      !! orbital. The same line the report draws between a partly occupied
      !! orbital and an empty one.

   real(dp), parameter :: SPIN_TOL = 0.05_dp
      !! How far `<S^2>` of a wave function may sit from `S(S+1)` before the
      !! no-sharing analysis takes it to have another spin. The next value up
      !! is at least two away.

   real(dp), parameter :: OCCUPATION_FLOOR = 1.0e-14_dp
      !! Occupations below this contribute nothing and are skipped, which also
      !! keeps them out of divisions.

   real(dp), parameter :: FULL_TOL = 1.0e-8_dp
      !! How far a natural occupation may sit from two for its orbital to be one
      !! that every determinant holds full.
   ! Rounding leaves 1e-15 and the fullest orbital with a hole in it, water's
   ! lone pair, 1.3e-6.

   real(dp), parameter :: UNRESTRICTED = 2.0e-4_dp
      !! Hartree. What the complete space's Hamiltonian may put outside a
      !! restricted space for its state to be one of the complete space.
   ! Half converged orbitals put some there: 5.7e-5 at the most at a gradient
   ! of 1e-6 (water with three holes), 4.7e-7 at 1e-8. The least met of a
   ! state the windows did take something from is 7.8e-4 (HF at 3.4
   ! Angstrom). The energy missed is of the order of its square.
   integer(int64), parameter :: MAX_COMPLETE_PRODUCT = 20000000_int64
      !! Determinants of a complete space past which that is not asked: one
      !! product with its Hamiltonian. A CAS(14,14) has 11.8 million.
   real(dp), parameter :: RESOLVED = 1.0e-11_dp
      !! Residual norm of a CI solved again in another partition, which is the
      !! one the optimisation left it with

   integer, parameter :: NO_SHARING_CI_TRANSFORM = 0
      !! Carry a CI vector into the quasi-atomic basis rather than solving
      !! there: the one the calculation already converged if it is over the
      !! full valence space, and otherwise one solved here in the molecular
      !! orbital basis. The default.
   integer, parameter :: NO_SHARING_CI_RESOLVE = 1
      !! Solve it again, in the quasi-atomic basis.

   type :: valence_wavefunction_t
      !! A multiconfigurational wave function the calculation already converged
      !!
      !! Offered to the no-sharing analysis so that it need not converge its own
      !! when the two would be the same wave function. Whether they are is
      !! decided by `inherit_valence_ci`, not by the caller: the analysis is
      !! defined on the *full valence* space.
      !!
      !! `ci` and `orbitals` belong together -- the coefficients are over
      !! determinants of those orbitals, in that order.
      real(dp), allocatable :: ci(:, :)
         !! (n_alpha_strings, n_beta_strings). Left unallocated by a restricted
         !! space, which carries `ci_flat` and `ormas` instead.
      real(dp), allocatable :: ci_flat(:)
         !! The coefficients of an occupation-restricted space, whose
         !! determinants are not a rectangle. Analysed as it stands when the
         !! localization was confined to the subspaces. Otherwise the rotation
         !! carries the wave function *out* of its own space, and it is written
         !! out over the complete one first -- see `scatter_restricted_ci`.
      type(ormas_space_t) :: ormas
         !! The partition `ci_flat` is addressed by
      real(dp), allocatable :: orbitals(:, :)   !! (n_ao, n_active)
      integer :: n_inactive = 0
      integer :: n_active = 0
      integer :: n_alpha = 0
      integer :: n_beta = 0
      real(dp) :: energy = 0.0_dp
         !! What the calculation reported for it. The transformed vector has to
         !! reproduce this against the quasi-atomic Hamiltonian, which is what
         !! makes accepting the offer safe.
      logical :: atomic_lone_pairs = .false.
         !! The orbitals were optimised with every lone pair held to one atom
   end type valence_wavefunction_t

   type :: quao_request_t
      !! What a bonding analysis is asked for, as `run_quao_analysis` takes it
      character(len=:), allocatable :: minimal_basis   !! Unallocated is the default set
      logical :: energy_decomposition = .false.
      logical :: no_sharing = .false.
      logical :: adaptation_split = .false.
      character(len=:), allocatable :: no_sharing_ci   !! Unallocated is the default route
      character(len=:), allocatable :: free_atom       !! Unallocated is the default one
      integer :: multiplicity = 1
      integer, allocatable :: atom_charges(:)
         !! (n_atoms), unallocated where the deck gives none
   contains
      procedure :: destroy => quao_request_destroy
   end type quao_request_t

contains

   subroutine quao_request_destroy(this)
      !! Give back the names and the charges
      class(quao_request_t), intent(inout) :: this

      if (allocated(this%minimal_basis)) deallocate (this%minimal_basis)
      if (allocated(this%no_sharing_ci)) deallocate (this%no_sharing_ci)
      if (allocated(this%free_atom)) deallocate (this%free_atom)
      if (allocated(this%atom_charges)) deallocate (this%atom_charges)
   end subroutine quao_request_destroy

   pure function bonding_analysis_kind(name) result(kind)
      !! Parse a deck's `properties.bonding_analysis` value
      character(len=*), intent(in) :: name
      integer :: kind

      select case (trim(adjustl(name)))
      case ("", "none")
         kind = BONDING_NONE
      case ("gms_quao", "quao")
         kind = BONDING_GMS_QUAO
      case default
         kind = -1
      end select
   end function bonding_analysis_kind

   pure function bonding_analysis_name(kind) result(name)
      !! The spelling a deck would use, for messages
      integer, intent(in) :: kind
      character(len=:), allocatable :: name

      select case (kind)
      case (BONDING_GMS_QUAO)
         name = "gms_quao"
      case default
         name = "none"
      end select
   end function bonding_analysis_name

   pure function no_sharing_ci_kind(name) result(kind)
      !! Parse a deck's `properties.bonding_analysis.no_sharing_ci` value
      !!
      !! Returns `-1` for anything else, which the caller refuses. The schema
      !! catches a misspelling before a deck reaches here, but a caller through
      !! the C or Python interface never passes through the schema.
      character(len=*), intent(in) :: name
      integer :: kind

      select case (trim(adjustl(name)))
      case ("", "transform")
         kind = NO_SHARING_CI_TRANSFORM
      case ("resolve")
         kind = NO_SHARING_CI_RESOLVE
      case default
         kind = -1
      end select
   end function no_sharing_ci_kind

   subroutine run_quao_analysis(mol, atomic_numbers, element_symbols, coordinates, &
                                orbitals, n_electrons, error, verbose, threshold, &
                                occupations, active_orbitals, active_dm1, active_dm2, &
                                reference_energy, energy_decomposition, no_sharing, &
                                no_sharing_ci, valence_wavefunction, &
                                restrict_localization, atom_energy, &
                                free_atom_energy, pair_energy, pair_classical, &
                                formation_energy, max_sweeps, rows, cube, cube_stem, &
                                minimal_basis, correlating, adaptation_split, &
                                formation_table, free_atom_provider, &
                                correlating_summary, atom_populations, molden, free_atom, &
                                multiplicity, atom_charges, reference_orbitals)
      !! The quasi-atomic bonding analysis, start to finish
      ! TODO(mqc): the dummy arguments are interrupted by local declarations --
      ! `aambs` through `labels` sit between `occupations` and `active_orbitals`
      ! -- so the interface cannot be read off the top of the declaration block.
      type(czt_molecule_t), intent(in) :: mol
      integer, intent(in) :: atomic_numbers(:)
      character(len=*), intent(in) :: element_symbols(:)
      real(dp), intent(in) :: coordinates(:, :)     !! (3, natm), Bohr
      real(dp), intent(in) :: orbitals(:, :)        !! Converged, (n_ao, n_mo)
      integer, intent(in) :: n_electrons
      type(error_t), intent(inout) :: error
      logical, intent(in), optional :: verbose
         !! Print the tables. Absent prints them. Off computes the same rows and
         !! the same decomposition, and says nothing.
      real(dp), intent(in), optional :: threshold
         !! kcal/mol. Pairs whose kinetic bond order is weaker are counted and
         !! not printed.
      real(dp), intent(in), optional :: occupations(:)
         !! (n_mo) occupation of each orbital, which must then be a *natural*
         !! orbital -- the density has to be diagonal in the basis given for
         !! these numbers to be its whole content.
         !!
         !! Absent means the reference determinant: two electrons in each of the
         !! first `n_occupied` orbitals. Present is what a correlated wave
         !! function supplies, and is the only difference between analysing one
         !! and analysing the other.

      type(czt_molecule_t) :: aambs
      type(aambs_dimensions_t) :: dims
      type(error_t) :: cube_error, molden_error
      type(vvo_result_t) :: vvo
      type(quao_result_t) :: quao
      type(quao_labels_t) :: labels
      real(dp), intent(in), optional :: active_orbitals(:, :)
         !! (n_ao, n_active), the orbitals `active_dm2` is expressed in. These
         !! are the optimised active orbitals, not the natural ones the rest of
         !! the analysis runs on: the two-particle density belongs to the basis
         !! it was computed in, and is projected from there.
      real(dp), intent(in), optional :: active_dm1(:, :)
      real(dp), intent(in), optional :: active_dm2(:, :, :, :)
         !! Present together with the two above, or not at all. Their presence
         !! is what makes the energy decomposition correlated rather than a
         !! single-determinant one.
      real(dp), intent(in), optional :: reference_energy
         !! The energy the calculation reported, to check the decomposition
         !! against. Required for a correlated wave function and optional
         !! otherwise: the reference built here from the orbitals is a
         !! determinant expression, so it is the energy of the wave function
         !! only when the wave function is a determinant. Passing the CI energy
         !! is what keeps the correlated case checked rather than trusted.
      logical, intent(in), optional :: energy_decomposition
         !! Resolve the energy onto atoms and atom pairs. Off by default on
         !! cost: the two-electron term needs the dense `n_ao^4` integral array,
         !! where the bonding tables need only one-electron integrals.
      logical, intent(in), optional :: no_sharing
         !! Run the no-sharing analysis, which needs a full valence CI expanded
         !! over the quasi-atomic orbitals and projects it. Off by default
         !! because that CI is factorial in the valence shell -- ethane is
         !! eleven million determinants and benzene is out of reach.
      character(len=*), intent(in), optional :: no_sharing_ci
         !! How that expansion is obtained: `"transform"`, the default, or
         !! `"resolve"`. See `no_sharing_analysis`.
      logical, intent(in), optional :: restrict_localization
         !! Confine the localization to the wave function's
         !! occupation-restricted subspaces, so no rotation mixes two of them.
         !! Off by default: the constraint costs atomic character, and buys only
         !! the ability to keep a restricted wave function in its own space,
         !! which matters when writing it out over the complete one will not fit.
      integer, intent(in), optional :: max_sweeps
         !! Sweep limit for the orientation; its own default when absent
      type(valence_wavefunction_t), intent(in), optional, target :: valence_wavefunction
         !! A converged multiconfigurational wave function to use instead of
         !! solving one, if it happens to be over the full valence space. Its
         !! suitability is checked here rather than asserted by the caller, and
         !! an unsuitable one costs nothing but a line saying so.
      real(dp), intent(out), optional, allocatable :: atom_energy(:)
      real(dp), intent(out), optional, allocatable :: free_atom_energy(:)
      real(dp), intent(out), optional, allocatable :: pair_energy(:, :)
      real(dp), intent(out), optional, allocatable :: pair_classical(:, :)
      real(dp), intent(out), optional :: formation_energy
         !! The decomposition, for a caller that wants the numbers rather than
         !! the tables. Left unallocated when the energy decomposition did not
         !! run, which is what distinguishes "not asked for" from "came out
         !! zero". `free_atom_energy` is unallocated on its own, and
         !! `formation_energy` zero, for a charged molecule with no
         !! `atom_charges`: there are atoms and pairs, and no free atoms to
         !! measure them against.
         !!
         !! `pair_energy` and `pair_classical` carry the full pair energy in
         !! both (A,B) and (B,A), as everything in the decomposition does, so
         !! the total is `sum(atom_energy) + 0.5*sum(pair_energy)`.
      type(quao_rows_t), intent(out), optional :: rows
         !! The bonds and delocalization tables and the atom-pair sums, in
         !! this calculation's atom numbering. Empty when the analysis failed
         !! before the orbitals were labelled.
      type(cube_config_t), intent(in), optional :: cube
         !! Which quasi-atomic orbitals to write as Gaussian cube files, and on
         !! what grid. Absent, or with nothing selected, writes none. A failure
         !! writing them is reported and does not stop the analysis.
      character(len=*), intent(in), optional :: cube_stem
         !! What every cube and Molden file name starts with, directory
         !! included. Required with `cube` or `molden`; `cube%prefix` is not
         !! used here, so the caller decides where the files go.
      character(len=*), intent(in), optional :: minimal_basis
         !! Which free-atom minimal basis to project on, a file stem under
         !! `basis_sets/aambs/`. Absent is the table transcribed from GAMESS.
         !! It must have been made with the molecule's one-electron
         !! Hamiltonian; a mismatch is refused.
      type(correlating_result_t), intent(out), optional :: correlating
         !! The quasi-atomic correlating orbitals and the electrons they hold.
         !! Filled only when `occupations` is present and `minimal_basis` names
         !! a correlating basis; `n_orbitals` is zero otherwise.
      logical, intent(in), optional :: adaptation_split
         !! Resolve the energy of formation into the seven contributions of
         !! Del Angel Cruz, Gordon and Ruedenberg's Table 1, with the three
         !! intra-atomic adaptation steps on each atom. Runs the no-sharing
         !! wave function, whose density matrices it is built from, and not
         !! the atom and atom-pair tables of `energy_decomposition`. Off by
         !! default.
      type(ieda_formation_t), intent(out), optional :: formation_table
         !! That resolution. `available` is false when it was not asked for
         !! or did not complete.
      class(free_atom_provider_t), intent(in), optional :: free_atom_provider
         !! The free atom the adaptation split measures every atom against.
         !! Absent is the one `free_atom` names.
      type(quao_correlating_t), intent(out), optional :: correlating_summary
         !! What `correlating` holds, counted atom by atom and without the
         !! orbitals: what the report prints, for the result and the output
         !! file. `available` is false wherever `correlating` is empty.
      real(dp), intent(out), optional, allocatable :: atom_populations(:)
         !! (natm) the electrons on each atom, core included: the atoms table.
         !! For a correlated density they sum to the electrons in the
         !! quasi-atomic orbitals, which is the trace less what lies outside
         !! the valence space.
      logical, intent(in), optional :: molden
         !! Write the core and quasi-atomic orbitals to `<cube_stem>.molden`.
         !! As with the cubes, a failure is reported and does not stop the
         !! analysis.
      character(len=*), intent(in), optional :: free_atom
         !! The free atom by name, as `free_atom_kind` reads it: "uhf",
         !! "mcscf" or "mcscf_cartesian". Absent or blank is "uhf". Not used
         !! with `free_atom_provider`.
      integer, intent(in), optional :: multiplicity
         !! `2S+1`, one when absent. The full valence wave function is the
         !! lowest state of that spin, in the component `M_S = S`. Without
         !! `occupations` it also says what `orbitals` are: the doubly
         !! occupied ones first, then `multiplicity - 1` singly occupied ones,
         !! as `restricted_open_orbitals` returns them.
      integer, intent(in), optional :: atom_charges(:)
         !! (n_atoms) the charge each atom has free and in the no-sharing wave
         !! function. Absent is every atom neutral, or, for a charged molecule,
         !! no free atoms and no energy of formation. See `check_atom_charges`.
      real(dp), intent(in), optional :: reference_orbitals(:, :)
         !! (n_ao, n_mo) the canonical Hartree-Fock orbitals a correlated wave
         !! function started from, occupied ones first. With them the wave
         !! function's core is held to theirs and refused where it is another
         !! space; see `check_core_space`. Absent, it is not asked, which is
         !! right only where `orbitals` are those already.

      real(dp), allocatable :: s_mbs(:, :), mixed(:, :), projection(:, :)
      real(dp), allocatable :: valence_internal(:, :), kinetic(:, :)
      real(dp), allocatable :: kbo(:, :), interference(:, :), populations(:)
      real(dp), allocatable :: valence_density(:, :)
      real(dp), allocatable :: kin_intra(:), kin_inter(:, :)
      real(dp), allocatable :: v_atom_ao(:, :, :), v_atom_quao(:, :, :)
      real(dp), allocatable :: nuc_intra(:), nuc_inter(:, :)
      real(dp), allocatable :: full_interference(:, :), h_core(:, :), density_ao(:, :)
      type(quao_result_t) :: core_quao, full_quao, free_quao
      type(confinement_t) :: confinement
      type(quao_request_t) :: request
      type(free_atom_basis_t) :: counted_by
      real(dp) :: one_electron, reference, two_electron, total_energy
      real(dp), allocatable :: eri_ao(:, :, :, :), eri_quao(:, :, :, :)
      real(dp), allocatable :: two_intra(:), two_inter(:, :)
      real(dp), allocatable :: rep_inter(:, :), tot_intra(:), tot_inter(:, :)
      real(dp), allocatable :: s_ao(:, :), u_active(:, :)
      real(dp), allocatable :: cumulant(:, :, :, :), cumulant_quao(:, :, :, :)
      real(dp), allocatable :: filling(:), spin_density(:, :), cumulant_orbitals(:, :)
      logical :: correlated, want_energy, adopted, starved, restrict, open_determinant
      logical :: moved
      type(valence_wavefunction_t), target :: adapted
      type(valence_wavefunction_t), pointer :: converged
         !! `valence_wavefunction`, or what `choose_partition` made of it
      type(timing_report_t) :: clk
      integer :: ci_route
      integer, allocatable :: restriction(:)
      real(dp) :: span_deficit, formation
      real(dp), allocatable :: free_energy(:), adaptation(:)
      real(dp), allocatable :: nuc_coulomb(:, :), two_coulomb(:, :), classical(:, :)
      real(dp), allocatable :: nuc_core(:), nuc_val(:)
      type(valence_densities_t) :: valence_densities
      type(ieda_formation_t) :: resolution
      class(free_atom_provider_t), allocatable :: named_free_atoms
      character(len=:), allocatable :: atom_name, set_name
      logical :: want_split, want_no_sharing, has_free_atoms
      type(core_shells_t) :: core_shells
      type(projected_orbitals_t) :: analysed, started_from
      type(core_trial_t) :: trial
      type(core_departure_t) :: departure
      integer, allocatable :: val_off(:), val_n(:)
      integer, allocatable :: order(:), core_index(:), valence_index(:)
      real(dp), allocatable :: core_orbitals(:, :), core_density(:, :)
      real(dp), allocatable :: core_occupations(:)
      character(len=160) :: line
      character(len=16) :: gain_text, angle_text
      character(len=8) :: label
      integer :: natm, iatom, i, core, valence, unpaired, n_closed
      logical :: loud

      if (error%has_error()) return
      unpaired = 0
      if (present(multiplicity)) unpaired = multiplicity - 1
      ! An `intent(out)` scalar is undefined until it is written, and this one is
      ! written only where the decomposition runs. Defined here so a caller that
      ! reads it unconditionally reads a zero rather than a stack value.
      if (present(formation_energy)) formation_energy = 0.0_dp
      loud = .true.
      if (present(verbose)) loud = verbose
      natm = size(atomic_numbers)
      ! Everything the request alone decides, refused before anything is
      ! built. A caller with a deck in hand makes the same call before its
      ! SCF; this one is for the caller that did not.
      if (present(minimal_basis)) request%minimal_basis = minimal_basis
      if (present(energy_decomposition)) request%energy_decomposition = energy_decomposition
      if (present(no_sharing)) request%no_sharing = no_sharing
      if (present(no_sharing_ci)) request%no_sharing_ci = no_sharing_ci
      if (present(adaptation_split)) request%adaptation_split = adaptation_split
      if (present(free_atom)) request%free_atom = free_atom
      if (present(multiplicity)) request%multiplicity = multiplicity
      if (present(atom_charges)) request%atom_charges = atom_charges
      call check_quao_request(mol, atomic_numbers, n_electrons, request, error)
      call request%destroy()
      if (error%has_error()) return

      ! The dimensions first: they are pure counting, and the check above has
      ! already held them to what this can handle.
      call clk%start()
      call aambs_dimensions(atomic_numbers, n_electrons, dims, error, minimal_basis, &
                            multiplicity)
      if (error%has_error()) return

      ! What each orbital holds, where that is not two in every occupied one.
      open_determinant = unpaired > 0 .and. .not. present(occupations)
      n_closed = dims%n_occupied - unpaired
      if (present(occupations)) then
         filling = occupations
      else if (open_determinant) then
         allocate (filling(size(orbitals, 2)))
         filling = 0.0_dp
         filling(1:n_closed) = 2.0_dp
         filling(n_closed + 1:dims%n_occupied) = 1.0_dp
      end if

      call build_aambs_molecule(atomic_numbers, element_symbols, coordinates, aambs, &
                                error, minimal_basis)
      if (error%has_error()) return
      call aambs%overlap(s_mbs)
      call mixed_basis_overlap(mol, aambs, mixed, error)
      if (error%has_error()) return

      call mo_aambs_overlap(orbitals, mixed, s_mbs, projection, error)
      call valence_virtual_orbitals(orbitals, projection, dims, vvo, error)
      call aambs_atom_ranges(atomic_numbers, aambs, core_shells%offset, &
                             core_shells%count, val_off, val_n, error, minimal_basis)
      if (error%has_error()) return

      ! Whether the wave function's core is one: asked before it is looked for,
      ! so that a core the optimisation lost is refused as that.
      if (present(reference_orbitals) .and. dims%n_core > 0) then
         analysed%coefficients = orbitals
         analysed%projection = projection
         started_from%coefficients = reference_orbitals
         call mo_aambs_overlap(reference_orbitals, mixed, s_mbs, started_from%projection, &
                               error)
         call mol%overlap(s_ao)
         call propose_core(analysed, core_shells, dims, trial, occupations, &
                           valence_wavefunction, &
                           offers_valence_space(valence_wavefunction, dims, vvo%n_vvo, &
                                                n_electrons, size(orbitals, 1)))
         trial%n_frozen_default = core_orbital_count(atomic_numbers)
         call check_core_space(s_ao, started_from, analysed, core_shells, dims, trial, &
                               departure, error)
         deallocate (s_ao)
         if (error%has_error()) return
         if (loud) then
            write (line, "(a,es8.1,a)") "    core                        ", &
               departure%total, " of an orbital outside the Hartree-Fock core at most"
            call logger%info(trim(line))
         end if
      end if

      ! Which of the occupied orbitals are the chemical core. Not the first
      ! `n_core` of them: see `select_core_orbitals`.
      call select_core_orbitals(projection, core_shells, dims, core_index, &
                                valence_index, loud, error)
      if (error%has_error()) return
      core_orbitals = orbitals(:, core_index)
      if (open_determinant .and. any(core_index > n_closed)) then
         call error%set(ERROR_VALIDATION, "a singly occupied orbital is one of the "// &
                        "atoms' core orbitals. The analysis keeps the core doubly "// &
                        "occupied and cannot describe a hole in it.")
         return
      end if

      ! The valence-internal space: occupied orbitals that are not core,
      ! followed by the valence-virtual ones.
      allocate (valence_internal(size(orbitals, 1), dims%n_valocc + vvo%n_vvo))
      valence_internal(:, 1:dims%n_valocc) = orbitals(:, valence_index)
      valence_internal(:, dims%n_valocc + 1:) = vvo%orbitals

      ! **Unless the calculation already has a valence space, in which case use
      ! it.** The extraction above is the recipe for a wave function that does
      ! not span the valence shell, recovering the missing part by an SVD
      ! projection of the minimal-basis orbitals on the virtual ones.
      !
      ! A full valence MCSCF has no missing part: its active space *is* the
      ! valence space, and re-deriving one here would produce a different
      ! subspace of the same dimension, so the analysis would decompose a wave
      ! function the calculation never computed. GAMESS takes the same branch in
      ! `VVOS` (`vvos.src`; West, Schmidt, Gordon and Ruedenberg, J. Chem. Phys.
      ! 139, 234107 (2013)).
      call adopt_valence_space(valence_wavefunction, dims, vvo%n_vvo, n_electrons, &
                               valence_internal, loud, adopted)
      if (adopted .and. any(core_index /= [(i, i=1, dims%n_core)])) then
         ! The calculation's inactive orbitals are its core by construction,
         ! and they are the first `n_core` it handed over.
         call error%set(ERROR_VALIDATION, "the calculation's own valence space was "// &
                        "taken up, and its inactive orbitals are not the ones that "// &
                        "lie in the atoms' core shells. The wave function was not "// &
                        "optimised with the chemical core inactive.")
         return
      end if

      nullify (converged)
      if (present(valence_wavefunction)) converged => valence_wavefunction

      ! An occupation-restricted partition constrains the localization, and can
      ! only do so against the orbitals it was defined over, so it travels only
      ! when those orbitals were adopted above. No rotation may then cross a
      ! subspace, which is what keeps a restricted wave function invariant under
      ! the transformation.
      restrict = .false.
      if (present(restrict_localization)) restrict = restrict_localization
      if (restrict .and. adopted .and. present(valence_wavefunction)) then
         if (valence_wavefunction%ormas%n_subspaces > 1) then
            call choose_partition(mol, core_orbitals, valence_wavefunction, &
                                  atomic_claims_t(atomic_numbers, mixed, val_off, val_n), &
                                  loud, adapted, moved, restriction, error)
            if (error%has_error()) return
            if (moved) then
               converged => adapted
               valence_internal = adapted%orbitals
            end if
         end if
      end if

      ! The density in the valence-internal basis. For a reference determinant it
      ! is two on the occupied diagonal and zero elsewhere, which is what
      ! `quasi_atomic_orbitals` assumes when nothing is passed. For a correlated
      ! one it is neither diagonal nor idempotent, and has to be projected:
      !
      !     D_vi = W^T diag(n) W ,   W = C^T S V
      !
      ! with `V` the valence-internal orbitals and `C` the natural orbitals.
      ! **The projection is not optional even though the density is diagonal in
      ! `C`.** The valence-virtual orbitals are combinations of virtuals with
      ! *different* occupations, so the density restricted to this space has
      ! off-diagonal elements even when the full one does not. Reading
      ! occupations straight off the diagonal would silently drop them.
      if (allocated(filling)) then
         call project_density(mol, orbitals, filling, valence_internal, &
                              valence_density, error)
         if (error%has_error()) return
         if (allocated(restriction)) then
            call quasi_atomic_orbitals(atomic_numbers, valence_internal, dims%n_valocc, &
                                       mixed, val_off, val_n, quao, error, &
                                       valence_density=valence_density, &
                                       subspaces=restriction, starved=starved)
            if (error%has_error()) return
            if (starved) then
               ! The partition cannot give every atom an orbital. Not a fault:
               ! these subspaces are usually grouped by orbital energy, so one
               ! strong atom can win every slot. GAMESS stops here; this does
               ! not have to, because the unconstrained construction plus
               ! writing the wave function out over the complete space reaches
               ! the same answer.
               if (requests_no_sharing(no_sharing, adaptation_split)) then
                  call check_complete_valence_space(size(valence_internal, 2), &
                                                    valence_wavefunction%n_alpha, &
                                                    valence_wavefunction%n_beta, &
                                                    "its occupation-restricted "// &
                                                    "subspaces cannot give every atom "// &
                                                    "a quasi-atomic orbital, so the "// &
                                                    "localization cannot be confined "// &
                                                    "to them", error)
                  if (error%has_error()) return
               end if
               call logger%warning("  the occupation-restricted subspaces cannot "// &
                                   "give every atom a quasi-atomic orbital, so the "// &
                                   "localization is left unconstrained and the wave "// &
                                   "function is written out over the complete space "// &
                                   "instead")
               deallocate (restriction)
               call quasi_atomic_orbitals(atomic_numbers, valence_internal, &
                                          dims%n_valocc, mixed, val_off, val_n, quao, &
                                          error, valence_density=valence_density)
            else
               ! The same density in orbitals localized freely, which is what
               ! says how much the confinement took.
               call quasi_atomic_orbitals(atomic_numbers, valence_internal, &
                                          dims%n_valocc, mixed, val_off, val_n, free_quao, &
                                          error, valence_density=valence_density)
               if (sum(atomic_numbers) == n_electrons) then
                  call measure_confinement(quao, free_quao, &
                                           atomic_numbers - 2*core_shells%count, &
                                           confinement, error)
               end if
               if (error%has_error()) return
               call report_confinement(confinement, element_symbols, loud)
               call claim_the_whole_space(quao, free_quao, element_symbols)
            end if
         else
            call quasi_atomic_orbitals(atomic_numbers, valence_internal, dims%n_valocc, &
                                       mixed, val_off, val_n, quao, error, &
                                       valence_density=valence_density)
         end if
      else
         call quasi_atomic_orbitals(atomic_numbers, valence_internal, dims%n_valocc, &
                                    mixed, val_off, val_n, quao, error)
      end if
      call clk%lap("quasi-atomic orbitals")
      call orient_quasi_atomic_orbitals(quao, error, max_sweeps)
      if (error%has_error()) return
      if (quao%orientation_stalled) then
         write (gain_text, "(es8.1)") quao%orientation_gain
         write (angle_text, "(es8.1)") quao%orientation_angle
         call logger%warning("  the orientation reached its sweep limit with the functional "// &
                             "converged (largest gain per rotation "//trim(adjustl(gain_text))// &
                             ") but hybrids still turning by up to "// &
                             trim(adjustl(angle_text))//" rad; bond orders are "// &
                             "reliable, hybrid directions to that angle.")
      end if
      call clk%lap("orientation")

      ! Under sf-X2C-1e the kinetic energy of the picture the orbitals are in,
      ! which is not `mol%kinetic`.
      if (allocated(mol%relativistic_kinetic)) then
         kinetic = mol%relativistic_kinetic
      else
         call mol%kinetic(kinetic)
      end if
      call kinetic_bond_orders(quao, kinetic, kbo, error, interference)
      call label_quasi_atomic_orbitals(quao, mol, aambs, mixed, s_mbs, &
                                       atomic_numbers, coordinates, labels, error)
      if (error%has_error()) return
      if (present(cube)) then
         if (cube%selection /= CUBE_NONE) then
            ! Nothing after this depends on the files, so a failure here is
            ! reported and the analysis goes on to print its tables.
            if (.not. present(cube_stem)) then
               call cube_error%set(ERROR_VALIDATION, "cube output was requested "// &
                                   "without a file name stem to write it under")
            else
               call write_quao_cubes(mol, quao, labels, atomic_numbers, &
                                     element_symbols, coordinates, cube, cube_stem, &
                                     dims%n_core, cube_error)
            end if
            if (cube_error%has_error()) then
               call logger%warning("  cube files could not be written: "// &
                                   cube_error%get_message())
            end if
         end if
      end if
      if (present(molden)) then
         if (molden) then
            if (.not. present(cube_stem)) then
               call molden_error%set(ERROR_VALIDATION, "a Molden file was requested "// &
                                     "without a file name stem to write it under")
            else
               allocate (core_occupations(dims%n_core))
               core_occupations = 2.0_dp
               if (present(occupations)) core_occupations = occupations(core_index)
               call write_quao_molden(mol, quao, labels, element_symbols, core_orbitals, &
                                      core_occupations, trim(cube_stem)//".molden", &
                                      molden_error)
            end if
            if (molden_error%has_error()) then
               call logger%warning("  only the Molden file is missing, it could not "// &
                                   "be written: "//molden_error%get_message())
            end if
         end if
      end if
      if (present(rows)) then
         if (present(threshold)) then
            call build_quao_rows(quao, labels, interference, kbo, dims%n_core, natm, &
                                 threshold, rows)
         else
            call build_quao_rows(quao, labels, interference, kbo, dims%n_core, natm, &
                                 0.0_dp, rows)
         end if
      end if

      if (loud .or. present(atom_populations)) then
         ! Populations first. The core electrons are added back because the
         ! construction only ever sees the valence.
         allocate (populations(natm))
         populations = 0.0_dp
         do i = 1, quao%n_quao
            populations(quao%atom_of(i)) = populations(quao%atom_of(i)) &
                                           + quao%population_bond_order(i, i)
         end do
         if (allocated(filling) .and. dims%n_core > 0) then
            ! A correlated density's core orbitals hold what it puts in them,
            ! which is two only for a wave function that keeps them closed: a
            ! relaxed density's occupations are not bounded by two. Given to
            ! atoms through the core quasi-atomic orbitals, whose populations
            ! sum to the core's trace.
            allocate (core_density(dims%n_core, dims%n_core))
            core_density = 0.0_dp
            do i = 1, dims%n_core
               core_density(i, i) = filling(core_index(i))
            end do
            call quasi_atomic_orbitals(atomic_numbers, core_orbitals, dims%n_core, &
                                       mixed, core_shells%offset, core_shells%count, &
                                       core_quao, error, valence_density=core_density)
            if (error%has_error()) return
            do i = 1, core_quao%n_quao
               populations(core_quao%atom_of(i)) = populations(core_quao%atom_of(i)) &
                                                   + core_quao%population_bond_order(i, i)
            end do
            deallocate (core_density)
         else
            do iatom = 1, natm
               call aambs_element_counts(atomic_numbers(iatom), core, valence, error, &
                                         minimal_basis)
               if (error%has_error()) return
               populations(iatom) = populations(iatom) + 2.0_dp*real(core, dp)
            end do
         end if
         if (present(atom_populations)) atom_populations = populations
      end if

      if (loud) then
         call logger%info("")
         call logger%info("  ==== quasi-atomic bonding analysis "// &
                          "================================")
         call logger%info("")
         call logger%info("  atoms")
         call logger%info("     atom      population      charge")
         do iatom = 1, natm
            ! Into a fixed-width buffer rather than straight through an `i0`:
            ! the atom number is variable width, so writing it inline shifts
            ! every column right the moment a molecule has ten atoms.
            write (label, "(a,i0)") trim(adjustl(element_symbols(iatom)))//" ", iatom
            write (line, "(4x,a8,f13.6,f12.6)") label, populations(iatom), &
               real(atomic_numbers(iatom), dp) - populations(iatom)
            call logger%info(trim(line))
         end do
         write (line, "(4x,a8,f13.6)") "total   ", sum(populations)
         call logger%info(trim(line))

         ! **The populations need not sum to the electron count, and when they
         ! do not it is a statement about the analysis rather than an error.**
         ! The quasi-atomic orbitals span the occupied valence orbitals plus the
         ! valence-virtual ones, and nothing else. A reference determinant puts
         ! every valence electron inside that space, so the sum is exact. A
         ! correlated density does not: the valence-virtual orbitals are chosen
         ! to look like free-atom orbitals, not to be natural orbitals, so
         ! whatever occupation sits outside their span is not recovered.
         !
         ! It is small, and it is the measure of how much of the correlated wave
         ! function this analysis is describing. Printed rather than hidden.
         if (abs(sum(populations) - real(n_electrons, dp)) > SUM_RULE_TOL) then
            write (line, "(a,f10.6,a,i0,a)") &
               "    outside the valence space ", &
               real(n_electrons, dp) - sum(populations), " of ", n_electrons, &
               " electrons"
            call logger%info(trim(line))
         end if

         call print_quao_report(.true., quao, labels, interference, element_symbols, &
                                dims%n_core, kinetic_bond_order=kbo, &
                                threshold=threshold)

         ! The same interference matrix regrouped by atom rather than by orbital
         ! pair. Unscaled, so unlike the kinetic bond orders above these are
         ! energies and they add up to one -- the valence kinetic energy, since
         ! the core is not in this basis.
      end if

      ! What a correlated density holds outside the quasi-atomic span, assigned
      ! to atoms through the minimal basis's atomic correlating shells when it
      ! carries them. A set without them leaves the remainder as the line
      ! printed above, and a reference determinant has none to assign.
      if (present(occupations)) then
         call resolve_correlating_density(mol, atomic_numbers, element_symbols, &
                                          coordinates, orbitals, occupations, &
                                          core_orbitals, valence_internal, loud, error, &
                                          minimal_basis, correlating, &
                                          correlating_summary)
         if (error%has_error()) return
      end if

      ! Whether to decompose is the caller's request, and printing is separate:
      ! a quiet caller still gets the decomposition, it only goes unprinted.
      want_energy = .false.
      if (present(energy_decomposition)) want_energy = energy_decomposition
      want_no_sharing = .false.
      if (present(no_sharing)) want_no_sharing = no_sharing
      ! Asking for the no-sharing analysis is asking for the decomposition
      ! it is part of; refusing on a technicality would be unhelpful.
      if (want_no_sharing) want_energy = .true.
      ! The adaptation split is built from the no-sharing wave function's
      ! density matrices, so asking for it runs that analysis. It does **not**
      ! switch on the atom and atom-pair tables: those go through the dense
      ! `n_ao^4` integral array and the split needs only the packed one, a
      ! quarter of the size, which is the difference between ethane in the
      ! paper's basis fitting in memory and not.
      want_split = .false.
      if (present(adaptation_split)) want_split = adaptation_split
      ! Validated by `check_quao_request`, so a name it does not know never
      ! reaches here.
      ci_route = NO_SHARING_CI_TRANSFORM
      if (present(no_sharing_ci)) then
         if (len_trim(no_sharing_ci) > 0) ci_route = no_sharing_ci_kind(no_sharing_ci)
      end if

      if (want_energy .or. want_split) then
         ! The decomposition needs the core, which the bonding analysis above
         ! does not: it carries most of the kinetic energy and most of the
         ! nuclear attraction, and without it the totals below would sum to a
         ! number nothing else in the calculation knows. Built by the same
         ! construction, handed the core orbitals and the core minimal-basis
         ! ranges. Left unoriented deliberately -- see `quao_interference`.
         if (dims%n_core > 0) then
            call quasi_atomic_orbitals(atomic_numbers, core_orbitals, &
                                       dims%n_core, mixed, core_shells%offset, &
                                       core_shells%count, core_quao, error)
            if (error%has_error()) return
            call combine_quao_sets(core_quao, quao, full_quao, error)
         else
            full_quao = quao
         end if
         if (error%has_error()) return
      end if

      if (want_energy) then
         call quao_interference(full_quao, kinetic, full_interference, error)
         if (error%has_error()) return
         call kinetic_decomposition(full_quao, full_interference, natm, kin_intra, &
                                    kin_inter, error)
         if (error%has_error()) return
         if (loud) call print_kinetic_decomposition(kin_intra, kin_inter, element_symbols)

         ! The other half of the one-electron energy. Split by which nucleus is
         ! attracting, so a term carries three atomic labels rather than two and
         ! an atom's density sitting in a foreign nuclear field becomes an
         ! interaction between that pair rather than a property of one atom.
         call nuclear_attraction_per_atom(mol, atomic_numbers, coordinates, v_atom_ao, error)
         if (error%has_error()) return
         call quao_nuclear_attraction(full_quao, v_atom_ao, v_atom_quao, error)
         if (error%has_error()) return
         call nuclear_decomposition(full_quao, full_quao%population_bond_order, &
                                    v_atom_quao, natm, nuc_intra, nuc_inter, error, &
                                    coulomb=nuc_coulomb)
         if (error%has_error()) return
         if (loud) call print_nuclear_decomposition(nuc_intra, nuc_inter, element_symbols)

         ! A valence electron does not see the bare nucleus but one screened by
         ! the core, so its attraction to its own nucleus is divided in the
         ! ratio of the two charges. Pure relabelling: the shares must add back
         ! to the term they came from, which is asserted here because a split
         ! that quietly lost part of it would still print two plausible columns.
         call screened_nucleus_split(full_quao, full_quao%population_bond_order, &
                                     v_atom_quao, dims%n_core, atomic_numbers, natm, &
                                     nuc_core, nuc_val, error, minimal_basis)
         if (error%has_error()) return
         if (maxval(abs(nuc_core + nuc_val - nuc_intra)) > BALANCE_TOL) then
            call error%set(ERROR_VALIDATION, "the screened-nucleus split does not sum "// &
                           "back to the own-nucleus attraction it divides, so the two "// &
                           "charge fractions do not add to one.")
            return
         end if
         if (loud) call logger%info("     own nucleus, by charge      to core     to valence")
         do iatom = 1, natm
            write (label, "(a,i0)") trim(adjustl(element_symbols(iatom)))//" ", iatom
            write (line, "(4x,a8,18x,2f14.3)") label, &
               nuc_core(iatom)*1000.0_dp, nuc_val(iatom)*1000.0_dp
            if (loud) call logger%info(trim(line))
         end do

         ! The two-electron energy, where a term carries four atomic labels
         ! rather than three and both a bra and a ket distribution can be spread
         ! across two atoms at once.
         call mol%eris(eri_ao)
         call quao_eris(full_quao, eri_ao, eri_quao, error)
         if (error%has_error()) return

         ! What correlation adds. The determinant expression below is evaluated
         ! over the whole quasi-atomic basis whatever the wave function; the
         ! cumulant is the part no determinant can produce, it is zero unless
         ! all four of its indices are active, and it is carried here from the
         ! orbitals it was computed in rather than from the natural ones.
         ! Singly occupied orbitals bring one too: the expression pairs every
         ! electron with one of the other spin.
         correlated = (present(active_dm2) .and. present(active_dm1) .and. &
                       present(active_orbitals)) .or. open_determinant
         if (correlated) then
            call mol%overlap(s_ao)
            if (open_determinant) then
               cumulant_orbitals = orbitals(:, n_closed + 1:dims%n_occupied)
            else
               cumulant_orbitals = active_orbitals
            end if
            call quao_projection(full_quao, s_ao, cumulant_orbitals, u_active, &
                                 span_deficit, error)
            if (error%has_error()) return
            ! The active orbitals are not quite inside the span -- they were
            ! optimised to lower an energy, the valence-virtual ones to look
            ! atomic. Reported for the same reason the population shortfall is.
            if (span_deficit > SPAN_TOL) then
               write (line, "(a,es10.2)") &
                  "    active orbitals outside the quasi-atomic span ", span_deficit
               if (loud) call logger%info(trim(line))
            end if
            if (open_determinant) then
               call high_spin_cumulant(unpaired, cumulant)
            else
               call active_cumulant(active_dm1, active_dm2, cumulant)
            end if
            call transform_cumulant(u_active, cumulant, cumulant_quao, error)
            if (error%has_error()) return
            call two_electron_decomposition(full_quao, full_quao%population_bond_order, &
                                            eri_quao, natm, two_intra, two_inter, &
                                            two_electron, error, cumulant=cumulant_quao, &
                                            coulomb=two_coulomb)
         else
            call two_electron_decomposition(full_quao, full_quao%population_bond_order, &
                                            eri_quao, natm, two_intra, two_inter, &
                                            two_electron, error, coulomb=two_coulomb)
         end if
         if (error%has_error()) return
         if (loud) call print_two_electron_decomposition(two_intra, two_inter, element_symbols)

         ! **The check the whole thing exists to pass**, further down: the energy
         ! the decomposition arrives at against the energy of the same wave
         ! function computed in the atomic-orbital basis, with nothing
         ! quasi-atomic anywhere in it. For a reference determinant the two are
         ! equal to rounding; for a correlated density the difference is the
         ! occupation living outside the valence-virtual span, which is a
         ! statement about the analysis rather than an error and so is printed.
         !
         ! The nuclear repulsion needs no decomposing -- it is a sum over pairs
         ! already -- so adding it in the same convention resolves the whole
         ! energy into atoms and pairs with nothing left outside.
         call nuclear_repulsion_pairs(atomic_numbers, coordinates, rep_inter, error)
         if (error%has_error()) return
         allocate (tot_intra(natm), tot_inter(natm, natm))
         tot_intra = kin_intra + nuc_intra + two_intra
         tot_inter = kin_inter + nuc_inter + two_inter + rep_inter
         if (loud) call print_total_decomposition(tot_intra, tot_inter, element_symbols)

         ! Everything an electrostatic model could account for: each atom's
         ! density in the other's nuclear field, the repulsion of their two
         ! charge clouds, and the repulsion of their nuclei. The rest is
         ! interference, and the kinetic contribution is entirely interference
         ! by construction -- two orbitals on different atoms is what the word
         ! means.
         allocate (classical(natm, natm))
         classical = nuc_coulomb + two_coulomb + rep_inter
         if (loud) call print_interatomic_split(tot_inter, classical, element_symbols)

         ! The atoms as they would be on their own. Subtracting them turns a
         ! table of large numbers into the energy of formation: what it costs to
         ! prepare each atom in the shape the molecule needs, against what the
         ! pairs give back.
         !
         ! Which free atoms a charged molecule comes apart into is the deck's
         ! to say. Neutral ones would put the electron it has lost, an
         ! ionisation energy, into the number.
         has_free_atoms = sum(atomic_numbers) == n_electrons .or. present(atom_charges)
         if (has_free_atoms) then
            call free_atom_energies(mol, free_energy, error)
            if (error%has_error()) return
            if (present(atom_charges)) then
               where (atom_charges /= 0) free_energy = 0.0_dp
            end if
            allocate (adaptation(natm))
            adaptation = tot_intra - free_energy
            formation = sum(adaptation) + 0.5_dp*sum(tot_inter)
            if (loud) call print_formation(adaptation, free_energy, tot_intra, tot_inter, &
                                           element_symbols, formation)
         else
            call logger%warning("  no energy of formation for a molecule with a charge "// &
                                "of "//to_char(sum(atomic_numbers) - n_electrons)//": "// &
                                missing_free_atoms(atomic_numbers, n_electrons)// &
                                " The atom and atom-pair energies do not depend on it.")
         end if

         ! Handed out here rather than at the end of the routine, so a caller
         ! that asked for the decomposition gets it even if the no-sharing CI it
         ! also asked for turns out to be unaffordable.
         if (present(atom_energy)) atom_energy = tot_intra
         if (present(free_atom_energy) .and. has_free_atoms) free_atom_energy = free_energy
         if (present(pair_energy)) pair_energy = tot_inter
         if (present(pair_classical)) pair_classical = classical
         if (present(formation_energy) .and. has_free_atoms) formation_energy = formation

         ! What the molecule would be if the atoms shared electrons without ever
         ! lending them. Last, because it is a separate calculation rather than
         ! a rearrangement of this one.
         if (want_no_sharing) then
            call clk%lap("energy decomposition")
            if (confinement%available) then
               call check_confinement(confinement, element_symbols, &
                                      valence_wavefunction%ormas%min_electrons, &
                                      valence_wavefunction%ormas%max_electrons, error)
               if (error%has_error()) return
            end if
            if (want_split) then
               call no_sharing_analysis(mol, full_quao, quao, dims%n_core, &
                                        atomic_numbers, natm, &
                                        core_orbitals, valence_internal, &
                                        ci_route, unpaired, error, converged, &
                                        densities=valence_densities, &
                                        minimal_basis=minimal_basis, &
                                        atom_charges=atom_charges)
            else
               call no_sharing_analysis(mol, full_quao, quao, dims%n_core, &
                                        atomic_numbers, natm, &
                                        core_orbitals, valence_internal, &
                                        ci_route, unpaired, error, converged, &
                                        minimal_basis=minimal_basis, &
                                        atom_charges=atom_charges)
            end if
            if (error%has_error()) return
            call clk%lap("no-sharing wave function")
         end if

         ! Subtracting a constant from every atomic term cannot change what the
         ! pieces sum to, so this must equal the total less the free atoms. It
         ! catches a free-atom energy landing on the wrong atom, which nothing
         ! else here would notice.
         if (has_free_atoms) then
            if (abs(formation - (kinetic_total(tot_intra, tot_inter) - sum(free_energy))) &
                > BALANCE_TOL) then
               call error%set(ERROR_VALIDATION, "the energy of formation does not match "// &
                              "the total less the free atoms, so the atomic references "// &
                              "were not subtracted from the atoms they belong to.")
               return
            end if
         end if

         one_electron = kinetic_total(kin_intra, kin_inter) + &
                        kinetic_total(nuc_intra, nuc_inter)
         call mol%core_hamiltonian(h_core)
         call one_electron_reference(orbitals, dims%n_occupied, filling, &
                                     h_core, density_ao, reference)
         if (open_determinant) then
            allocate (spin_density(size(orbitals, 1), size(orbitals, 1)))
            call pic_gemm(cumulant_orbitals, cumulant_orbitals, spin_density, transb="T")
         end if
         total_energy = one_electron + two_electron + mol%nuclear_repulsion()
         ! The reference built from the orbitals is a determinant expression and
         ! describes a correlated wave function not at all, so for one of those
         ! the energy the calculation reported is what the decomposition is held
         ! against instead. Either way it is a number reached without any of
         ! this arithmetic, which is the whole point of comparing.
         if (correlated .and. .not. open_determinant &
             .and. .not. present(reference_energy)) then
            call error%set(ERROR_VALIDATION, "a correlated energy decomposition was "// &
                           "asked for without the energy to check it against. The "// &
                           "reference built here assumes a single determinant and "// &
                           "would disagree by the whole correlation energy.")
            return
         end if
         if (present(reference_energy)) then
            reference = reference_energy
         else
            reference = reference + two_electron_reference(density_ao, eri_ao, spin_density) + &
                        mol%nuclear_repulsion()
         end if

         if (loud) call logger%info("")
         write (line, "(4x,a30,f16.6,a)") "one-electron", one_electron, " hartree"
         if (loud) call logger%info(trim(line))
         write (line, "(4x,a30,f16.6,a)") "two-electron", two_electron, " hartree"
         if (loud) call logger%info(trim(line))
         write (line, "(4x,a30,f16.6,a)") "nuclear repulsion", &
            mol%nuclear_repulsion(), " hartree"
         if (loud) call logger%info(trim(line))
         write (line, "(4x,a30,f16.6,a)") "total", total_energy, " hartree"
         if (loud) call logger%info(trim(line))
         if (present(reference_energy)) then
            write (line, "(4x,a30,f16.6,a)") "reported by the calculation", reference, &
               " hartree"
         else
            write (line, "(4x,a30,f16.6,a)") "from the orbitals directly", reference, &
               " hartree"
         end if
         if (loud) call logger%info(trim(line))
         if (abs(kinetic_total(tot_intra, tot_inter) - total_energy) > BALANCE_TOL) then
            call error%set(ERROR_VALIDATION, "the atom and atom-pair table does not "// &
                           "sum to the total energy, so the four contributions were "// &
                           "not accumulated consistently.")
            return
         end if
         if (abs(total_energy - reference) > BALANCE_TOL) then
            write (line, "(4x,a30,f16.6,a)") "outside the quasi-atomic span", &
               reference - total_energy, " hartree"
            if (loud) call logger%info(trim(line))
         end if

         ! Two diagnostics saying whether to believe the tables above. The
         ! atomic character is how much of each orbital stayed on its own atom,
         ! one when the orbitals are exactly free-atom ones. The gap is the
         ! separation the valence-virtual selection cut through; **anything
         ! narrow means the valence space was not cleanly separable and the
         ! whole analysis is on sand.**
         if (loud) call logger%info("")
         write (line, "(a,f8.4,a,i0,a)") "    atomic character   ", &
            quao%atomic_character, "   (", quao%sweeps, " refinement sweeps)"
         if (loud) call logger%info(trim(line))
         write (line, "(a,f8.4,a,f8.4)") "    valence gap        ", &
            vvo%smallest_retained, "   against rejected ", vvo%largest_rejected
         if (loud) call logger%info(trim(line))

         ! Per orbital as well as averaged, because the average cannot tell every
         ! orbital being mediocre from a few being poor.
         if (allocated(quao%character_of)) then
            if (loud) call logger%info("")
            if (loud) call logger%info("    atomic character per orbital, worst first")
            call sort_ascending(quao%character_of, order)
            do i = 1, min(size(order), 12)
               write (line, "(a,i4,a,a,i0,a,f9.4)") "      orbital ", order(i), &
                  "  on ", trim(adjustl(element_symbols(quao%atom_of(order(i))))), &
                  quao%atom_of(order(i)), "   ", quao%character_of(order(i))
               if (loud) call logger%info(trim(line))
            end do
            if (size(order) > 12) then
               write (line, "(a,i0,a)") "      (", size(order) - 12, " better ones not shown)"
               if (loud) call logger%info(trim(line))
            end if
            deallocate (order)
         end if
         if (loud) call logger%info("")
         if (allocated(populations)) deallocate (populations)
      end if

      ! Section 5 of the paper: the energy of formation resolved into what
      ! each atom pays to become its quasi-atom and what sharing returns.
      if (want_split) then
         if (.not. want_no_sharing) then
            ! Not already run with the tables above.
            if (confinement%available) then
               call check_confinement(confinement, element_symbols, &
                                      valence_wavefunction%ormas%min_electrons, &
                                      valence_wavefunction%ormas%max_electrons, error)
               if (error%has_error()) return
            end if
            call no_sharing_analysis(mol, full_quao, quao, dims%n_core, &
                                     atomic_numbers, natm, &
                                     core_orbitals, valence_internal, &
                                     ci_route, unpaired, error, converged, &
                                     densities=valence_densities, &
                                     minimal_basis=minimal_basis, &
                                     atom_charges=atom_charges)
            if (error%has_error()) return
            call clk%lap("no-sharing wave function")
         end if
         if (present(minimal_basis)) counted_by%minimal_basis = minimal_basis
         if (present(atom_charges)) counted_by%charges = atom_charges
         ! The one place the free atom is chosen. `resolve_formation` takes any
         ! provider and never learns which it was handed. The default one
         ! counts its shells in the set the molecule's orbitals were built on.
         if (present(free_atom_provider)) then
            call resolve_formation(mol, atomic_numbers, coordinates, full_quao, &
                                   dims%n_core, valence_densities, &
                                   free_atom_provider, counted_by, resolution, error)
         else
            atom_name = ""
            if (present(free_atom)) atom_name = free_atom
            set_name = ""
            if (present(minimal_basis)) set_name = minimal_basis
            call make_free_atom_provider(atom_name, set_name, named_free_atoms, error)
            if (error%has_error()) return
            call resolve_formation(mol, atomic_numbers, coordinates, full_quao, &
                                   dims%n_core, valence_densities, &
                                   named_free_atoms, counted_by, resolution, error)
         end if
         call counted_by%destroy()
         if (error%has_error()) return
         if (loud) then
            call print_formation_resolution(resolution, element_symbols)
            if (resolution%available .and. departure%total > CORE_UNMOVED) then
               write (line, "(a,es8.1,a)") "    core: ", departure%total, &
                  " of an orbital lies outside the Hartree-Fock core. Rows that involve "// &
                  "the core"
               call logger%info(trim(line))
               call logger%info("    are not comparable with those of a frozen-core table.")
            end if
         end if
         if (present(formation_table)) formation_table = resolution
         call clk%lap("formation resolution")
      end if

      call clk%finish()
      call clk%report("quasi-atomic analysis", loud)

      call aambs%destroy()
      deallocate (s_mbs, mixed, projection, valence_internal, kinetic, kbo)
      deallocate (interference, val_off, val_n)
      call core_shells%destroy()
      call analysed%destroy()
      call started_from%destroy()
      call trial%destroy()
      call confinement%destroy()
   end subroutine run_quao_analysis

   subroutine write_quao_cubes(mol, quao, labels, atomic_numbers, element_symbols, &
                               coordinates, cube, stem, n_core, error)
      !! Write the selected quasi-atomic orbitals as Gaussian cube files
      !!
      !! One file per orbital, `<stem>_<number>_<element><atom>_<type>.cube`.
      !! The number is the one the printed report and the JSON rows give the
      !! orbital -- 1-based, core orbitals counted -- and the atom is 0-based as
      !! an atom is everywhere else in a deck. The orbital type is the report's
      !! name for it. The sign
      !! of an orbital is arbitrary; each is flipped so its largest coefficient
      !! is positive, which makes the files repeatable.
      !!
      !! The second comment line of every file carries the integral of the
      !! squared orbital over the box, which is one up to the grid's resolution
      !! and what shows a margin too small or a spacing too coarse.
      type(czt_molecule_t), intent(in) :: mol
      type(quao_result_t), intent(in) :: quao
      type(quao_labels_t), intent(in) :: labels
      integer, intent(in) :: atomic_numbers(:)
      character(len=*), intent(in) :: element_symbols(:)
      real(dp), intent(in) :: coordinates(:, :)   !! (3, natm), Bohr
      type(cube_config_t), intent(in) :: cube
      character(len=*), intent(in) :: stem
      integer, intent(in) :: n_core
         !! Core orbitals the analysis left out, which the report's numbering
         !! counts: quasi-atomic orbital `i` is orbital `n_core + i` there
      type(error_t), intent(inout) :: error

      type(cube_grid_t) :: grid
      real(dp), allocatable :: coefficients(:, :), values(:, :)
      logical, allocatable :: chosen(:)
      integer, allocatable :: picked(:)
      character(len=:), allocatable :: path, symbol, kind_name, index_text
      character(len=160) :: first_line, second_line, line
      real(dp) :: norm
      integer :: i, j, k, n_picked, per_pass, last, atom

      if (error%has_error()) return
      allocate (chosen(quao%n_quao))
      chosen = .false.
      select case (cube%selection)
      case (CUBE_OCCUPIED)
         do i = 1, quao%n_quao
            chosen(i) = quao%population_bond_order(i, i) >= CUBE_OCCUPIED_MIN
         end do
      case (CUBE_ALL)
         chosen = .true.
      case (CUBE_LISTED)
         if (.not. allocated(cube%indices)) then
            call error%set(ERROR_VALIDATION, "cube orbitals were to be listed but no "// &
                           "list was given")
            return
         end if
         do k = 1, size(cube%indices)
            if (cube%indices(k) <= n_core .or. cube%indices(k) > n_core + quao%n_quao) then
               call error%set(ERROR_VALIDATION, "cube orbital "//to_char(cube%indices(k))// &
                              " is not a quasi-atomic orbital: the report numbers "// &
                              "them "//to_char(n_core + 1)//" to "// &
                              to_char(n_core + quao%n_quao)//", after the "// &
                              to_char(n_core)//" core orbitals")
               return
            end if
            chosen(cube%indices(k) - n_core) = .true.
         end do
      case default
         call error%set(ERROR_VALIDATION, "unknown cube orbital selection "// &
                        to_char(cube%selection))
         return
      end select
      n_picked = count(chosen)
      if (n_picked == 0) then
         call logger%info("  cube files: no orbital met the selection, none written")
         return
      end if
      picked = pack([(i, i=1, quao%n_quao)], chosen)

      call build_cube_grid(coordinates, cube%margin, cube%spacing, grid, error)
      if (error%has_error()) return

      call logger%info("")
      write (line, "(a,i0,a,3(i0,1x),a,f6.3,a)") "  cube files: ", n_picked, &
         " orbitals on a ", grid%n, "grid, spacing ", grid%spacing, " bohr"
      call logger%info(trim(line))

      if (cube%single_file) then
         ! One file holds every orbital at once, so they all sit in memory.
         if (8_int64*int(grid%n_points, int64)*int(n_picked, int64) > &
             MAX_ORBITALS_PER_FILE_BYTES) then
            call error%set(ERROR_VALIDATION, "a single cube file for "// &
                           to_char(n_picked)//" orbitals on "//to_char(grid%n_points)// &
                           " points would hold more than "// &
                           to_char(int(MAX_ORBITALS_PER_FILE_BYTES/1048576_int64))// &
                           " MiB in memory. Coarsen the grid, select fewer orbitals, or "// &
                           "write one file per orbital.")
            return
         end if
         per_pass = n_picked
      else
         per_pass = orbitals_per_pass(grid)
      end if
      allocate (coefficients(size(quao%orbitals, 1), min(per_pass, n_picked)))
      do j = 1, n_picked, per_pass
         last = min(j + per_pass - 1, n_picked)
         do k = j, last
            coefficients(:, k - j + 1) = quao%orbitals(:, picked(k))
            call fix_orbital_phase(coefficients(:, k - j + 1))
         end do
         call orbitals_on_grid(mol, grid, coefficients(:, 1:last - j + 1), values, error)
         if (error%has_error()) return
         do k = j, last
            i = picked(k)
            atom = quao%atom_of(i)
            symbol = trim(adjustl(element_symbols(atom)))
            kind_name = file_safe(trim(quao_type_name(labels%orbital_type(i), &
                                                      labels%dominant_l(i))))
            index_text = to_char(n_core + i)
            index_text = repeat("0", max(0, 3 - len(index_text)))//index_text
            path = trim(stem)//"_"//index_text//"_"//symbol//to_char(atom - 1)//"_"// &
                   kind_name//".cube"
            norm = cube_square_norm(grid, values(:, k - j + 1))
            write (first_line, "(a,i0,a,a,i0,a)") "QUAO orbital ", n_core + i, &
               " on atom ", symbol//" ", atom - 1, ": "// &
               trim(quao_type_name(labels%orbital_type(i), labels%dominant_l(i)))
            write (second_line, "(a,f8.5,a,f8.5,a)") "occupation ", &
               quao%population_bond_order(i, i), ", integral of phi^2 on this grid ", &
               norm, ", orbital number as in the report, atom number 0-based"
            if (.not. cube%single_file) then
               call write_cube(path, grid, atomic_numbers, coordinates, &
                               values(:, k - j + 1), trim(first_line), trim(second_line), &
                               error)
               if (error%has_error()) return
            end if
            write (line, "(4x,a,i4,2x,a4,f9.4,a,f8.5)") "orbital", n_core + i, &
               trim(symbol)//to_char(atom - 1), quao%population_bond_order(i, i), &
               "  phi^2 integral", norm
            if (cube%single_file) then
               call logger%info(trim(line))
            else
               call logger%info(trim(line)//"  "//path)
            end if
         end do
         if (cube%single_file) then
            path = trim(stem)//"_orbitals.cube"
            write (first_line, "(a,i0,a)") "QUAO orbitals, ", n_picked, " in this file"
            call write_cube_orbitals(path, grid, atomic_numbers, coordinates, values, &
                                     n_core + picked, trim(first_line), &
                                     "orbital numbers as in the report, atom numbers 0-based", &
                                     error)
            if (error%has_error()) return
            call logger%info("    all in "//path)
         end if
      end do
   end subroutine write_quao_cubes

   subroutine write_quao_molden(mol, quao, labels, element_symbols, core_orbitals, &
                                core_occupations, path, error)
      !! Write the core and every quasi-atomic orbital to one Molden file
      !!
      !! The core orbitals the analysis leaves out come first, labelled `core`,
      !! so that the n-th orbital of the file is orbital n of the report. A
      !! quasi-atomic orbital is labelled by its atom, 1-based, its strongest
      !! bonding partner if it has one, and its type. Energies are written as
      !! zero: these orbitals have none.
      type(czt_molecule_t), intent(in) :: mol
      type(quao_result_t), intent(in) :: quao
      type(quao_labels_t), intent(in) :: labels
      character(len=*), intent(in) :: element_symbols(:)
      real(dp), intent(in) :: core_orbitals(:, :)   !! (n_ao, n_core)
      real(dp), intent(in) :: core_occupations(:)   !! (n_core)
      character(len=*), intent(in) :: path
      type(error_t), intent(inout) :: error

      integer, parameter :: LABEL_LEN = 31

      real(dp), allocatable :: coefficients(:, :), occupations(:), energies(:)
      character(len=LABEL_LEN), allocatable :: names(:)
      character(len=:), allocatable :: name
      integer :: n_core, n_orb, i, k, partner

      if (error%has_error()) return
      n_core = size(core_orbitals, 2)
      n_orb = n_core + quao%n_quao
      allocate (coefficients(size(quao%orbitals, 1), n_orb), occupations(n_orb))
      allocate (energies(n_orb), names(n_orb))
      energies = 0.0_dp

      coefficients(:, 1:n_core) = core_orbitals
      occupations(1:n_core) = core_occupations
      names(1:n_core) = "core"
      do i = 1, quao%n_quao
         k = n_core + i
         coefficients(:, k) = quao%orbitals(:, i)
         occupations(k) = quao%population_bond_order(i, i)
         name = trim(adjustl(element_symbols(quao%atom_of(i))))//to_char(quao%atom_of(i))
         if (labels%partner_count(i) > 0) then
            partner = quao%atom_of(labels%partner(i, 1))
            name = name//"-"//trim(adjustl(element_symbols(partner)))//to_char(partner)
         end if
         name = name//"_"//kind_in_label(trim(quao_type_name(labels%orbital_type(i), &
                                                             labels%dominant_l(i))))
         names(k) = name
      end do
      do k = 1, n_orb
         call fix_orbital_phase(coefficients(:, k))
      end do

      call write_molden(path, mol, coefficients, names, occupations, energies, &
                        "Core and quasi-atomic orbitals, numbered as in the report", &
                        error)
      if (error%has_error()) return
      call logger%info("")
      call logger%info("  Molden file: "//to_char(n_orb)//" orbitals in "//path)
   end subroutine write_quao_molden

   pure function kind_in_label(text) result(clean)
      !! An orbital type name with its blanks and slashes turned into `_`
      character(len=*), intent(in) :: text
      character(len=len(text)) :: clean

      integer :: i

      clean = text
      do i = 1, len(text)
         if (text(i:i) == " " .or. text(i:i) == "/") clean(i:i) = "_"
      end do
   end function kind_in_label

   pure function file_safe(text) result(clean)
      !! `text` with everything a file name should not hold turned into `_`
      character(len=*), intent(in) :: text
      character(len=len(text)) :: clean

      integer :: i

      clean = text
      do i = 1, len(text)
         select case (text(i:i))
         case ("a":"z", "A":"Z", "0":"9", "_")
         case default
            clean(i:i) = "_"
         end select
      end do
   end function file_safe

   subroutine check_quao_request(mol, atomic_numbers, n_electrons, request, error)
      !! Refuse a bonding analysis that the molecule and the request already rule out
      !!
      !! Everything here is decided by what a deck holds -- the atoms, the
      !! electron count, the basis, the one-electron Hamiltonian, the minimal
      !! basis named and which tables were asked for -- and by no orbital. So
      !! it can be asked before the SCF, which is where the bridge asks it,
      !! and `run_quao_analysis` asks it again for a caller that did not.
      !! Every message names the keyword at fault.
      type(czt_molecule_t), intent(in) :: mol
         !! The molecule in its orbital basis, with sf-X2C-1e already applied
         !! when the calculation uses it
      integer, intent(in) :: atomic_numbers(:)
      integer, intent(in) :: n_electrons
         !! The electrons the SCF solves for: less the ones an effective core
         !! potential replaces
      type(quao_request_t), intent(in) :: request
      type(error_t), intent(inout) :: error

      type(aambs_dimensions_t) :: dims
      type(error_t) :: counting
      integer, allocatable :: ang(:), first(:), ncomp(:)
      character(len=:), allocatable :: set_name
      logical :: want_split, want_resolution, want_projection
      integer :: n_sub

      if (error%has_error()) return
      want_split = request%adaptation_split
      want_projection = want_split .or. request%no_sharing
      want_resolution = want_projection .or. request%energy_decomposition
      set_name = aambs_set_name(request%minimal_basis)

      ! Before the charge: `n_electrons` leaves out the electrons an effective
      ! core potential replaces, so a neutral molecule with one would be told
      ! it is charged.
      if (mol%necpbas > 0) then
         if (want_split) then
            call error%set(ERROR_VALIDATION, "properties.bonding_analysis."// &
                           "adaptation_split with an effective core potential: the "// &
                           "formation resolution is all-electron. A potential leaves "// &
                           "no core to resolve and no free atom of the same "// &
                           "Hamiltonian to measure against.")
         else
            call error%set(ERROR_VALIDATION, "properties.bonding_analysis with an "// &
                           "effective core potential: the atomic minimal basis is "// &
                           "all-electron, and its core shells have no counterpart "// &
                           "among the orbitals a potential leaves. The analysis would "// &
                           "count core orbitals that are not there. Run it "// &
                           "all-electron.")
         end if
         return
      end if
      if (want_split .and. any(atomic_numbers < 1)) then
         call error%set(ERROR_VALIDATION, "properties.bonding_analysis."// &
                        "adaptation_split with a centre that has no nucleus: a ghost "// &
                        "centre has no free atom to be measured against.")
         return
      end if
      if (want_projection .or. (want_resolution .and. allocated(request%atom_charges))) then
         call check_atom_charges(atomic_numbers, n_electrons, error, request%atom_charges)
         if (error%has_error()) return
      end if

      ! Whether the set exists is found here, since its Hamiltonian is read
      ! from its file.
      call check_minimal_basis_hamiltonian(mol, error, request%minimal_basis)
      if (error%has_error()) return

      ! Pure counting: an element the set does not hold, an odd electron
      ! count, more occupied orbitals than the minimal basis has room for.
      call aambs_dimensions(atomic_numbers, n_electrons, dims, counting, &
                            request%minimal_basis, request%multiplicity)
      if (counting%has_error()) then
         call error%set(ERROR_VALIDATION, "properties.bonding_analysis on the atomic "// &
                        "minimal basis '"//set_name//"' (properties.bonding_analysis."// &
                        "minimal_basis) cannot take this molecule: "// &
                        counting%get_message())
         return
      end if

      if (want_resolution .and. allocated(mol%relativistic_hcore)) then
         ! The resolution needs the attraction to each nucleus on its own. In
         ! the X2C picture that is R^T (V_A + X^T W_A X / 4c^2) R, with W_A the
         ! `p . V_A p` of one nucleus, and neither that integral nor the
         ! decoupling matrices are kept. The bonding tables need neither.
         call error%set(ERROR_VALIDATION, "properties.bonding_analysis."// &
                        "energy_decomposition, no_sharing and adaptation_split "// &
                        "with model.relativistic 'sfx2c1e': "// &
                        "the nuclear attraction is not resolved nucleus by nucleus "// &
                        "in the X2C picture. The orbitals, populations, bond orders "// &
                        "and kinetic bond orders are; the energy resolution "// &
                        "is not implemented with it.")
         return
      end if

      if (allocated(request%no_sharing_ci)) then
         if (no_sharing_ci_kind(request%no_sharing_ci) < 0) then
            call error%set(ERROR_VALIDATION, "properties.bonding_analysis."// &
                           "no_sharing_ci is '"//trim(adjustl(request%no_sharing_ci))// &
                           "'. It is 'transform' or 'resolve'.")
            return
         end if
      end if

      if (want_split .and. allocated(request%free_atom)) then
         if (free_atom_kind(request%free_atom) < 0) then
            call error%set(ERROR_VALIDATION, "properties.bonding_analysis.free_atom is '"// &
                           trim(request%free_atom)//"'. It is 'uhf', 'mcscf' or "// &
                           "'mcscf_cartesian'.")
            return
         end if
         if (free_atom_kind(request%free_atom) /= FREE_ATOM_UHF) then
            call check_mcscf_free_atoms(mol, atomic_numbers, error, request%minimal_basis, &
                                        request%free_atom)
            if (error%has_error()) return
         end if
      end if

      if (want_split .and. mol%cartesian) then
         call subshell_layout(mol, ang, first, ncomp, n_sub)
         if (any(ang(1:n_sub) >= 2)) then
            call error%set(ERROR_VALIDATION, "properties.bonding_analysis."// &
                           "adaptation_split in a basis with Cartesian d or higher "// &
                           "functions: the free atom each atom is measured against "// &
                           "takes its minimal orbitals from a spherically averaged "// &
                           "density, and six Cartesian d functions hold an s, so the "// &
                           "average cannot be taken shell by shell. Use a basis of "// &
                           "spherical harmonics.")
            return
         end if
      end if
   end subroutine check_quao_request

   function missing_free_atoms(atomic_numbers, n_electrons) result(reason)
      !! Why a charged molecule given no `atom_charges` has no free atoms, and
      !! what to do about it where `check_atom_charges` would accept an answer
      integer, intent(in) :: atomic_numbers(:)
      integer, intent(in) :: n_electrons
      character(len=:), allocatable :: reason

      integer :: molecule

      molecule = sum(atomic_numbers) - n_electrons
      if (molecule > 0 .and. molecule <= count(atomic_numbers == 1)) then
         reason = "which free atoms it is measured from is not decided. If they are "// &
                  "neutral atoms and "//to_char(molecule)//" bare proton(s), say which "// &
                  "hydrogens those are in properties.bonding_analysis.atom_charges, one "// &
                  "integer an atom, as in [0, 1] for H + H+."
      else
         reason = "the only free ion implemented is the bare proton, and this "// &
                  "charge cannot be put on the hydrogens as protons."
      end if
   end function missing_free_atoms

   subroutine check_atom_charges(atomic_numbers, n_electrons, error, atom_charges)
      !! Refuse a no-sharing wave function whose atoms are not decided
      !!
      !! The one ion there is a free atom for is the bare hydrogen nucleus.
      ! The papers define it for a neutral molecule: the determinants with as
      ! many electrons on each atom as its nucleus has charge. A charged
      ! molecule has no such determinant, and which atoms carry the charge is a
      ! choice nothing here can make, so the deck makes it.
      integer, intent(in) :: atomic_numbers(:)
      integer, intent(in) :: n_electrons
      type(error_t), intent(inout) :: error
      integer, intent(in), optional :: atom_charges(:)

      character(len=*), parameter :: KEY = "properties.bonding_analysis.atom_charges"
      integer :: molecule, a

      if (error%has_error()) return
      molecule = sum(atomic_numbers) - n_electrons
      if (.not. present(atom_charges)) then
         if (molecule == 0) return
         call error%set(ERROR_VALIDATION, "properties.bonding_analysis."// &
                        "adaptation_split or no_sharing on a molecule that carries a "// &
                        "charge of "//to_char(molecule)//": the no-sharing wave "// &
                        "function has every atom neutral, and an energy of formation "// &
                        "from neutral atoms is defined for a neutral molecule. Here "// &
                        missing_free_atoms(atomic_numbers, n_electrons))
         return
      end if
      if (size(atom_charges) /= size(atomic_numbers)) then
         call error%set(ERROR_VALIDATION, KEY//" has "//to_char(size(atom_charges))// &
                        " entries for "//to_char(size(atomic_numbers))//" atoms.")
         return
      end if
      do a = 1, size(atomic_numbers)
         if (atom_charges(a) == 0) cycle
         if (atomic_numbers(a) == 1 .and. atom_charges(a) == 1) cycle
         call error%set(ERROR_VALIDATION, KEY//" gives atom "//to_char(a - 1)// &
                        " (from 0) a charge of "//to_char(atom_charges(a))//". Only a "// &
                        "hydrogen atom may be charged, by one: a bare nucleus has no "// &
                        "energy to compute, and no other free ion is implemented.")
         return
      end do
      if (sum(atom_charges) /= molecule) then
         call error%set(ERROR_VALIDATION, KEY//" adds up to "// &
                        to_char(sum(atom_charges))//" and the molecule carries a "// &
                        "charge of "//to_char(molecule)//".")
         return
      end if
   end subroutine check_atom_charges

   pure subroutine high_spin_cumulant(n, cumulant)
      !! `active_cumulant` of `n` singly occupied orbitals with parallel spins
      !!
      !! `dm1 = 1` and `dm2(p,q,r,s) = d_pq d_rs - d_ps d_qr`, so what the
      !! closed-shell expression `dm1 dm1 - dm1 dm1/2` misses is half of the
      !! exchange: `-d_ps d_qr/2`.
      integer, intent(in) :: n
      real(dp), allocatable, intent(out) :: cumulant(:, :, :, :)

      integer :: p, q

      allocate (cumulant(n, n, n, n))
      cumulant = 0.0_dp
      do q = 1, n
         do p = 1, n
            cumulant(p, q, q, p) = -0.5_dp
         end do
      end do
   end subroutine high_spin_cumulant

   pure function requests_no_sharing(no_sharing, adaptation_split) result(wanted)
      !! Whether the no-sharing wave function is going to be built
      logical, intent(in), optional :: no_sharing, adaptation_split
      logical :: wanted

      wanted = .false.
      if (present(no_sharing)) wanted = no_sharing
      if (present(adaptation_split)) wanted = wanted .or. adaptation_split
   end function requests_no_sharing

   subroutine check_complete_valence_space(n_active, n_alpha, n_beta, reason, error)
      !! Refuse a no-sharing analysis that needs a complete space it cannot hold
      !!
      !! Everything but a restricted wave function whose localization stayed in
      !! its subspaces needs the whole determinant rectangle: to solve in, or
      !! to write a restricted vector out over.
      integer, intent(in) :: n_active, n_alpha, n_beta
      character(len=*), intent(in) :: reason
         !! Why the complete space is needed, as a clause
      type(error_t), intent(inout) :: error

      real(dp) :: determinants
      character(len=16) :: text

      if (error%has_error()) return
      ! In floating point: the product of two string counts overflows an
      ! integer long before either count does.
      determinants = real(n_strings(n_active, n_alpha), dp)* &
                     real(n_strings(n_active, n_beta), dp)
      if (determinants <= real(MAX_RECTANGLE, dp)) return
      write (text, "(es9.2)") determinants
      call error%set(ERROR_VALIDATION, "properties.bonding_analysis no_sharing and "// &
                     "adaptation_split need the complete valence space here, CAS("// &
                     to_char(n_alpha + n_beta)//","//to_char(n_active)//") of "// &
                     trim(adjustl(text))//" determinants, because "//reason// &
                     ". That is past the "//to_char(MAX_RECTANGLE)//" this holds. An "// &
                     "occupation-restricted wave function (keywords.mcscf.ormas) over "// &
                     "the full valence space is analysed in its own space when "// &
                     "restrict_localization is set and its subspaces leave every atom "// &
                     "its orbitals.")
   end subroutine check_complete_valence_space

   subroutine resolve_correlating_density(mol, atomic_numbers, element_symbols, &
                                          coordinates, orbitals, occupations, core, &
                                          valence_internal, loud, error, minimal_basis, &
                                          correlating, summary)
      !! Assign the density outside the quasi-atomic span to atoms, if the set can
      !!
      !! Does nothing for a minimal basis that names no correlating basis. A
      !! failure to build the orbitals -- a molecular basis with too few
      !! functions outside the minimal span is the usual one -- is reported and
      !! does not stop the analysis: the tables above stand without it.
      type(czt_molecule_t), intent(in) :: mol
      integer, intent(in) :: atomic_numbers(:)
      character(len=*), intent(in) :: element_symbols(:)
      real(dp), intent(in) :: coordinates(:, :)       !! (3, natm), Bohr
      real(dp), intent(in) :: orbitals(:, :)          !! Natural, (n_ao, n_mo)
      real(dp), intent(in) :: occupations(:)          !! (n_mo)
      real(dp), intent(in) :: core(:, :)
         !! (n_ao, n_core) the core orbitals, which are among `orbitals`
      real(dp), intent(in) :: valence_internal(:, :)  !! (n_ao, n_valence)
      logical, intent(in) :: loud
      type(error_t), intent(inout) :: error
      character(len=*), intent(in), optional :: minimal_basis
      type(correlating_result_t), intent(out), optional :: correlating
      type(quao_correlating_t), intent(out), optional :: summary
         !! The same, counted: left with `available` false when nothing was
         !! assigned

      type(czt_molecule_t) :: shells
      type(correlating_result_t) :: found
      type(quao_correlating_t) :: counted
      type(error_t) :: build_error
      character(len=:), allocatable :: companion
      real(dp), allocatable :: s_ao(:, :), internal(:, :)
      logical, allocatable :: has_shells(:)
      integer :: n_core

      if (error%has_error()) return
      call aambs_correlating_set(companion, error, minimal_basis)
      if (error%has_error()) return
      if (len(companion) == 0) return

      call build_correlating_molecule(atomic_numbers, element_symbols, coordinates, &
                                      shells, has_shells, build_error, companion)
      if (.not. build_error%has_error()) then
         n_core = size(core, 2)
         allocate (internal(size(orbitals, 1), n_core + size(valence_internal, 2)))
         internal(:, 1:n_core) = core
         internal(:, n_core + 1:) = valence_internal
         call mol%overlap(s_ao)
         call quasi_atomic_correlating_orbitals(mol, shells, s_ao, orbitals, &
                                                occupations, internal, found, &
                                                build_error)
         call shells%destroy()
      end if
      if (build_error%has_error()) then
         call logger%warning("  the density outside the quasi-atomic orbitals was not "// &
                             "assigned to atoms: "//build_error%get_message())
         return
      end if
      counted = summarize_correlating(found, size(atomic_numbers), companion, has_shells)
      if (loud) call print_correlating_report(counted, element_symbols)
      if (present(correlating)) correlating = found
      if (present(summary)) summary = counted
   end subroutine resolve_correlating_density

   subroutine check_minimal_basis_hamiltonian(mol, error, minimal_basis)
      !! Refuse a minimal basis made with another one-electron Hamiltonian
      !!
      !! The free-atom orbitals are projected on the molecule's as they stand.
      !! A scalar-relativistic core orbital is contracted relative to its
      !! non-relativistic counterpart, so a set from one Hamiltonian against a
      !! molecule from the other measures that contraction as deformation of
      !! the atom, in the core most of all.
      type(czt_molecule_t), intent(in) :: mol
      type(error_t), intent(inout) :: error
      character(len=*), intent(in), optional :: minimal_basis

      character(len=:), allocatable :: hamiltonian
      logical :: set_is_x2c, molecule_is_x2c

      if (error%has_error()) return
      call aambs_set_hamiltonian(hamiltonian, error, minimal_basis)
      if (error%has_error()) return
      set_is_x2c = hamiltonian == AAMBS_HAMILTONIAN_SFX2C1E
      molecule_is_x2c = allocated(mol%relativistic_hcore)
      if (set_is_x2c .eqv. molecule_is_x2c) return

      if (molecule_is_x2c) then
         call error%set(ERROR_VALIDATION, "model.relativistic 'sfx2c1e' with the "// &
                        "atomic minimal basis '"//aambs_set_name(minimal_basis)// &
                        "', whose free atoms are non-relativistic. Set "// &
                        "properties.bonding_analysis.minimal_basis to a set made "// &
                        "with sf-X2C-1e, such as 'aambs-x2c'.")
      else
         call error%set(ERROR_VALIDATION, "the atomic minimal basis '"// &
                        aambs_set_name(minimal_basis)//"' was made with sf-X2C-1e "// &
                        "and this calculation is non-relativistic. Set "// &
                        "model.relativistic to 'sfx2c1e', or name a "// &
                        "non-relativistic set in "// &
                        "properties.bonding_analysis.minimal_basis.")
      end if
   end subroutine check_minimal_basis_hamiltonian

   subroutine project_density(mol, natural, occupations, valence_internal, &
                              density, error)
      !! `D_vi = W^T diag(n) W` with `W = C^T S V`
      !!
      !! The one-particle density, expressed in the valence-internal basis. `C`
      !! must be natural orbitals -- the density diagonal in that basis with the
      !! given occupations -- because that is the assumption the whole
      !! expression rests on.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: natural(:, :)           !! (n_ao, n_mo)
      real(dp), intent(in) :: occupations(:)          !! (n_mo)
      real(dp), intent(in) :: valence_internal(:, :)  !! (n_ao, n_val)
      real(dp), allocatable, intent(out) :: density(:, :)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: overlap(:, :), work(:, :), weights(:, :), scaled(:, :)
      integer :: n_ao, n_mo, n_val, i

      if (error%has_error()) return
      n_ao = size(natural, 1)
      n_mo = size(natural, 2)
      n_val = size(valence_internal, 2)
      if (size(occupations) /= n_mo) then
         call error%set(ERROR_VALIDATION, "there are "//to_char(size(occupations))// &
                        " occupations for "//to_char(n_mo)//" orbitals.")
         return
      end if

      call mol%overlap(overlap)
      allocate (work(n_ao, n_val), weights(n_mo, n_val))
      call pic_gemm(overlap, valence_internal, work)
      call pic_gemm(natural, work, weights, transa="T")

      allocate (scaled(n_mo, n_val), density(n_val, n_val))
      do i = 1, n_mo
         scaled(i, :) = occupations(i)*weights(i, :)
      end do
      call pic_gemm(weights, scaled, density, transa="T")

      deallocate (overlap, work, weights, scaled)
   end subroutine project_density

   subroutine one_electron_reference(orbitals, n_occupied, occupations, h, &
                                     density_ao, energy)
      !! The one-electron energy straight from the converged orbitals
      !!
      !! Built without touching anything quasi-atomic, so that comparing it
      !! against the decomposition is a check rather than a restatement.
      !! `sum(gamma * h)` rather than a trace with a transpose, since both
      !! matrices are symmetric.
      real(dp), intent(in) :: orbitals(:, :)
      integer, intent(in) :: n_occupied
      real(dp), intent(in), optional :: occupations(:)
      real(dp), intent(in) :: h(:, :)
      real(dp), allocatable, intent(out) :: density_ao(:, :)
      real(dp), intent(out) :: energy

      integer :: n_ao, i, n_use

      n_ao = size(orbitals, 1)
      allocate (density_ao(n_ao, n_ao))
      density_ao = 0.0_dp

      if (present(occupations)) then
         n_use = min(size(occupations), size(orbitals, 2))
         do i = 1, n_use
            if (abs(occupations(i)) < OCCUPATION_FLOOR) cycle
            density_ao = density_ao + occupations(i)* &
                         spread(orbitals(:, i), 2, n_ao)*spread(orbitals(:, i), 1, n_ao)
         end do
      else
         do i = 1, n_occupied
            density_ao = density_ao + 2.0_dp* &
                         spread(orbitals(:, i), 2, n_ao)*spread(orbitals(:, i), 1, n_ao)
         end do
      end if

      energy = sum(density_ao*h)
   end subroutine one_electron_reference

   pure function two_electron_reference(density_ao, eri_ao, spin_density) result(energy)
      !! The two-electron energy straight from the atomic-orbital density
      !!
      !! The same `Gamma = gamma gamma - (1/2) gamma gamma` as the decomposition
      !! uses, contracted in the basis the integrals were computed in, and built
      !! independently so that comparing the two is a check.
      real(dp), intent(in) :: density_ao(:, :)
      real(dp), intent(in) :: eri_ao(:, :, :, :)
      real(dp), intent(in), allocatable :: spin_density(:, :)
         !! Alpha less beta, allocated for an open-shell determinant alone
      real(dp) :: energy

      integer :: n, mu, nu, la, si

      n = size(density_ao, 1)
      energy = 0.0_dp
      do mu = 1, n
         do nu = 1, n
            do la = 1, n
               do si = 1, n
                  energy = energy + 0.5_dp*(density_ao(mu, nu)*density_ao(la, si) &
                                            - 0.5_dp*density_ao(mu, si)*density_ao(la, nu)) &
                           *eri_ao(mu, nu, la, si)
               end do
            end do
         end do
      end do
      if (.not. allocated(spin_density)) return
      do si = 1, n
         do la = 1, n
            do nu = 1, n
               do mu = 1, n
                  energy = energy - 0.25_dp*spin_density(mu, si)*spin_density(la, nu) &
                           *eri_ao(mu, nu, la, si)
               end do
            end do
         end do
      end do
   end function two_electron_reference

   subroutine print_formation(adaptation, free_energy, intra, inter, &
                              element_symbols, formation)
      !! What it costs to prepare the atoms, against what the pairs give back
      !!
      !! **The adaptation energy is positive and that is not a bug.** An atom in
      !! a molecule is deformed, which costs energy against the free atom;
      !! binding comes from the interatomic terms being more negative than the
      !! adaptation is positive.
      real(dp), intent(in) :: adaptation(:), free_energy(:), intra(:), inter(:, :)
      character(len=*), intent(in) :: element_symbols(:)
      real(dp), intent(in) :: formation

      character(len=160) :: line
      character(len=16) :: label
      integer :: natm, a

      natm = size(adaptation)
      call logger%info("")
      call logger%info("  energy of formation")
      call logger%info("     atom          in molecule      free atom     adaptation")
      do a = 1, natm
         write (label, "(a,i0)") trim(adjustl(element_symbols(a)))//" ", a
         write (line, "(4x,a10,3f15.6)") label, intra(a), free_energy(a), adaptation(a)
         call logger%info(trim(line))
      end do
      call logger%info("")
      write (line, "(4x,a24,f16.6,a)") "adaptation total", sum(adaptation), " hartree"
      call logger%info(trim(line))
      write (line, "(4x,a24,f16.6,a)") "interatomic total", 0.5_dp*sum(inter), " hartree"
      call logger%info(trim(line))
      write (line, "(4x,a24,f16.6,a,f12.3,a)") "energy of formation", formation, &
         " hartree", formation*HARTREE_TO_KCALMOL, " kcal/mol"
      call logger%info(trim(line))
   end subroutine print_formation

   subroutine adopt_valence_space(offered, dims, n_vvo, n_electrons, &
                                  valence_internal, loud, adopted)
      !! Use the calculation's own valence space, when it has one
      !!
      !! Overwrites `valence_internal` with the offered active orbitals if that
      !! active space is the full valence shell, and leaves it alone otherwise.
      !!
      !! The test is on counts, and counts are all that can be tested: the
      !! valence dimension is a property of the *atoms*, so an active space of
      !! that size holding that many electrons on that many inactive orbitals is
      !! the full valence shell or is a coincidence. GAMESS tests the same thing
      !! in `locsvd.src`.
      !!
      !! A coincidence is not silent: an active space of the right size that is
      !! not the valence shell shows up in the printed `atomic character`.
      type(valence_wavefunction_t), intent(in), optional :: offered
      type(aambs_dimensions_t), intent(in) :: dims
      integer, intent(in) :: n_vvo, n_electrons
      real(dp), intent(inout) :: valence_internal(:, :)
      logical, intent(in) :: loud
      logical, intent(out) :: adopted
         !! Whether the offer was taken. More than a log line: an
         !! occupation-restricted partition is expressed in the active orbitals,
         !! so it means nothing against a valence space derived here instead.

      character(len=160) :: line
      integer :: n_val

      adopted = offers_valence_space(offered, dims, n_vvo, n_electrons, &
                                     size(valence_internal, 1))
      if (.not. adopted) return

      n_val = dims%n_valocc + n_vvo
      valence_internal = offered%orbitals
      if (loud) then
         write (line, "(a,i0,a,i0,a)") "    valence space               the "// &
            "calculation's own, CAS(", offered%n_alpha + offered%n_beta, ",", &
            n_val, ")"
         call logger%info(trim(line))
      end if
   end subroutine adopt_valence_space

   subroutine claim_the_whole_space(quao, free_quao, element_symbols)
      !! Each atom's precursors claimed of the whole valence space
      !!
      !! The paper's definition (its section 3.2, step i), whatever subspaces the
      !! quasi-atomic orbitals themselves are confined to. The molecule-adapted
      !! orbitals are made of them. An atom the subspaces gave more or fewer
      !! orbitals than the free localization does keeps their claims, with a
      !! warning; it has no counterpart in the free atom either, and a
      !! resolution of the energy of formation is refused for that.
      type(quao_result_t), intent(inout) :: quao   !! Confined
      type(quao_result_t), intent(in) :: free_quao
      character(len=*), intent(in) :: element_symbols(:)

      integer :: i, j, n_confined, n_free

      do i = 1, size(element_symbols)
         n_confined = count(quao%atom_of == i)
         n_free = count(free_quao%atom_of == i)
         if (n_confined /= n_free) then
            call logger%warning("  the occupation-restricted subspaces give "// &
                                trim(adjustl(element_symbols(i)))//to_char(i)//" "// &
                                to_char(n_confined)//" quasi-atomic orbitals where the "// &
                                "free localization gives it "//to_char(n_free)//", so "// &
                                "its precursors are those of the subspaces")
            cycle
         end if
         quao%precursors(:, pack([(j, j=1, quao%n_quao)], quao%atom_of == i)) = &
            free_quao%precursors(:, pack([(j, j=1, quao%n_quao)], free_quao%atom_of == i))
      end do
   end subroutine claim_the_whole_space

   subroutine choose_partition(mol, core_orbitals, offered, atoms, loud, adapted, moved, &
                               restriction, error, largest)
      !! The subspaces the localization is confined to, and the wave function in them
      !!
      !! None where the windows took nothing from the wave function: they exclude
      !! no determinant, or it is a state of the complete space all the same.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: core_orbitals(:, :)           !! (n_ao, n_inactive)
      type(valence_wavefunction_t), intent(in) :: offered   !! A restricted one
      type(atomic_claims_t), intent(in) :: atoms
      logical, intent(in) :: loud
      type(valence_wavefunction_t), intent(out) :: adapted
         !! `offered` in the orbitals of another partition, where `moved`
      logical, intent(out) :: moved
      integer, allocatable, intent(out) :: restriction(:)
         !! The orbital each subspace starts at. Unallocated where the
         !! localization is free.
      type(error_t), intent(inout) :: error
      integer(int64), intent(in), optional :: largest   !! As `settle_partition`

      type(settled_partition_t) :: settled
      real(dp), allocatable :: flat(:)
      character(len=:), allocatable :: rule
      character(len=160) :: line

      moved = .false.
      restriction = offered%ormas%first_orbital
      if (allocated(offered%ci_flat)) then
         flat = offered%ci_flat
      else if (allocated(offered%ci)) then
         call gather_restricted_ci(offered%ormas, offered%ci, flat, error)
      end if
      if (error%has_error()) return
      if (allocated(flat)) then
         if (belongs_to_the_complete_space()) then
            deallocate (restriction)
            return
         end if
         if (error%has_error()) return
         call settle_partition(offered%ormas, flat, offered%orbitals, atoms, settled, error, &
                               largest)
         if (error%has_error()) return
      end if
      if (loud) then
         write (line, "(a,i0,a)") "    localization                confined to ", &
            size(restriction), " occupation-restricted subspaces"
         call logger%info(trim(line))
      end if
      if (.not. settled%moved) return

      ! TODO(mqc): of a stretched bond's several states the one resolved is the
      ! one the orbital optimisation ended in, by its starting orbitals and up to
      ! 1.6e-4 hartree above another. The rows of a scan jump with it.
      moved = .true.
      adapted%ormas = offered%ormas
      adapted%n_inactive = offered%n_inactive
      adapted%n_active = offered%n_active
      adapted%n_alpha = offered%n_alpha
      adapted%n_beta = offered%n_beta
      adapted%energy = offered%energy
      call move_alloc(settled%ci, adapted%ci_flat)
      allocate (adapted%orbitals, mold=offered%orbitals)
      call pic_gemm(offered%orbitals, settled%rotation, adapted%orbitals)
      if (settled%unproven) then
         deallocate (flat)
         call solve_in_partition(mol, core_orbitals, offered, adapted, loud, error)
         if (error%has_error()) return
      end if
      if (loud) then
         rule = "the most atomic is used"
         if (settled%holds_free) rule = "one that holds the free orbitals is used"
         call logger%info("    lone pairs                  the wave function lies in several "// &
                          "partitions; "//rule)
         write (line, "(a,f8.5,a,f8.5,a)") "    atomic character            ", &
            settled%character, ", and ", settled%character_given, &
            " where the calculation left them"
         call logger%info(trim(line))
      end if
      if (rests_on_convergence(settled, offered%atomic_lone_pairs)) then
         write (line, "(a,es8.1)") "  the fourth eigenvalue of this bond's pair of "// &
            "holes is only ", settled%faint
         call logger%warning(trim(line)//". The bond is near the length where a second "// &
                             "family of partitions appears: the exclusion, Coulombic and "// &
                             "interference rows depend on the convergence of the orbitals "// &
                             "by 0.01 to 0.4 millihartree, and step as the bond is "// &
                             "stretched. A tighter keywords.mcscf.orbital_convergence "// &
                             "helps, except at that length itself.")
      end if
      call settled%destroy()

   contains

      logical function belongs_to_the_complete_space() result(belongs)
         !! Whether the restriction restricts this wave function at all
         real(dp), allocatable :: h_eff(:, :), eri_act(:, :, :, :), all_orbitals(:, :)
         real(dp) :: core_energy, outside

         belongs = describes_a_cas(offered%ormas)
         if (belongs) then
            if (loud) call logger%info("    localization                free: the windows "// &
                                       "of the occupation-restricted subspaces exclude "// &
                                       "nothing")
            return
         end if
         ! In floating point, as in `check_complete_valence_space`: the product
         ! of two string counts passes an integer from 35 active orbitals.
         if (real(n_strings(offered%n_active, offered%n_alpha), dp)* &
             real(n_strings(offered%n_active, offered%n_beta), dp) > &
             real(MAX_COMPLETE_PRODUCT, dp)) then
            if (loud) call logger%info("    complete space              too large to ask "// &
                                       "whether the subspaces took anything from the state")
            return
         end if
         allocate (all_orbitals(size(offered%orbitals, 1), &
                                offered%n_inactive + offered%n_active))
         all_orbitals(:, :offered%n_inactive) = core_orbitals
         all_orbitals(:, offered%n_inactive + 1:) = offered%orbitals
         call active_space_integrals(mol, all_orbitals, offered%n_inactive, &
                                     offered%n_active, h_eff, eri_act, core_energy, error)
         call leaves_the_space(offered%ormas, flat, h_eff, eri_act, outside, error)
         if (error%has_error()) return
         belongs = outside < UNRESTRICTED
         if (loud) then
            write (line, "(a,es8.1,a)") "    complete space              its Hamiltonian "// &
               "puts ", outside, " hartree of the state outside the subspaces"
            call logger%info(trim(line))
         end if
         if (belongs .and. loud) then
            call logger%info("    localization                free: the wave function is one "// &
                             "of the complete space, which the")
            call logger%info("                                occupation-restricted subspaces "// &
                             "took nothing from")
         end if
      end function belongs_to_the_complete_space

   end subroutine choose_partition

   subroutine solve_in_partition(mol, core_orbitals, offered, adapted, loud, error)
      !! See that a wave function is what it is said to be in another partition
      !!
      !! The CI over the partition's orbitals is solved again from the vector
      !! that should solve it, which is a product or two of the Hamiltonian where
      !! it does. The energy and the density say whether it is one state. This
      !! is for a complete space too large to write the wave function out over
      !! and project it, `carry_to_partition`.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: core_orbitals(:, :)             !! (n_ao, n_inactive)
      type(valence_wavefunction_t), intent(in) :: offered     !! As the calculation left it
      type(valence_wavefunction_t), intent(inout) :: adapted
         !! In the other partition's orbitals; its vector comes back solved
      logical, intent(in) :: loud
      type(error_t), intent(inout) :: error

      integer, parameter :: HELD = 2
         !! Vectors of the space held across the solve beside the starting one:
         !! the calculation's own and the one it offered
      real(dp), parameter :: SAME_ENERGY = 1.0e-8_dp    !! Hartree
      real(dp), parameter :: SAME_DENSITY = 1.0e-5_dp   !! Electrons, an AO element
      type(casci_result_t) :: again
      type(ormas_memory_t) :: memory
      real(dp), allocatable :: all_orbitals(:, :), start(:, :), dm1(:, :), dm2(:, :, :, :)
      real(dp) :: moved
      character(len=160) :: line
      character(len=*), parameter :: LARGE = "the complete valence space is too large to "// &
                                     "write the wave function out over"

      if (error%has_error()) return
      call ormas_density_matrices(offered%ormas, offered%ci_flat, dm1, dm2, error)
      ! Planned anew: the optimisation and what it held are gone.
      call plan_ormas_memory(offered%ormas, .false., memory, error, beside=HELD)
      if (error%has_error()) then
         call error%add_context("the lone pairs lie in several partitions, and "//LARGE// &
                                ", so its CI had to be solved again in the most atomic one")
         return
      end if
      allocate (start(size(adapted%ci_flat, kind=int64), 1))
      call tall_store(adapted%ci_flat, start(:, 1))
      deallocate (adapted%ci_flat)
      allocate (all_orbitals(size(offered%orbitals, 1), offered%n_inactive + offered%n_active))
      all_orbitals(:, :offered%n_inactive) = core_orbitals
      all_orbitals(:, offered%n_inactive + 1:) = adapted%orbitals
      associate (space => offered%ormas)
         call run_czt_ormas_ci(mol, all_orbitals, offered%n_inactive, offered%n_active, &
                               offered%n_alpha, offered%n_beta, space%first_orbital, &
                               space%min_electrons, space%max_electrons, again, error, &
                               verbose=.false., tolerance=RESOLVED, guess=start, &
                               max_subspace=memory%subspace)
      end associate
      if (error%has_error()) return
      moved = maxval(abs(density_of(adapted%orbitals, again%dm1) &
                         - density_of(offered%orbitals, dm1)))
      if (.not. again%converged .or. abs(again%energy - offered%energy) > SAME_ENERGY .or. &
          moved > SAME_DENSITY) then
         write (line, "(es9.2,a,es9.2)") again%energy - offered%energy, " hartree and "// &
            "the density by ", moved
         call error%set(ERROR_VALIDATION, "the wave function seemed to lie in several "// &
                        "partitions, and its CI solved again in the most atomic one is "// &
                        "another state: the energy differs by "//trim(adjustl(line))//". "// &
                        LARGE//", so there is no other way to tell, and no table is made "// &
                        "of a partition that may be arbitrary. A tighter "// &
                        "keywords.mcscf.orbital_convergence may help; with "// &
                        "keywords.mcscf.checkpoint it starts from the orbitals there are.")
         return
      end if
      call move_alloc(again%ci_flat, adapted%ci_flat)
      if (loud) then
         write (line, "(a,i0,a,es8.1,a)") "    complete space              too large; the CI "// &
            "was solved in the new partition instead, ", again%sigma_products, &
            " products, energy", again%energy - offered%energy, " hartree away"
         call logger%info(trim(line))
      end if

   contains

      function density_of(orbitals, active) result(density)
         !! The active density over the basis functions
         real(dp), intent(in) :: orbitals(:, :), active(:, :)
         real(dp), allocatable :: density(:, :)

         density = matmul(orbitals, matmul(active, transpose(orbitals)))
      end function density_of

   end subroutine solve_in_partition

   pure function offers_valence_space(offered, dims, n_vvo, n_electrons, n_ao) &
      result(offers)
      !! Whether a calculation's active space has the size of the valence shell
      type(valence_wavefunction_t), intent(in), optional :: offered
      type(aambs_dimensions_t), intent(in) :: dims
      integer, intent(in) :: n_vvo, n_electrons, n_ao
      logical :: offers

      integer :: n_val

      offers = .false.
      if (.not. present(offered)) return
      if (.not. allocated(offered%orbitals)) return
      n_val = dims%n_valocc + n_vvo
      offers = offered%n_active == n_val .and. offered%n_inactive == dims%n_core &
               .and. offered%n_alpha + offered%n_beta == n_electrons - 2*dims%n_core &
               .and. size(offered%orbitals, 2) == n_val &
               .and. size(offered%orbitals, 1) == n_ao
   end function offers_valence_space

   subroutine propose_core(analysed, shells, dims, trial, occupations, offered, adopted)
      !! Which orbitals the analysis would take for the core, and their rivals
      !!
      !! The inactive orbitals where the calculation's own valence space is
      !! used, and otherwise the occupied ones with the most weight in the
      !! atoms' core shells, as `select_core_orbitals` has it.
      type(projected_orbitals_t), intent(in) :: analysed
      type(core_shells_t), intent(in) :: shells
      type(aambs_dimensions_t), intent(in) :: dims
      type(core_trial_t), intent(out) :: trial
      real(dp), intent(in), optional :: occupations(:)
      type(valence_wavefunction_t), intent(in), optional :: offered
      logical, intent(in) :: adopted
         !! `offered`'s active orbitals are the valence space

      real(dp), allocatable :: weight(:)
      logical, allocatable :: is_core(:), is_full(:)
      integer :: n_mo, i, k

      n_mo = size(analysed%coefficients, 2)
      allocate (is_full(n_mo))
      is_full = .false.
      if (present(occupations)) is_full = abs(occupations - 2.0_dp) < FULL_TOL
      if (adopted) then
         is_core = [(i <= dims%n_core, i=1, dims%n_occupied)]
      else
         call pick_core_orbitals(analysed%projection, shells, dims, is_core, weight)
      end if
      trial%core = pack([(i, i=1, dims%n_occupied)], is_core)
      is_full(trial%core) = .false.
      trial%also_full = pack([(i, i=1, n_mo)], is_full)
      trial%source = CORE_FROM_DENSITY
      if (present(offered)) trial%source = CORE_FROM_ACTIVE_SPACE
      if (.not. adopted) return
      trial%source = CORE_FROM_VALENCE_SHELL
      if (offered%ormas%n_subspaces > 1) then
         trial%lone_pairs_open = any(offered%ormas%min_electrons < offered%ormas%max_electrons)
      end if

      trial%n_undetermined = size(trial%also_full)
      do k = 1, offered%ormas%n_subspaces
         if (offered%ormas%min_electrons(k) == 2*offered%ormas%n_orbitals(k)) then
            trial%n_undetermined = trial%n_undetermined - offered%ormas%n_orbitals(k)
         end if
      end do
   end subroutine propose_core

   subroutine inherit_valence_ci(mol, offered, valence_quao, valence_internal, &
                                 n_core, n_active, na, nb, to_quao, declined)
      !! Whether a converged wave function is this one, and the rotation to it
      !!
      !! Returns `to_quao` allocated -- the rotation from the orbitals the
      !! offered CI vector is expanded in to the quasi-atomic ones -- when the
      !! offer can be taken up, and `declined` saying why when it cannot.
      !!
      !! **Nothing here is taken on trust.** A deck's active space is whatever
      !! the deck asked for, and the no-sharing analysis is defined on the full
      !! valence space. Four things have to hold, and the third is the one that
      !! cannot be read off a dimension:
      !!
      !!   1. There is a vector, a rectangle or a restricted space's `ci_flat`.
      !!   2. The counts agree -- same inactive, active and electrons.
      !!   3. The active orbitals **span the same space** as the valence-internal
      !!      set. A CASSCF has moved its orbitals, so equal dimensions prove
      !!      nothing; what proves it is that `<active|S|valence>` comes out
      !!      orthogonal, which two orthonormal bases of the same space give and
      !!      two bases of different spaces do not.
      !!   4. As many electrons of each spin as the state asked for has.
      !!
      !! Even then the energy is checked afterwards, in the caller: this routine
      !! establishes only that the offer is plausible.
      type(czt_molecule_t), intent(in) :: mol
      type(valence_wavefunction_t), intent(in) :: offered
      type(quao_result_t), intent(in) :: valence_quao
      real(dp), intent(in) :: valence_internal(:, :)
      integer, intent(in) :: n_core, n_active, na, nb
      real(dp), allocatable, intent(out) :: to_quao(:, :)
      character(len=:), allocatable, intent(out) :: declined

      real(dp), allocatable :: s_ao(:, :), work(:, :), to_valence(:, :)
      integer :: n_val

      declined = ""
      n_val = size(valence_internal, 2)

      if (.not. allocated(offered%ci) .and. .not. allocated(offered%ci_flat)) then
         declined = "it carries no coefficients"
         return
      end if
      if (offered%n_active /= n_active .or. offered%n_inactive /= n_core) then
         declined = "it has "//to_char(offered%n_active)//" active orbitals in "// &
                    to_char(offered%n_inactive)//" inactive, against "// &
                    to_char(n_active)//" in "//to_char(n_core)
         return
      end if
      if (offered%n_alpha /= na .or. offered%n_beta /= nb) then
         declined = "it holds "//to_char(offered%n_alpha)//" alpha and "// &
                    to_char(offered%n_beta)//" beta active electrons, against "// &
                    to_char(na)//" and "//to_char(nb)
         return
      end if
      if (.not. allocated(offered%orbitals)) then
         declined = "the orbitals its coefficients are expanded in did not come with it"
         return
      end if
      if (size(offered%orbitals, 2) /= n_active) then
         declined = "its orbital set is not the size its active space claims"
         return
      end if

      ! <active | S | valence-internal>. Orthogonal exactly when the two
      ! orthonormal sets span the same space, which is the question.
      call mol%overlap(s_ao)
      allocate (work(size(s_ao, 1), n_val), to_valence(n_active, n_val))
      call pic_gemm(s_ao, valence_internal, work)
      call pic_gemm(offered%orbitals, work, to_valence, transa="T")
      deallocate (work, s_ao)

      if (.not. rotation_is_orthogonal(to_valence)) then
         declined = "its active orbitals span a different space from the valence one, "// &
                    "by "//to_char(orthogonality_defect(to_valence))
         return
      end if

      ! Compose: active -> valence-internal -> quasi-atomic.
      allocate (to_quao(n_active, valence_quao%n_quao))
      call pic_gemm(to_valence, valence_quao%to_valence_internal, to_quao)
      deallocate (to_valence)
   end subroutine inherit_valence_ci

   pure subroutine sort_ascending(values, order)
      !! Index permutation putting `values` in ascending order
      !!
      !! Ascending because the interesting end is the low one: a single orbital
      !! that failed to become atomic says more than a dozen that succeeded.
      real(dp), intent(in) :: values(:)
      integer, allocatable, intent(out) :: order(:)

      integer :: n, i, j, pick, hold

      n = size(values)
      allocate (order(n))
      do i = 1, n
         order(i) = i
      end do
      do i = 1, n - 1
         pick = i
         do j = i + 1, n
            if (values(order(j)) < values(order(pick))) pick = j
         end do
         hold = order(i)
         order(i) = order(pick)
         order(pick) = hold
      end do
   end subroutine sort_ascending

   subroutine no_sharing_analysis(mol, full_quao, valence_quao, n_core, &
                                  atomic_numbers, natm, core_orbitals, &
                                  valence_internal, ci_route, unpaired, error, offered, &
                                  densities, minimal_basis, atom_charges)
      !! The no-sharing wave function, and what charge transfer is worth
      !!
      !! Three steps, of which only the first is expensive. A full valence CI is
      !! needed **expanded over the quasi-atomic orbitals** -- "how many
      !! electrons are on this atom" is a question only an atomic basis can
      !! answer. Its coefficients are then struck out wherever an atom is not
      !! neutral, and the energy of what remains is rebuilt from the projected
      !! density matrices.
      !!
      !! **There are two ways to reach that expansion and they are not equally
      !! good.** A full valence CI is invariant under rotation of its active
      !! orbitals, so the wave function can be had either by solving in the
      !! quasi-atomic basis directly (`NO_SHARING_CI_RESOLVE`) or by solving in
      !! the molecular orbital basis and carrying the vector across with the
      !! orbital transformation (`NO_SHARING_CI_TRANSFORM`, the default).
      !!
      !! Prefer the transform. The two matrices are the same to an orthogonal
      !! similarity, but the Davidson's starting vector and diagonal
      !! preconditioner both assume a dominant configuration the quasi-atomic
      !! basis does not have. The re-solve is kept as an independent route to
      !! the same number, which is the only thing that would catch the
      !! transformation being wrong.
      !!
      !! Either way `Psi` is the **lowest state of the spin asked for**, a
      !! singlet for a closed-shell deck. A wave function the calculation offers
      !! is taken as it converged it, if it has that spin. Of the `2S+1`
      !! components it is the one with `M_S = S`; every number here is a
      !! spin-free expectation value and is the same in all of them. Counting
      !! electrons on atoms is spin-free too, so `Psi-0` has the spin of `Psi`.
      !!
      !! The difference between the two energies is the charge-transfer
      !! stabilisation. `E(Psi-0)` must come out **above** `E(Psi)`, since a
      !! projection cannot lower a variational energy, and that is asserted.
      ! It is not the lowest root, which for O2 asked for as a singlet is the
      ! triplet's component, and not the lowest root of the symmetry one
      ! determinant has, which is where a Davidson started from one stops.
      type(czt_molecule_t), intent(in) :: mol
      type(quao_result_t), intent(in) :: full_quao, valence_quao
      integer, intent(in) :: n_core, natm
      integer, intent(in) :: atomic_numbers(:)
      real(dp), intent(in) :: core_orbitals(:, :)
         !! (n_ao, n_core) the molecular orbitals the core quasi-atomic ones were
         !! built from. They span the same space, so the inactive energy and the
         !! mean field are the same either way; they are here so the transform
         !! route can solve in a basis where the reference determinant is a
         !! determinant of the basis.
      real(dp), intent(in) :: valence_internal(:, :)
         !! (n_ao, n_val) the valence-internal orbitals, occupied valence
         !! followed by valence-virtual. `valence_quao%to_valence_internal` is
         !! the transformation from these to the quasi-atomic ones.
      integer, intent(in) :: ci_route
         !! `NO_SHARING_CI_TRANSFORM` or `NO_SHARING_CI_RESOLVE`
      integer, intent(in) :: unpaired
         !! `2S`, the alpha electrons in excess of the beta ones
      type(error_t), intent(inout) :: error
      type(valence_wavefunction_t), intent(in), optional :: offered
         !! A wave function the calculation already converged. Taken up only if
         !! it is over this same full valence space, and ignored on the resolve
         !! route, whose whole purpose is to arrive independently.
      type(valence_densities_t), intent(out), optional :: densities
         !! The density matrices of `Psi` and of `Psi-0` over the valence
         !! quasi-atomic orbitals, with the two energies: what the resolution
         !! of the energy of formation is built from.
      character(len=*), intent(in), optional :: minimal_basis
         !! The atomic minimal basis the orbitals were built on, which is
         !! where each atom's core count is read; absent is the default set
      integer, intent(in), optional :: atom_charges(:)
         !! (natm) electrons each atom lacks in `Psi-0`; absent is none

      real(dp), allocatable :: h_eff(:, :), eri_act(:, :, :, :)
      real(dp), allocatable :: dm1(:, :), dm2(:, :, :, :), ci(:, :)
      real(dp), allocatable :: mo_basis(:, :), string_rotation(:, :), beta_rotation(:, :)
      type(timing_report_t) :: ns
      real(dp), allocatable :: to_quao(:, :), spread_ci(:, :), flat(:)
      type(casci_result_t) :: cas
      type(link_table_t) :: alpha, beta
      integer, allocatable :: neutral(:)
      character(len=160) :: line
      character(len=:), allocatable :: declined
      character(len=:), allocatable :: spin_name
      real(dp) :: core_energy, e_psi, e_zero, recovered, e_check, s_squared, s_wanted
      integer :: n_active, n_valence_electrons, na, nb, iatom, core_orbitals_count
      integer :: valence_orbitals, n_kept, n_ao
      integer(int64) :: n_total, n_neutral
      logical :: inherited
      logical :: contained
         !! The wave function is a restricted one and the rotation to the
         !! quasi-atomic orbitals keeps it in its own space, so `flat` holds it
         !! and nothing is built over the complete one

      n_active = valence_quao%n_quao

      ! Neutral means each atom holding the valence electrons it owns.
      allocate (neutral(natm))
      n_valence_electrons = 0
      do iatom = 1, natm
         call aambs_element_counts(atomic_numbers(iatom), core_orbitals_count, &
                                   valence_orbitals, error, minimal_basis)
         if (error%has_error()) return
         neutral(iatom) = atomic_numbers(iatom) - 2*core_orbitals_count
         if (present(atom_charges)) neutral(iatom) = neutral(iatom) - atom_charges(iatom)
         n_valence_electrons = n_valence_electrons + neutral(iatom)
      end do
      if (mod(n_valence_electrons - unpaired, 2) /= 0 .or. &
          unpaired > n_valence_electrons) then
         call error%set(ERROR_VALIDATION, "the valence shell holds "// &
                        to_char(n_valence_electrons)//" electrons, which cannot have "// &
                        to_char(unpaired)//" unpaired.")
         return
      end if
      na = (n_valence_electrons + unpaired)/2
      nb = (n_valence_electrons - unpaired)/2
      s_wanted = 0.25_dp*real(unpaired*(unpaired + 2), dp)
      spin_name = state_name(unpaired)

      call logger%info("")
      call logger%info("  no-sharing analysis")
      write (line, "(a,i0,a,i0,a)") "     full valence CAS(", n_valence_electrons, &
         ",", n_active, ") over the quasi-atomic orbitals"
      call logger%info(trim(line))

      ! Before anything is built: a route that solves in the complete space
      ! can only do so where the space fits.
      if (present(offered) .and. ci_route == NO_SHARING_CI_RESOLVE) then
         if (offered%ormas%n_subspaces > 1) then
            call refuse_resolved_restriction(error)
            return
         end if
      end if
      if (ci_route == NO_SHARING_CI_RESOLVE) then
         call check_complete_valence_space(n_active, na, nb, "no_sharing_ci is "// &
                                           "'resolve', which solves a CI in it", error)
      else if (.not. present(offered)) then
         call check_complete_valence_space(n_active, na, nb, "the calculation has no "// &
                                           "multiconfigurational wave function, so "// &
                                           "one is solved for in it", error)
      end if
      if (error%has_error()) return

      ! The active-space Hamiltonian in the quasi-atomic basis. Needed on both
      ! routes -- the projected wave function's energy is built against it --
      ! and on the resolve route it is what the CI is solved in as well.
      call ns%start()
      call active_space_integrals(mol, full_quao%orbitals, n_core, n_active, &
                                  h_eff, eri_act, core_energy, error)
      if (error%has_error()) return
      call ns%lap("active space integrals")

      inherited = .false.
      contained = .false.
      if (ci_route == NO_SHARING_CI_RESOLVE) then
         call logger%info("     CI solved in the quasi-atomic basis")
         call run_czt_casci(mol, full_quao%orbitals, n_core, n_active, na, nb, &
                            cas, error, verbose=.false., lowest_of_spin=.true.)
         call check_valence_ci(cas, error)
         if (error%has_error()) return
         e_psi = cas%energy
         n_total = size(cas%ci_vector, kind=int64)
         ci = cas%ci_vector
         call ns%lap("valence CI")
         s_squared = spin_square_of_density(cas%dm2, na + nb)
         if (present(densities)) then
            densities%dm1 = cas%dm1
            densities%dm2 = cas%dm2
         end if
      else
         ! Is there already a wave function over this space? A full valence
         ! CASSCF has converged the very thing this analysis is about to
         ! converge again, differing only in which orbitals it is expanded in --
         ! which is a rotation, not a calculation.
         inherited = .false.
         if (present(offered)) then
            call inherit_valence_ci(mol, offered, valence_quao, valence_internal, &
                                    n_core, n_active, na, nb, to_quao, declined)
            if (allocated(to_quao)) then
               if (allocated(offered%ci_flat)) then
                  contained = rotation_stays_within(offered%ormas%first_orbital, to_quao)
               end if
               if (contained) then
                  ! No orbital moved between two subspaces, so the rotated wave
                  ! function is over the same determinants. Its density matrices
                  ! are wanted below in any case, and give the spin.
                  call transform_restricted_ci(offered%ormas, to_quao, offered%ci_flat, &
                                               flat, error)
                  if (error%has_error()) return
                  call ns%lap("transform")
                  call ormas_density_matrices(offered%ormas, flat, dm1, dm2, error)
                  if (error%has_error()) return
                  s_squared = spin_square_of_density(dm2, na + nb)
               else if (allocated(offered%ci_flat)) then
                  ! An occupation-restricted wave function, written out over the
                  ! complete space first. It has to be: a restricted space is
                  ! not closed under a rotation that mixes its subspaces, so the
                  ! rotated wave function has amplitude on determinants the
                  ! restriction excluded and there is nowhere in the restricted
                  ! space to put them.
                  call check_complete_valence_space(n_active, na, nb, "the "// &
                                                    "localization mixes the "// &
                                                    "occupation-restricted "// &
                                                    "subspaces and carries the wave "// &
                                                    "function out of its own space", error)
                  call scatter_restricted_ci(offered%ormas, offered%ci_flat, spread_ci, &
                                             error)
                  if (error%has_error()) return
                  s_squared = spin_squared(n_active, na, nb, spread_ci, error)
               else
                  s_squared = spin_squared(n_active, na, nb, offered%ci, error)
               end if
               if (error%has_error()) return
               if (abs(s_squared - s_wanted) > SPIN_TOL) then
                  declined = "it is not a "//spin_name//", <S^2> = "//to_char(s_squared)
                  deallocate (to_quao)
                  if (allocated(spread_ci)) deallocate (spread_ci)
                  if (allocated(dm1)) deallocate (dm1, dm2)
                  contained = .false.
               end if
            end if
            inherited = allocated(to_quao)
            if (.not. inherited) then
               call check_complete_valence_space(n_active, na, nb, "the converged "// &
                                                 "wave function cannot be taken over ("// &
                                                 declined//")", error)
               if (error%has_error()) return
               ! A warning and not a note: what follows is a decomposition of a
               ! *different* wave function from the one the calculation
               ! reported -- the full valence one this analysis is defined on,
               ! rather than whatever active space the deck asked for. GAMESS
               ! refuses outright at this point; this one builds its own wave
               ! function, so the result is still meaningful.
               call logger%warning("  the no-sharing analysis cannot take over the "// &
                                   "converged wave function ("//declined//"), so it "// &
                                   "solves for the lowest "//spin_name//" of the full "// &
                                   "valence space and decomposes that instead")
            end if
         end if

         if (inherited) then
            e_psi = offered%energy
            if (contained) then
               n_total = offered%ormas%n_determinants
               write (line, "(a,i0,a)") "     restricted wave function kept in its "// &
                  "own space of ", n_total, " determinants"
               call logger%info(trim(line))
            else if (allocated(offered%ci_flat)) then
               n_total = size(spread_ci, kind=int64)
               write (line, "(a,i0,a,i0,a)") "     restricted wave function written "// &
                  "out over the complete space (", size(offered%ci_flat, kind=int64), " of ", &
                  n_total, " determinants carried amplitude)"
               call logger%info(trim(line))
            else
               n_total = size(offered%ci, kind=int64)
            end if
         else
            ! Solve where the reference determinant dominates, then re-expand.
            n_ao = size(valence_internal, 1)
            allocate (mo_basis(n_ao, n_core + n_active))
            if (n_core > 0) mo_basis(:, 1:n_core) = core_orbitals
            mo_basis(:, n_core + 1:) = valence_internal
            call run_czt_casci(mol, mo_basis, n_core, n_active, na, nb, &
                               cas, error, verbose=.false., lowest_of_spin=.true.)
            call check_valence_ci(cas, error)
            if (error%has_error()) return
            e_psi = cas%energy
            n_total = size(cas%ci_vector, kind=int64)
            to_quao = valence_quao%to_valence_internal
            call ns%lap("valence CI")
         end if

         if (.not. contained) then
            call string_rotation_matrix(to_quao, na, string_rotation, error)
            if (nb == na) then
               beta_rotation = string_rotation
            else
               call string_rotation_matrix(to_quao, nb, beta_rotation, error)
            end if
            if (error%has_error()) return
            call ns%lap("string rotation")
         end if
         if (contained) then
            continue
         else if (inherited .and. allocated(spread_ci)) then
            call transform_ci_vector(string_rotation, beta_rotation, spread_ci, &
                                     ci, error)
         else if (inherited) then
            call transform_ci_vector(string_rotation, beta_rotation, offered%ci, &
                                     ci, error)
         else
            call transform_ci_vector(string_rotation, beta_rotation, cas%ci_vector, &
                                     ci, error)
         end if
         if (error%has_error()) return
         if (.not. contained) call ns%lap("transform")
         if (contained) then
            write (line, "(a,i0,a)") "     the converged wave function transformed, "// &
               "no CI solved here (", offered%ormas%n_subspaces, &
               " subspaces rotated apart)"
         else if (inherited) then
            write (line, "(a,i0,a,i0,a)") "     the converged wave function "// &
               "transformed, no CI solved here (", size(string_rotation, 1), " x ", &
               size(beta_rotation, 1), " string rotation)"
         else
            write (line, "(a,i0,a,i0,a)") "     CI solved in the molecular orbital "// &
               "basis and transformed (", size(string_rotation, 1), " x ", &
               size(beta_rotation, 1), " string rotation)"
         end if
         call logger%info(trim(line))

         ! The transformed vector is the same state, so its energy against the
         ! quasi-atomic Hamiltonian is the energy it was solved at. This is the
         ! check the whole route rests on: it tests the string minors, their
         ! signs and the orbital transformation together, and nothing else here
         ! would notice any of them being wrong.
         if (.not. contained) then
            call build_link_table(n_active, na, alpha, error)
            call build_link_table(n_active, nb, beta, error)
            if (error%has_error()) return
            call active_space_rdms(ci, alpha, beta, dm1, dm2, error)
            if (error%has_error()) return
            call alpha%destroy()
            call beta%destroy()
         end if
         e_check = rdm_energy(h_eff, eri_act, dm1, dm2) + core_energy
         s_squared = spin_square_of_density(dm2, na + nb)
         call ns%lap("invariance check (density matrices)")
         if (present(densities)) then
            ! The wave function's own density matrices over the quasi-atomic
            ! orbitals, already paid for by the check above.
            call move_alloc(dm1, densities%dm1)
            call move_alloc(dm2, densities%dm2)
         else
            deallocate (dm1, dm2)
         end if
         if (abs(e_check - e_psi) > 1.0e-9_dp) then
            ! Concatenated rather than written into `line`, which is 160
            ! characters and would overflow the record on the one path where
            ! being readable matters most.
            call error%set(ERROR_VALIDATION, "the transformed CI vector has a "// &
                           "different energy from the one it was solved at, by "// &
                           to_char(e_check - e_psi)//" hartree. The state does not "// &
                           "change under a rotation that stays in the space it is "// &
                           "expanded in, so the transformation is wrong.")
            return
         end if
         if (allocated(string_rotation)) deallocate (string_rotation, beta_rotation)
         deallocate (to_quao)
      end if

      if (present(offered) .and. .not. inherited) then
         if (offered%energy /= 0.0_dp) then
            write (line, "(a,f18.12,a,f18.12)") "     decomposing E = ", e_psi, &
               " rather than the calculation's ", offered%energy
            call logger%warning(trim(line))
         end if
      end if

      if (abs(s_squared - s_wanted) > SPIN_TOL) then
         ! The penalty on spin was not enough, or the space has no such state
         ! to find.
         call error%set(ERROR_VALIDATION, "the full valence wave function the "// &
                        "no-sharing analysis found is not a "//spin_name//" (<S^2> = "// &
                        to_char(s_squared)//"), and this analysis resolves the "// &
                        "lowest state of the multiplicity asked for and nothing else.")
         return
      end if

      ! What the route cost. The two solve the same matrix to an orthogonal
      ! similarity, so a difference here is the starting vector and the
      ! preconditioner and nothing else. An inherited wave function has no
      ! iterations of its own to report.
      if (.not. inherited) then
         write (line, "(a,i0,a,i0,a)") "     CI iterations        ", cas%iterations, &
            " (", cas%sigma_products, " sigma products)"
         call logger%info(trim(line))
      end if

      if (contained) then
         call project_no_sharing_restricted(offered%ormas, valence_quao%atom_of, natm, &
                                            neutral, flat, recovered, n_neutral, error)
      else
         call project_no_sharing(valence_quao%atom_of, natm, neutral, na, nb, ci, &
                                 recovered, n_kept, error)
         n_neutral = n_kept
      end if
      if (error%has_error()) return
      call ns%lap("neutral projection")

      ! The energy of the projection, from its own density matrices against the
      ! same active-space Hamiltonian the CI used.
      if (contained) then
         call ormas_density_matrices(offered%ormas, flat, dm1, dm2, error)
      else
         call build_link_table(n_active, na, alpha, error)
         call build_link_table(n_active, nb, beta, error)
         if (error%has_error()) return
         call active_space_rdms(ci, alpha, beta, dm1, dm2, error)
         call alpha%destroy()
         call beta%destroy()
      end if
      if (error%has_error()) return
      e_zero = rdm_energy(h_eff, eri_act, dm1, dm2) + core_energy
      call ns%lap("projected density matrices")
      if (present(densities)) then
         densities%dm1_zero = dm1
         densities%dm2_zero = dm2
         densities%energy = e_psi
         densities%energy_zero = e_zero
         densities%neutral_weight = recovered
         densities%s_squared = s_squared
      end if
      call ns%finish()
      call ns%report("no-sharing", .true.)

      write (line, "(a,i0,a,i0,a,f8.2,a)") "     neutral determinants ", n_neutral, &
         " of ", n_total, ", holding ", 100.0_dp*recovered, "% of the squared norm"
      call logger%info(trim(line))
      ! Printed to twelve figures because it is checkable: a full valence CI is
      ! invariant under rotation of its active orbitals, so this must equal the
      ! same CAS run over the ordinary molecular orbitals.
      write (line, "(4x,a24,f18.12,a)") "E(Psi)", e_psi, " hartree"
      call logger%info(trim(line))
      write (line, "(4x,a24,f18.12,a)") "E(Psi-0)", e_zero, " hartree"
      call logger%info(trim(line))
      ! Never below zero; rounding leaves a singlet's a hair under it.
      write (line, "(4x,a24,f10.4)") "<S^2> of Psi", max(s_squared, 0.0_dp)
      call logger%info(trim(line))
      if (.not. inherited) then
         call logger%info("     Psi is the lowest "//spin_name//" of this space. States of "// &
                          "another spin are not looked for, and one may lie below it.")
      end if
      write (line, "(4x,a24,f16.6,a,f12.3,a)") "charge transfer", e_psi - e_zero, &
         " hartree", (e_psi - e_zero)*HARTREE_TO_KCALMOL, " kcal/mol"
      call logger%info(trim(line))

      ! A projection cannot lower a variational energy. If it appears to, the
      ! coefficients being struck out were not this wave function's.
      if (e_zero < e_psi - 1.0e-10_dp) then
         call error%set(ERROR_VALIDATION, "the no-sharing wave function came out below "// &
                        "the one it was projected from, which a projection cannot do. "// &
                        "The determinants struck out did not belong to this space.")
         return
      end if
   end subroutine no_sharing_analysis

   function state_name(unpaired) result(name)
      !! "singlet", "doublet", ... for `2S` unpaired electrons
      integer, intent(in) :: unpaired
      character(len=:), allocatable :: name

      select case (unpaired)
      case (0)
         name = "singlet"
      case (1)
         name = "doublet"
      case (2)
         name = "triplet"
      case (3)
         name = "quartet"
      case default
         name = "state of multiplicity "//to_char(unpaired + 1)
      end select
   end function state_name

   subroutine refuse_resolved_restriction(error)
      !! `no_sharing_ci: "resolve"` beside an occupation-restricted wave function
      !!
      !! The CI it solves again is the complete space's, whose wave function is
      !! another one with a lower energy than the calculation's.
      type(error_t), intent(inout) :: error

      if (error%has_error()) return
      call error%set(ERROR_VALIDATION, "properties.bonding_analysis.no_sharing_ci "// &
                     "'resolve' with an occupation-restricted wave function "// &
                     "(keywords.mcscf.ormas) is not implemented: the CI is solved again "// &
                     "over the complete space, which drops the restriction and resolves "// &
                     "another wave function than the calculation's. Use 'transform', "// &
                     "the default.")
   end subroutine refuse_resolved_restriction

   subroutine check_valence_ci(cas, error)
      !! Refuse a full valence CI that stopped before it converged
      !!
      !! The density matrices are first order in what is left of the residual,
      !! and a root that has not converged is not known to be the lowest.
      type(casci_result_t), intent(in) :: cas
      type(error_t), intent(inout) :: error

      if (error%has_error() .or. cas%converged) return
      call error%set(ERROR_VALIDATION, "the full valence CI behind the no-sharing "// &
                     "analysis did not converge in "//to_char(cas%iterations)// &
                     " iterations, so there is no wave function to resolve.")
   end subroutine check_valence_ci

end module mqc_czt_bonding
