!! Quantum chemistry calculation result containers
module mqc_result_types
   !! Energy, gradient and property containers, and the MPI transfer of one.
   use pic_types, only: dp, int32, int64
   use pic_mpi_lib, only: comm_t, isend, irecv, send, recv, wait, request_t, MPI_Status
   use mqc_error, only: error_t
   use mqc_quao_rows, only: quao_rows_t
   use mqc_ieda_formation_types, only: ieda_formation_t
   use mqc_quao_correlating_types, only: quao_correlating_t
   use mqc_rigid_gradient, only: rigid_gradient_t
   use mqc_calculation_defaults, only: N_COUPLING_TERMS, &
                                       STATE_SPIN_UNKNOWN, STATE_SPIN_SINGLET, &
                                       STATE_SPIN_TRIPLET, STATE_SPIN_UNRESTRICTED, &
                                       STATE_SPIN_SPIN_FLIP
   implicit none
   private

   public :: mp2_energy_t          !! MP2 energy components type
   public :: cc_energy_t           !! Coupled cluster energy components type
   public :: energy_t              !! Energy components type
   public :: calculation_result_t  !! Main result container type
   public :: SCF_UNKNOWN, SCF_CONVERGED, SCF_NOT_CONVERGED
   public :: STATE_SPIN_UNKNOWN, STATE_SPIN_SINGLET, STATE_SPIN_TRIPLET
   public :: STATE_SPIN_UNRESTRICTED, STATE_SPIN_SPIN_FLIP
   public :: frontier_orbitals
   public :: scf_not_converged_message
   public :: scf_status_label
   public :: correlation_parts

   integer, parameter, public :: N_CORRELATION_PARTS = 8
      !! How many pieces `correlation_parts` splits a correlation energy into
   character(len=*), parameter :: PART_MP2_SS = "mp2_same_spin"
   character(len=*), parameter :: PART_MP2_OS = "mp2_opposite_spin"
   character(len=*), parameter :: PART_F12 = "f12"
   character(len=*), parameter :: PART_CABS_S = "cabs_singles"
   character(len=*), parameter :: PART_CC_S = "cc_singles"
   character(len=*), parameter :: PART_CC_D = "cc_doubles"
   character(len=*), parameter :: PART_CC_T = "cc_triples"
   character(len=*), parameter :: PART_NEVPT2 = "nevpt2"
   character(len=17), parameter, public :: CORRELATION_PART_NAMES(N_CORRELATION_PARTS) = &
                                           [character(len=17) :: PART_MP2_SS, PART_MP2_OS, &
                                                                  PART_CC_S, PART_CC_D, PART_CC_T, &
                                                                  PART_NEVPT2, PART_F12, PART_CABS_S]
      !! The names those pieces are reported under, in the order they come

   integer, parameter :: SCF_UNKNOWN = 0
      !! The method did not say. Not a claim that it converged.
   integer, parameter :: SCF_CONVERGED = 1
      !! Reached its energy and density thresholds
   integer, parameter :: SCF_NOT_CONVERGED = 2
      !! Ran out of iterations. The energy is whatever the last cycle held --
      !! a number of the right magnitude, so an expansion that sums it is
      !! silently wrong.
   public :: mbe_result_t          !! MBE aggregated result container type
   public :: result_send, result_isend  !! Send result over MPI
   public :: result_recv, result_irecv  !! Receive result over MPI

   ! `STATE_SPIN_*` are defined in `mqc_calculation_defaults` and re-exported
   ! above, `STATE_SPIN_UNRESTRICTED` among them. They are declared beside the
   ! excitation solver's other constants so that a backend can write the label
   ! without importing this module, which carries `pic_mpi_lib` for the result
   ! transfer below.

   ! SCS-MP2 scaling parameters
   real(dp), parameter :: SCS_SS_SCALE = 1.0_dp/3.0_dp  !! SCS same-spin scaling factor
   real(dp), parameter :: SCS_OS_SCALE = 1.2_dp         !! SCS opposite-spin scaling factor

   type :: mp2_energy_t
      !! Container for MP2 energy components (SS/OS)
      real(dp) :: ss = 0.0_dp  !! Same-spin correlation energy (Hartree)
      real(dp) :: os = 0.0_dp  !! Opposite-spin correlation energy (Hartree)
      ! Spin-component scaling, applied by `total` rather than folded into ss
      ! and os, so those stay the numbers the theory produced. Both default to
      ! one, which is plain MP2.
      real(dp) :: ss_scale = 1.0_dp
      real(dp) :: os_scale = 1.0_dp
   contains
      procedure :: total => mp2_total           !! Compute total MP2 correlation
      procedure :: scs => mp2_scs               !! Compute SCS-MP2 correlation
      procedure :: reset => mp2_reset           !! Reset both components to zero
      procedure :: check_stability => mp2_check_stability  !! Check for positive energies (instability)
   end type mp2_energy_t

   type :: cc_energy_t
      !! Container for coupled cluster energy components
      real(dp) :: singles = 0.0_dp   !! Singles contribution (Hartree)
      real(dp) :: doubles = 0.0_dp   !! Doubles contribution (Hartree)
      real(dp) :: triples = 0.0_dp   !! Triples contribution (Hartree)
   contains
      procedure :: total => cc_total            !! Compute total CC correlation
      procedure :: reset => cc_reset            !! Reset all components to zero
      procedure :: check_stability => cc_check_stability  !! Check for positive energies (instability)
   end type cc_energy_t

   type :: f12_energy_t
      !! What explicit correlation adds to an MP2 or coupled cluster energy
      real(dp) :: correction = 0.0_dp
         !! To the correlation energy (Hartree)
      real(dp) :: cabs_singles = 0.0_dp
         !! To the Hartree-Fock energy, from singles into the complementary
         !! space (Hartree)
   contains
      procedure :: total => f12_total           !! Both together
   end type f12_energy_t

   type :: energy_t
      !! Container for quantum chemistry energy components
      !!
      !! The total is `scf + dispersion + dh_pt2 + solvation + mp2%total() +
      !! cc%total() + f12%total() + mrpt2`.
      real(dp) :: scf = 0.0_dp           !! SCF/HF/KS reference energy (Hartree)
      real(dp) :: dispersion = 0.0_dp
         !! Empirical dispersion, from `keywords.dft.dispersion`. Kept out of
         !! `scf` rather than folded into it: it is not a functional of the
         !! density, it converges nothing, and a total that hides it cannot be
         !! compared with a published DFT-D number or with the same geometry run
         !! without it.
      real(dp) :: dh_pt2 = 0.0_dp
         !! The perturbative part of a double hybrid's *functional*.
      real(dp) :: solvation = 0.0_dp
         !! A continuum's free energy evaluated once, after the wave function,
         !! with a density the SCF did not converge -- `keywords.pcm.correlation
         !! "ptd"`. Zero whenever the continuum was part of the SCF, whose
         !! energy then carries it inside `scf`.
      type(mp2_energy_t) :: mp2          !! MP2 correlation components
      type(f12_energy_t) :: f12          !! Explicitly correlated parts of either
      type(cc_energy_t) :: cc            !! Coupled cluster correlation components
      real(dp) :: mrpt2 = 0.0_dp
         !! A multireference perturbation correction, NEVPT2, added to the
         !! CASSCF or CASCI energy held in `scf`
      ! add more as needed, also need to modify the total energy function
   contains
      procedure :: total => energy_total     !! Compute total energy from components
      procedure :: reset => energy_reset     !! Reset all components to zero
   end type energy_t

   type :: calculation_result_t
      !! Container for quantum chemistry calculation results
      !!
      !! Each quantity carries a `has_*` flag saying whether it was filled in.
      type(energy_t) :: energy                  !! Energy components (Hartree)
      real(dp), allocatable :: gradient(:, :)   !! Energy gradient (3, natoms) (Hartree/Bohr)
      type(rigid_gradient_t) :: fragment_gradient
         !! The gradient of an EFP2 run, whose fragments are rigid: six numbers
         !! each, of which `gradient` is then a per-atom spreading. Filled when
         !! `has_fragment_gradient`, on rank zero, and not sent between ranks.
      logical :: has_fragment_gradient = .false.
      real(dp), allocatable :: sigma(:, :)
         !! (3, 3) dE/d(strain), Hartree: minus the virial, and the stress times the volume
      real(dp), allocatable :: hessian(:, :)    !! Energy hessian (future implementation)
      real(dp), allocatable :: dipole(:)        !! Dipole moment vector (3) (Debye)
      real(dp), allocatable :: dipole_derivatives(:, :)  !! Dipole derivatives (3, 3N) in a.u. for IR intensities
      real(dp), allocatable :: polarizability_derivatives(:, :)
         !! (6, 3N) in Bohr^2, components xx, yy, zz, xy, xz, yz, for Raman
         !! activities; allocated when `properties.raman` asked
      real(dp) :: polarizability(3, 3) = 0.0_dp   !! Static, Bohr^3
      logical :: has_polarizability = .false.
         !! `polarizability` was filled in. Set only on the rank that
         !! computed it: the tensor is not sent between ranks.
      real(dp), allocatable :: bond_orders(:, :)
         !! Bond orders, (natoms, natoms), symmetric with a zero diagonal.
         !!
         !! Filled either by an xTB single point (Wiberg-Mayer, in that
         !! Hamiltonian's own minimal basis) or from a converged ab initio
         !! density (Mayer, in the AO basis). Those are different quantities
         !! and only agree to a trend, so `bond_order_scheme` says which one is
         !! here and a consumer that ignores it is comparing two numbers that
         !! were never the same number.
      real(dp), allocatable :: bond_order_valences(:)
         !! (natoms) `sum_B B_AB`, the valence each atom's orders add up to.
         !! Free once the matrix exists and the column a reader looks at first.
      character(len=16) :: bond_order_scheme = ""
         !! Which definition produced them: "mayer" or "xtb". Empty means
         !! nothing has.
      real(dp), allocatable :: nmr_shielding(:, :, :)
         !! (3, 3, natoms) nuclear magnetic shielding tensors in ppm, when
         !! `properties.nmr` asked. First index the field's direction, second
         !! the nuclear moment's; not symmetric.
      real(dp), allocatable :: nmr_diamagnetic(:, :, :), nmr_paramagnetic(:, :, :)
         !! Its two parts, same shape. Only their sum is gauge independent.
      real(dp), allocatable :: nmr_probes(:, :)
         !! (3, n) Bohr: the points of `properties.nmr.probes`, when given.
      real(dp), allocatable :: nmr_probe_shielding(:, :, :)
         !! (3, 3, n) ppm, indexed as `nmr_shielding`: the shielding tensor
         !! at each probe. A nucleus-independent chemical shift is the
         !! negative of its isotropic part.
      real(dp), allocatable :: electric_field_gradient(:, :, :)
         !! (3, 3, natoms) the electric field gradient at each nucleus in
         !! atomic units, when `properties.electric_field_gradient` asked.
         !! Symmetric and traceless.
      real(dp), allocatable :: spin_spin_coupling(:, :)
         !! (n_atoms, n_atoms) reduced indirect spin-spin couplings in atomic
         !! units, from `properties.spin_spin_coupling`: the sum of the terms
         !! that were computed. Symmetric, zero on the diagonal; unallocated
         !! when not asked for.
      real(dp), allocatable :: spin_spin_terms(:, :, :)
         !! (n_atoms, n_atoms, N_COUPLING_TERMS) the same, term by term,
         !! indexed by `COUPLING_*`. Unallocated where a backend computes the
         !! Fermi-contact term alone, which `spin_spin_coupling` then is.
      logical :: spin_spin_has(N_COUPLING_TERMS) = .false.
         !! Which terms `spin_spin_terms` holds; the others are zero there.
      real(dp), allocatable :: iao_charges(:)
         !! (natoms) intrinsic atomic orbital charges, when
         !! `properties.intrinsic_orbitals` asked
      real(dp), allocatable :: ibo_populations(:, :)
         !! (natoms, n_occ) the share of each intrinsic bond orbital on each
         !! atom; a column sums to one
      real(dp), allocatable :: iao_spin_populations(:)
         !! (natoms) alpha minus beta intrinsic populations; allocated only
         !! for an unrestricted reference
      real(dp), allocatable :: ibo_populations_beta(:, :)
         !! (natoms, n_beta) the beta bond orbitals of an unrestricted
         !! reference, `ibo_populations` then holding alpha's. Each orbital
         !! holds one electron there and two otherwise.
      integer :: ibo_exponent = 0
         !! The localisation exponent those orbitals were found with
      logical :: has_intrinsic_orbitals = .false.
      real(dp), allocatable :: natural_occupations(:)
         !! Occupations of the natural orbitals, descending, when
         !! `properties.natural_orbitals` asked. One per retained orbital, both
         !! spins summed, so between zero and two.
      character(len=32) :: natural_orbital_density = ""
         !! Which density they diagonalise: "scf", "unrestricted scf" or
         !! "ri-mp2 relaxed". Occupations of different densities are not
         !! comparable, so the name travels with them.
      real(dp) :: natural_unpaired_linear = 0.0_dp
         !! `sum min(n, 2 - n)` over those occupations
      real(dp) :: natural_unpaired_quadratic = 0.0_dp
         !! `sum n^2 (2 - n)^2` over them
      integer :: natural_fractional = 0
         !! How many lie between 0.02 and 1.98
      logical :: has_natural_orbitals = .false.

      ! Atomic partial charges, when `properties.charges` asked for them.
      real(dp), allocatable :: atomic_charges(:)
         !! (natoms) nuclear charge minus the electrons assigned to the atom, so
         !! positive is electron-poor.
      real(dp), allocatable :: spin_populations(:)
         !! (natoms) the same partition applied to `P_alpha - P_beta`, so it
         !! sums to `n_alpha - n_beta`. Allocated only for an unrestricted
         !! reference under Mulliken; CHELPG fits the electrostatic potential,
         !! which has no spin analogue.
      character(len=32) :: analysis_density = ""
         !! Which density the charges and bond orders partitioned: "scf" or
         !! "ri-mp2 relaxed". Empty when neither was computed.
      character(len=16) :: charge_scheme = ""
         !! Which partition produced them. Two schemes disagree by design, so a
         !! charge without its scheme is not interpretable.
      logical :: has_charges = .false.

      ! Intrinsic energy decomposition, when `properties.bonding_analysis`
      ! asked for one. Hartree throughout, as everything here is; the printed
      ! tables convert.

      real(dp), allocatable :: ieda_atom(:)
         !! (natoms) everything that happens inside one atom -- its own kinetic
         !! energy, its electrons in its own nuclear field, its own repulsion.
         !! An atom deformed by the molecule, not a free one.
      real(dp), allocatable :: ieda_free_atom(:)
         !! (natoms) the same atom on its own. `ieda_atom - ieda_free_atom` is
         !! what it cost to prepare it in the shape the molecule needs.
      real(dp), allocatable :: ieda_pair(:, :)
         !! (natoms, natoms) everything that exists only because two atoms are
         !! both present. **The full pair energy sits in both (A,B) and (B,A)**,
         !! which is the convention the decomposition itself uses, so the total
         !! is `sum(ieda_atom) + 0.5*sum(ieda_pair)` and not a triangle sum.
      real(dp), allocatable :: ieda_classical(:, :)
         !! (natoms, natoms) the part of the pair energy an electrostatic model
         !! could produce; the remainder is interference.
      real(dp) :: ieda_formation = 0.0_dp
         !! The energy of formation: the molecule against its free atoms.
      logical :: has_ieda = .false.
      type(ieda_formation_t) :: formation_resolution
         !! The energy of formation resolved into the contributions of Del
         !! Angel Cruz, Gordon and Ruedenberg's Table 1, when
         !! `properties.bonding_analysis.adaptation_split` asked for it. Its
         !! own `available` says whether it ran. Not sent between ranks: the
         !! resolution is refused in a fragmented run.
      type(quao_correlating_t) :: quao_correlating
         !! What a correlated density holds outside the quasi-atomic orbitals,
         !! assigned to atoms, when `properties.bonding_analysis` ran on one
         !! with a minimal basis that carries atomic correlating shells. Its
         !! own `available` says whether it was built. Not sent between
         !! ranks: nothing assembles it over fragments, and the config
         !! adapter refuses the fragmented run that would compute it.
      type(quao_rows_t) :: quao_rows
         !! The quasi-atomic bonds and delocalization tables, and atom-pair
         !! sums, in this calculation's own atom numbering, caps included
      logical :: has_quao_rows = .false.
      real(dp), allocatable :: fukui_plus(:)
         !! Condensed Fukui index for nucleophilic attack, per atom
      real(dp), allocatable :: fukui_minus(:)   !! ... for electrophilic attack
      real(dp), allocatable :: fukui_dual(:)    !! `f+ - f-`
      real(dp) :: fukui_ip = 0.0_dp             !! E(N-1) - E(N)
      real(dp) :: fukui_ea = 0.0_dp             !! E(N) - E(N+1)
      real(dp) :: fukui_hardness = 0.0_dp
      real(dp) :: fukui_electrophilicity = 0.0_dp
      logical :: fukui_anion_bound = .true.
         !! False when the anion is unbound, in which case `f+` describes an
         !! orbital the basis invented and nothing about the numbers says so.
      character(len=16) :: fukui_scheme = ""
      logical :: has_fukui = .false.

      ! Linear-response excited states, when `keywords.excited_states` asked
      ! for any. Every per-state array below runs over the same states in the
      ! same order, lowest excitation first. The energies and spins arrive
      ! with the spectrum; the moments arrive with the properties, which are
      ! computed after it and can fail on their own, so a spectrum without
      ! them is a state this type has to be able to hold.
      real(dp), allocatable :: excitation_energies(:)
         !! (n_states) vertical excitation energies in Hartree, above the
         !! reference total energy rather than absolute.
      real(dp), allocatable :: excited_total_energies(:)
         !! (n_states) each excited state's own total energy, `E_SCF + w`, in
         !! Hartree. Carried rather than left to the consumer because the
         !! reference energy a fragment's spectrum sits on is that fragment's,
         !! not the one printed beside it.
      real(dp), allocatable :: oscillator_strengths(:)
         !! (n_states) dimensionless length-gauge oscillator strengths. Exactly
         !! zero for a triplet, which is a real value and not a missing one.
      real(dp), allocatable :: oscillator_strengths_velocity(:)
         !! (n_states) the same strengths in the velocity gauge. The two
         !! agree only in a complete basis, so both are reported: the gap
         !! between them measures the basis rather than the solve.
      real(dp), allocatable :: transition_dipoles(:, :)
         !! (3, n_states) transition dipole moments in atomic units, with the
         !! origin at the nuclear charge centroid.
      real(dp), allocatable :: transition_velocities(:, :)
         !! (3, n_states) the same transitions in the velocity gauge, atomic
         !! units: the imaginary part of `<0|p|n>`. The length-gauge partner
         !! of a row is the one directly above it, and comparing the two is
         !! what the second gauge is reported for.
      real(dp), allocatable :: transition_dipole_origin(:)
         !! (3) where the length-gauge dipoles were measured from, in Bohr.
         !! One origin for the whole spectrum. A transition dipole is origin
         !! independent for a neutral transition density, so this says which
         !! convention was used rather than changing the numbers.
      real(dp), allocatable :: nto_leading_weight(:)
         !! (n_states) the largest natural transition orbital weight, between
         !! zero and one. One says the root is exactly one orbital pair.
      real(dp), allocatable :: excited_spin_square(:)
         !! (n_states) `<S^2>` of each root, for the routes that compute it:
         !! spin-flip states, whose multiplicity is otherwise unknown.
      integer, allocatable :: state_spin(:)
         !! (n_states) which spin each root carries, as `STATE_SPIN_*`. Carried
         !! per state rather than once for the run because a `spin: "both"`
         !! deck interleaves singlets and triplets in one ordered list, and
         !! nothing in an excitation energy says which kind it is.
      logical :: has_excited_states = .false.

      ! Spin-orbit coupling of the roots above, when
      ! `keywords.excited_states.spin_orbit` asked for it. All six are
      ! allocated together or not at all; see `mqc_czt_soc_tda` for what each is.
      integer, allocatable :: soc_singlet_states(:)
         !! (n_singlets) where each singlet sits among the roots, 1-based
      integer, allocatable :: soc_triplet_states(:)
         !! (n_triplets) where each triplet sits among the roots, 1-based
      real(dp), allocatable :: soc_ground_triplet(:)
         !! (n_triplets) `sqrt(sum_M |<S_0|H_SO|T_n,M>|^2)`, Hartree
      real(dp), allocatable :: soc_singlet_triplet(:, :)
         !! (n_singlets, n_triplets) the same between excited singlets and
         !! triplets, Hartree
      real(dp), allocatable :: soc_level_energies(:)
         !! (1 + n_singlets + 3 n_triplets) the spin-orbit levels, ascending,
         !! Hartree relative to the spin-free ground state
      real(dp), allocatable :: soc_level_singlet_weight(:)
         !! (1 + n_singlets + 3 n_triplets) each level's ground and singlet
         !! weight, 0 to 1
      real(dp), allocatable :: soc_level_oscillator_strength(:)
         !! (1 + n_singlets + 3 n_triplets) length gauge, from the lowest level
      integer :: soc_lowest_triplet = 0
         !! Where the lowest triplet sits among the roots, 1-based
      integer, allocatable :: soc_phosphorescence_levels(:)
         !! (3g) the levels the lowest triplet's components went to, ascending,
         !! for a lowest triplet of spatial degeneracy g
      real(dp), allocatable :: soc_phosphorescence_weight(:)
         !! (3g) the lowest triplet manifold's weight in each, 0 to 1
      real(dp), allocatable :: soc_phosphorescence_rates(:)
         !! (3g) radiative rate of each to the lowest level, s^-1
      real(dp) :: soc_phosphorescence_lifetime = 0.0_dp
         !! Seconds, the 3g sublevels equally populated; 0 when no rate is

      ! State-averaged CASSCF, when `keywords.mcscf.n_states` asked for more
      ! than one. `energy%scf` is `E_SA = sum_J w_J E_J`, the quantity the
      ! orbitals were actually optimised against -- these five carry what it
      ! was built from and, for a Gradient driver, every requested root's own
      ! gradient.
      ! TODO(mqc): not threaded through `result_send`/`result_recv` (and their
      ! `i`-prefixed twins) below, unlike the excited-states arrays beside
      ! them. Unreachable today: the reader's `check_state_averaged_run` refuses
      ! `n_states > 1` on a fragmented deck, and `mqc_driver` refuses it again
      ! for callers that never come through one. Lifting either without adding
      ! these to the wire would silently drop them.
      real(dp), allocatable :: mcscf_state_energies(:)
         !! (n_states) every state's own total energy, in the order `weights`
         !! was given.
      real(dp), allocatable :: mcscf_state_spins(:)
         !! (n_states) `<S^2>` of each state above, same order.
      real(dp), allocatable :: mcscf_state_weights(:)
         !! (n_states) the weights `E_SA` was built from.
      real(dp), allocatable :: mcscf_state_gradients(:, :, :)
         !! (3, n_atoms, size(mcscf_gradient_roots)) the analytic nuclear
         !! gradient of each root named in `mcscf_gradient_roots`, from
         !! `czt_sa_casscf_gradients`. Unallocated unless a Gradient driver
         !! asked for a state-averaged CASSCF. The top-level `gradient` is
         !! `dE_SA/dR`, not any one of these.
      integer, allocatable :: mcscf_gradient_roots(:)
         !! (size(mcscf_state_gradients, 3)) 1-based root index each slice of
         !! `mcscf_state_gradients` belongs to, in the order computed.
      integer, allocatable :: mcscf_nac_pairs(:, :)
         !! (2, n_pairs) 1-based `[state_i, state_j]` each slice of the NAC
         !! arrays below belongs to, from `keywords.mcscf.nac_pairs`.
      real(dp), allocatable :: mcscf_nac_couplings(:, :, :)
         !! (3, n_atoms, n_pairs) `d_IJ`, 1/Bohr, from `czt_sa_casscf_nacs`.
      real(dp), allocatable :: mcscf_nac_interstate(:, :, :)
         !! (3, n_atoms, n_pairs) `h_IJ = (E_J - E_I) d_IJ`, Hartree/Bohr.
      real(dp), allocatable :: mcscf_nac_csf(:, :, :)
         !! (3, n_atoms, n_pairs) the CSF-term part of `mcscf_nac_interstate`.
      real(dp), allocatable :: mcscf_nac_energy_diff(:)
         !! (n_pairs) `E_J - E_I`, Hartree.
      real(dp), allocatable :: mcscf_interstate_coupling(:, :)
         !! (3, n_atoms) `h_IJ` alone, Hartree/Bohr, without the CSF term, for
         !! the pair `mcscf_config_t%interstate_pair` names. Defined at a
         !! degeneracy, where the arrays above are refused. Never written out:
         !! its reader is the conical intersection search.
      real(dp), allocatable :: mcscf_orbitals(:, :)
         !! (n_ao, n_mo) the converged CASSCF orbitals, beside
         !! `mcscf_interstate_coupling` and for the same reader: they start the
         !! next geometry on the solution this one converged to. Set only when
         !! `mcscf_config_t%keep_orbitals` asks.
      integer :: mcscf_orbital_space(4) = 0
         !! Inactive and active orbitals, active alpha and beta electrons, for
         !! the array above.
      logical :: has_mcscf_states = .false.

      logical :: stability_stable = .true.
         !! Whether the converged SCF is a minimum with respect to real
         !! closed-shell orbital rotations. Meaningful only with
         !! `has_stability`; see `mqc_czt_ov_hessian` for what it does not
         !! cover -- a triplet or complex instability is a different matrix.
      real(dp) :: stability_curvature = 0.0_dp
         !! The lowest eigenvalue of the electronic Hessian, in hartree.
      logical :: stability_has_curvature = .false.
         !! Whether that eigenvalue was recovered at all. It always is on
         !! this path, and the flag is in the output contract anyway so that a
         !! consumer can tell an absent number from an absent feature.
      integer :: stability_rotations = 0
         !! How many non-redundant orbital rotations were searched.
      logical :: has_stability = .false.

      ! Fragment metadata
      real(dp) :: distance = 0.0_dp      !! Minimal atomic distance between monomers (Angstrom, 0 for monomers)

      ! Computation status flags
      logical :: has_energy = .false.    !! Energy has been computed
      logical :: energy_total_only = .false.
         !! Only the total is known, held in `energy%scf` with every other
         !! component zero. Set on a fragment taken back from a checkpoint,
         !! which records one number per term.
      logical :: has_gradient = .false.  !! Gradient has been computed
      logical :: has_sigma = .false.     !! `sigma` has been computed
      logical :: has_hessian = .false.   !! Hessian has been computed
      logical :: has_dipole = .false.    !! Dipole moment has been computed
      logical :: has_dipole_derivatives = .false.  !! Dipole derivatives have been computed
      logical :: has_bond_orders = .false.  !! Bond orders have been computed

      ! Frontier orbitals only, not the whole spectrum
      real(dp) :: homo = 0.0_dp          !! Highest occupied orbital energy (Hartree)
      real(dp) :: lumo = 0.0_dp          !! Lowest unoccupied orbital energy (Hartree)
      logical :: has_orbitals = .false.  !! Whether homo/lumo were reported

      ! SCF convergence. Tri-state rather than a logical: a method that does
      ! not report leaves this at SCF_UNKNOWN and the output prints "?",
      ! neither claiming convergence nor claiming failure.
      integer :: scf_status = SCF_UNKNOWN  !! Whether the SCF reached its thresholds
      integer :: scf_iterations = 0        !! Cycles used, 0 if not reported

      ! Error handling
      type(error_t) :: error             !! Calculation error (if any)
      logical :: has_error = .false.     !! True if calculation failed
   contains
      procedure :: destroy => result_destroy  !! Clean up allocated memory
      procedure :: reset => result_reset      !! Reset all values and flags
   end type calculation_result_t

   type :: mbe_result_t
      !! Container for Many-Body Expansion aggregated results
      !!
      !! The caller allocates the components it wants before calling
      !! `compute_mbe`, which computes whatever is allocated and sets the
      !! matching `has_*` flag on success.

      real(dp) :: total_energy = 0.0_dp              !! Total MBE energy (Hartree)
      real(dp), allocatable :: gradient(:, :)        !! Total gradient (3, total_atoms) (Hartree/Bohr)
      real(dp), allocatable :: sigma(:, :)
         !! (3, 3) dE/d(strain) of a periodic system, Hartree. Allocated by
         !! `compute_mbe` beside a gradient.
      real(dp), allocatable :: hessian(:, :)         !! Total Hessian (3*natoms, 3*natoms)
      real(dp), allocatable :: dipole(:)             !! Total dipole moment (3) (e*Bohr)
      real(dp), allocatable :: dipole_derivatives(:, :)  !! Dipole derivatives (3, 3*natoms) for IR intensities
      real(dp), allocatable :: nmr_shielding(:, :, :)
         !! (3, 3, total_atoms) shielding tensors in ppm, assembled from the
         !! fragments' when every one of them carries its own. Allocated by
         !! `compute_mbe`, not by the caller.
      real(dp), allocatable :: polarizability_derivatives(:, :)
         !! (6, 3*natoms) polarizability derivatives for Raman activities,
         !! components xx, yy, zz, xy, xz, yz. Allocated by `compute_mbe`
         !! when every term carries its own.
      real(dp), allocatable :: bond_orders(:, :)
         !! (total_atoms, total_atoms) the terms' bond orders expanded as the
         !! energy is, a cap's row and column dropped. Allocated by
         !! `compute_mbe` when every term carries a matrix of one scheme.
      character(len=16) :: bond_order_scheme = ""
         !! The terms' scheme, the same for all of them
      character(len=32) :: bond_order_density = ""
         !! The density the terms' orders came from, as they named it
      real(dp), allocatable :: quao_bond_index(:, :)
         !! (total_atoms, total_atoms) the terms' quasi-atomic atom-pair bond
         !! index expanded the same way. Allocated by `compute_mbe` when every
         !! term ran the bonding analysis.

      ! Computation status flags
      logical :: has_energy = .false.                !! Energy has been computed
      logical :: has_gradient = .false.              !! Gradient has been computed
      logical :: has_hessian = .false.               !! Hessian has been computed
      logical :: has_dipole = .false.                !! Dipole has been computed
      logical :: has_dipole_derivatives = .false.    !! Dipole derivatives have been computed

      ! The same expansion carried out over each term's correlation energy
      ! alone, `energy%mp2%total() + energy%cc%total() +
      ! energy%f12%total() + energy%mrpt2`. Set
      ! only when some term has one; the reference part of any level is the
      ! total minus this.
      real(dp) :: correlation_energy = 0.0_dp
         !! Correlation part of `total_energy` (Hartree)
      real(dp), allocatable :: correlation_by_level(:)
         !! (max_level) correlation part of each level's sum (Hartree)
      real(dp), allocatable :: correlation_parts_by_level(:, :)
         !! (max_level, N_CORRELATION_PARTS) the same, split as
         !! `correlation_parts` splits a term; a part no term has stays zero
      logical :: correlation_part_present(N_CORRELATION_PARTS) = .false.
         !! Which parts some term had, and so which columns above mean anything
      logical :: has_correlation = .false.           !! The four above are set

      ! The interaction energy of one fragment, when `compute_mbe` was given
      ! a reference. `total_energy` and `has_energy` are then left unset: the
      ! expansion was reduced to the terms these need, and what it sums to is
      ! not the system's energy.
      integer :: reference_fragment = 0
         !! The reference as a monomer number, 1-based; 0 when there was none
      real(dp) :: reference_energy = 0.0_dp
         !! The reference fragment's own energy, its one-body term (Hartree)
      real(dp) :: interaction_energy = 0.0_dp
         !! Sum of every many-body correction, level 2 and up, whose term
         !! contains the reference (Hartree)
      real(dp), allocatable :: interaction_by_level(:)
         !! (max_level) the same sum split by term size; element 1 is zero
      integer(int64), allocatable :: interaction_count_by_level(:)
         !! (max_level) how many terms containing the reference each level has
      logical :: has_interaction = .false.           !! The four above are set
   contains
      procedure :: destroy => mbe_result_destroy            !! Clean up allocated memory
      procedure :: reset => mbe_result_reset                !! Reset all values and flags
      procedure :: allocate_gradient => mbe_result_allocate_gradient
      procedure :: allocate_hessian => mbe_result_allocate_hessian
      procedure :: allocate_dipole => mbe_result_allocate_dipole
   end type mbe_result_t

   integer, parameter :: N_CARTESIAN = 3
   integer, parameter :: NMR_TENSOR_SIZE = N_CARTESIAN*N_CARTESIAN
      !! Elements of one shielding tensor, the leading extent it is sent with

contains

   pure function mp2_total(this) result(total)
      !! The correlation energy as scaled, which for plain MP2 is the sum
      class(mp2_energy_t), intent(in) :: this
      real(dp) :: total

      total = this%ss_scale*this%ss + this%os_scale*this%os
   end function mp2_total

   pure function mp2_scs(this) result(scs_energy)
      !! Grimme's SCS-MP2 at its published factors, whatever this run used
      !!
      !! The factors are fixed here, where `total` applies the run's own.
      class(mp2_energy_t), intent(in) :: this
      real(dp) :: scs_energy

      scs_energy = SCS_SS_SCALE*this%ss + SCS_OS_SCALE*this%os
   end function mp2_scs

   subroutine mp2_reset(this)
      !! Reset both MP2 components to zero
      class(mp2_energy_t), intent(inout) :: this
      this%ss = 0.0_dp
      this%os = 0.0_dp
   end subroutine mp2_reset

   subroutine mp2_check_stability(this)
      !! Check for positive MP2 correlation energies (instability warning)
      !! Correlation energies should be negative; positive values indicate instability
      use pic_logger, only: logger => global_logger
      class(mp2_energy_t), intent(in) :: this

      if (this%ss > 0.0_dp) then
         call logger%warning("MP2 same-spin correlation energy is positive - possible instability!")
      end if

      if (this%os > 0.0_dp) then
         call logger%warning("MP2 opposite-spin correlation energy is positive - possible instability!")
      end if
   end subroutine mp2_check_stability

   pure function correlation_parts(energy) result(parts)
      !! A term's correlation energy in its separately reportable pieces
      !!
      !! In the order of `CORRELATION_PART_NAMES`: the MP2 same- and
      !! opposite-spin parts, each scaled as the method scales it, the CC
      !! singles, doubles and triples, NEVPT2, then the F12 correction and its
      !! CABS singles. They add up to
      !! `mp2%total() + cc%total() + f12%total() + mrpt2`; a method fills only its own, and
      !! leaves the rest zero.
      type(energy_t), intent(in) :: energy
      real(dp) :: parts(N_CORRELATION_PARTS)

      parts = [energy%mp2%ss_scale*energy%mp2%ss, energy%mp2%os_scale*energy%mp2%os, &
               energy%cc%singles, energy%cc%doubles, energy%cc%triples, energy%mrpt2, &
               energy%f12%correction, energy%f12%cabs_singles]
   end function correlation_parts

   pure function cc_total(this) result(total)
      !! Compute total CC correlation energy
      class(cc_energy_t), intent(in) :: this
      real(dp) :: total

      total = this%singles + this%doubles + this%triples
   end function cc_total

   subroutine cc_reset(this)
      !! Reset all CC components to zero
      class(cc_energy_t), intent(inout) :: this
      this%singles = 0.0_dp
      this%doubles = 0.0_dp
      this%triples = 0.0_dp
   end subroutine cc_reset

   subroutine cc_check_stability(this)
      !! Check for positive CC correlation energies (instability warning)
      !! Correlation energies should be negative; positive values indicate instability
      use pic_logger, only: logger => global_logger
      class(cc_energy_t), intent(in) :: this

      if (this%singles > 0.0_dp) then
         call logger%warning("CC singles correlation energy is positive - possible instability!")
      end if

      if (this%doubles > 0.0_dp) then
         call logger%warning("CC doubles correlation energy is positive - possible instability!")
      end if

      if (this%triples > 0.0_dp) then
         call logger%warning("CC triples correlation energy is positive - possible instability!")
      end if
   end subroutine cc_check_stability

   pure function f12_total(this) result(total)
      !! The correlation correction and the CABS singles
      class(f12_energy_t), intent(in) :: this
      real(dp) :: total

      total = this%correction + this%cabs_singles
   end function f12_total

   pure function energy_total(this) result(total)
      !! Compute total energy from all components
      class(energy_t), intent(in) :: this
      real(dp) :: total

      ! this line needs to me modified if more components are added
      total = this%scf + this%dispersion + this%dh_pt2 + this%solvation &
              + this%mp2%total() + this%cc%total() + this%f12%total() + this%mrpt2
   end function energy_total

   subroutine energy_reset(this)
      !! Reset all energy components to zero
      class(energy_t), intent(inout) :: this
      this%scf = 0.0_dp
      this%dispersion = 0.0_dp
      this%dh_pt2 = 0.0_dp
      this%mrpt2 = 0.0_dp
      this%solvation = 0.0_dp
      call this%mp2%reset()
      call this%cc%reset()
      this%f12 = f12_energy_t()
   end subroutine energy_reset

   subroutine result_destroy(this)
      !! Clean up allocated memory in calculation_result_t
      ! TODO(mqc): `bond_orders`, `fukui_plus`, `fukui_minus` and `fukui_dual`
      ! are never deallocated here, so a result reused through `result_recv`
      ! keeps the previous fragment's arrays at the previous fragment's size
      ! while `has_bond_orders` still says they are current.
      class(calculation_result_t), intent(inout) :: this
      call this%fragment_gradient%destroy()
      if (allocated(this%gradient)) deallocate (this%gradient)
      if (allocated(this%natural_occupations)) deallocate (this%natural_occupations)
      this%has_natural_orbitals = .false.
      if (allocated(this%sigma)) deallocate (this%sigma)
      if (allocated(this%hessian)) deallocate (this%hessian)
      if (allocated(this%dipole)) deallocate (this%dipole)
      if (allocated(this%dipole_derivatives)) deallocate (this%dipole_derivatives)
      if (allocated(this%nmr_shielding)) deallocate (this%nmr_shielding)
      if (allocated(this%nmr_diamagnetic)) deallocate (this%nmr_diamagnetic)
      if (allocated(this%nmr_paramagnetic)) deallocate (this%nmr_paramagnetic)
      if (allocated(this%electric_field_gradient)) deallocate (this%electric_field_gradient)
      if (allocated(this%nmr_probes)) deallocate (this%nmr_probes)
      if (allocated(this%nmr_probe_shielding)) deallocate (this%nmr_probe_shielding)
      if (allocated(this%spin_spin_coupling)) deallocate (this%spin_spin_coupling)
      if (allocated(this%spin_spin_terms)) deallocate (this%spin_spin_terms)
      this%spin_spin_has = .false.
      if (allocated(this%polarizability_derivatives)) deallocate (this%polarizability_derivatives)
      if (allocated(this%atomic_charges)) deallocate (this%atomic_charges)
      if (allocated(this%spin_populations)) deallocate (this%spin_populations)
      if (allocated(this%ieda_atom)) deallocate (this%ieda_atom)
      if (allocated(this%ieda_free_atom)) deallocate (this%ieda_free_atom)
      if (allocated(this%ieda_pair)) deallocate (this%ieda_pair)
      if (allocated(this%ieda_classical)) deallocate (this%ieda_classical)
      call this%formation_resolution%destroy()
      call this%quao_correlating%destroy()
      ! `result_recv` destroys precisely so a container can be reused, so an
      ! array left behind here comes back on the next fragment at the previous
      ! fragment's size.
      if (allocated(this%bond_orders)) deallocate (this%bond_orders)
      if (allocated(this%bond_order_valences)) deallocate (this%bond_order_valences)
      if (allocated(this%fukui_plus)) deallocate (this%fukui_plus)
      if (allocated(this%fukui_minus)) deallocate (this%fukui_minus)
      if (allocated(this%fukui_dual)) deallocate (this%fukui_dual)
      if (allocated(this%excitation_energies)) deallocate (this%excitation_energies)
      if (allocated(this%excited_total_energies)) then
         deallocate (this%excited_total_energies)
      end if
      if (allocated(this%oscillator_strengths)) deallocate (this%oscillator_strengths)
      if (allocated(this%oscillator_strengths_velocity)) then
         deallocate (this%oscillator_strengths_velocity)
      end if
      if (allocated(this%transition_dipoles)) deallocate (this%transition_dipoles)
      if (allocated(this%transition_velocities)) then
         deallocate (this%transition_velocities)
      end if
      if (allocated(this%transition_dipole_origin)) then
         deallocate (this%transition_dipole_origin)
      end if
      if (allocated(this%nto_leading_weight)) deallocate (this%nto_leading_weight)
      if (allocated(this%excited_spin_square)) deallocate (this%excited_spin_square)
      if (allocated(this%state_spin)) deallocate (this%state_spin)
      if (allocated(this%soc_singlet_states)) deallocate (this%soc_singlet_states)
      if (allocated(this%soc_triplet_states)) deallocate (this%soc_triplet_states)
      if (allocated(this%soc_ground_triplet)) deallocate (this%soc_ground_triplet)
      if (allocated(this%soc_singlet_triplet)) deallocate (this%soc_singlet_triplet)
      if (allocated(this%soc_level_energies)) deallocate (this%soc_level_energies)
      if (allocated(this%soc_level_singlet_weight)) then
         deallocate (this%soc_level_singlet_weight)
      end if
      if (allocated(this%soc_level_oscillator_strength)) then
         deallocate (this%soc_level_oscillator_strength)
      end if
      if (allocated(this%soc_phosphorescence_levels)) deallocate (this%soc_phosphorescence_levels)
      if (allocated(this%soc_phosphorescence_weight)) deallocate (this%soc_phosphorescence_weight)
      if (allocated(this%soc_phosphorescence_rates)) deallocate (this%soc_phosphorescence_rates)
      this%soc_lowest_triplet = 0
      this%soc_phosphorescence_lifetime = 0.0_dp
      if (allocated(this%mcscf_state_energies)) deallocate (this%mcscf_state_energies)
      if (allocated(this%mcscf_state_spins)) deallocate (this%mcscf_state_spins)
      if (allocated(this%mcscf_state_weights)) deallocate (this%mcscf_state_weights)
      if (allocated(this%mcscf_state_gradients)) deallocate (this%mcscf_state_gradients)
      if (allocated(this%mcscf_gradient_roots)) deallocate (this%mcscf_gradient_roots)
      if (allocated(this%mcscf_nac_pairs)) deallocate (this%mcscf_nac_pairs)
      if (allocated(this%mcscf_nac_couplings)) deallocate (this%mcscf_nac_couplings)
      if (allocated(this%mcscf_nac_interstate)) deallocate (this%mcscf_nac_interstate)
      if (allocated(this%mcscf_nac_csf)) deallocate (this%mcscf_nac_csf)
      if (allocated(this%mcscf_nac_energy_diff)) deallocate (this%mcscf_nac_energy_diff)
      if (allocated(this%mcscf_interstate_coupling)) deallocate (this%mcscf_interstate_coupling)
      if (allocated(this%mcscf_orbitals)) deallocate (this%mcscf_orbitals)
      call this%quao_rows%destroy()
      call this%reset()
   end subroutine result_destroy

   subroutine result_reset(this)
      !! Reset all values and flags in calculation_result_t
      ! TODO(mqc): clears neither `has_charges` nor `has_bond_orders`, and
      ! `destroy` deallocates `atomic_charges` on the way through, so a reused
      ! result claims charges it no longer holds.
      class(calculation_result_t), intent(inout) :: this
      call this%energy%reset()
      call this%error%clear()
      this%has_energy = .false.
      this%energy_total_only = .false.
      this%has_fragment_gradient = .false.
      this%has_gradient = .false.
      this%has_sigma = .false.
      this%has_hessian = .false.
      this%has_dipole = .false.
      this%has_dipole_derivatives = .false.
      this%has_polarizability = .false.
      this%polarizability = 0.0_dp
      this%has_error = .false.
      this%scf_status = SCF_UNKNOWN
      this%scf_iterations = 0
      this%homo = 0.0_dp
      this%lumo = 0.0_dp
      this%has_orbitals = .false.
      this%has_ieda = .false.
      this%has_quao_rows = .false.
      this%has_fukui = .false.
      this%has_excited_states = .false.
      this%has_mcscf_states = .false.
      this%has_stability = .false.
      this%stability_stable = .true.
      this%stability_has_curvature = .false.
      this%stability_curvature = 0.0_dp
      this%stability_rotations = 0
      this%ieda_formation = 0.0_dp
   end subroutine result_reset

   !---------------------------------------------------------------------------
   ! mbe_result_t type-bound procedures
   !---------------------------------------------------------------------------

   subroutine mbe_result_destroy(this)
      !! Clean up allocated memory in mbe_result_t
      class(mbe_result_t), intent(inout) :: this
      if (allocated(this%gradient)) deallocate (this%gradient)
      if (allocated(this%hessian)) deallocate (this%hessian)
      if (allocated(this%dipole)) deallocate (this%dipole)
      if (allocated(this%dipole_derivatives)) deallocate (this%dipole_derivatives)
      if (allocated(this%nmr_shielding)) deallocate (this%nmr_shielding)
      if (allocated(this%polarizability_derivatives)) deallocate (this%polarizability_derivatives)
      if (allocated(this%bond_orders)) deallocate (this%bond_orders)
      if (allocated(this%quao_bond_index)) deallocate (this%quao_bond_index)
      if (allocated(this%correlation_by_level)) deallocate (this%correlation_by_level)
      if (allocated(this%correlation_parts_by_level)) deallocate (this%correlation_parts_by_level)
      if (allocated(this%interaction_by_level)) deallocate (this%interaction_by_level)
      if (allocated(this%interaction_count_by_level)) deallocate (this%interaction_count_by_level)
      call this%reset()
   end subroutine mbe_result_destroy

   subroutine mbe_result_reset(this)
      !! Reset all values and flags in mbe_result_t
      class(mbe_result_t), intent(inout) :: this
      this%total_energy = 0.0_dp
      this%has_energy = .false.
      this%has_gradient = .false.
      this%has_hessian = .false.
      this%has_dipole = .false.
      this%has_dipole_derivatives = .false.
      this%correlation_energy = 0.0_dp
      this%correlation_part_present = .false.
      this%has_correlation = .false.
      this%reference_fragment = 0
      this%reference_energy = 0.0_dp
      this%interaction_energy = 0.0_dp
      this%has_interaction = .false.
      this%bond_order_scheme = ""
      this%bond_order_density = ""
   end subroutine mbe_result_reset

   subroutine mbe_result_allocate_gradient(this, total_atoms)
      !! Allocate gradient array for total_atoms
      class(mbe_result_t), intent(inout) :: this
      integer, intent(in) :: total_atoms
      if (allocated(this%gradient)) deallocate (this%gradient)
      allocate (this%gradient(3, total_atoms))
      this%gradient = 0.0_dp
   end subroutine mbe_result_allocate_gradient

   subroutine mbe_result_allocate_hessian(this, total_atoms)
      !! Allocate hessian array for total_atoms
      class(mbe_result_t), intent(inout) :: this
      integer, intent(in) :: total_atoms
      integer :: hess_dim
      hess_dim = 3*total_atoms
      if (allocated(this%hessian)) deallocate (this%hessian)
      allocate (this%hessian(hess_dim, hess_dim))
      this%hessian = 0.0_dp
   end subroutine mbe_result_allocate_hessian

   subroutine mbe_result_allocate_dipole(this)
      !! Allocate dipole array (always 3 components)
      class(mbe_result_t), intent(inout) :: this
      if (allocated(this%dipole)) deallocate (this%dipole)
      allocate (this%dipole(3))
      this%dipole = 0.0_dp
   end subroutine mbe_result_allocate_dipole

   subroutine send_error_state(result, comm, dest, tag)
      !! Send the failure flag, code and trace that travel with a result
      !!
      !! Every `has_error` check on the receiving side depends on this being
      !! sent. Without it a fragment that failed on a worker arrives looking
      !! healthy and its untouched SCF energy of 0 is summed at face value.
      type(calculation_result_t), intent(in) :: result
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: dest, tag

      character(len=:), allocatable :: trace
      integer(int32), allocatable :: encoded(:)
      integer :: i, n

      call send(comm, result%has_error, dest, tag)
      if (.not. result%has_error) return

      call send(comm, result%error%get_code(), dest, tag)

      ! pic-mpi carries no character type, so the trace goes as one character
      ! code per element, and is never empty -- a zero-length message would
      ! leave the coordinator with a failure it cannot name.
      trace = result%error%get_full_trace()
      if (len_trim(trace) == 0) trace = "Calculation failed without a diagnostic"
      n = len_trim(trace)
      allocate (encoded(n))
      do i = 1, n
         encoded(i) = iachar(trace(i:i))
      end do
      call send(comm, encoded, dest, tag)
   end subroutine send_error_state

   subroutine recv_error_state(result, comm, source, tag)
      !! Receive the failure flag, code and trace that travel with a result
      type(calculation_result_t), intent(inout) :: result
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: source, tag

      type(MPI_Status) :: status
      integer(int32), allocatable :: encoded(:)
      character(len=:), allocatable :: trace
      integer(int32) :: code
      integer :: i

      call recv(comm, result%has_error, source, tag, status)
      if (.not. result%has_error) then
         call result%error%clear()
         return
      end if

      call recv(comm, code, source, tag, status)
      call recv(comm, encoded, source, tag, status)

      allocate (character(len=size(encoded)) :: trace)
      do i = 1, size(encoded)
         trace(i:i) = achar(encoded(i))
      end do
      call result%error%set(int(code), trace)

      ! A failed fragment has no usable energy, whatever the flags said.
      result%has_energy = .false.
   end subroutine recv_error_state

   subroutine send_quao_rows(result, comm, dest, tag)
      !! The bonding-analysis rows, flag first; see `recv_quao_rows`
      type(calculation_result_t), intent(in) :: result
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: dest, tag

      call send(comm, result%has_quao_rows, dest, tag)
      if (.not. result%has_quao_rows) return
      call send(comm, result%quao_rows%n, dest, tag)
      call send(comm, result%quao_rows%threshold, dest, tag)
      call send(comm, result%quao_rows%orientation_stalled, dest, tag)
      if (result%quao_rows%n > 0) then
         call send(comm, result%quao_rows%pack_integers(), dest, tag)
         call send(comm, result%quao_rows%pack_reals(), dest, tag)
      end if
      call send(comm, allocated(result%quao_rows%atom_bond_index), dest, tag)
      if (allocated(result%quao_rows%atom_bond_index)) then
         call send(comm, result%quao_rows%atom_bond_index, dest, tag)
         call send(comm, result%quao_rows%atom_kinetic_bond_order, dest, tag)
      end if
   end subroutine send_quao_rows

   subroutine send_spin_orbit(result, comm, dest, tag)
      !! The spin-orbit coupling of the roots, flag first; see `recv_spin_orbit`
      type(calculation_result_t), intent(in) :: result
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: dest, tag

      call send(comm, allocated(result%soc_level_energies), dest, tag)
      if (.not. allocated(result%soc_level_energies)) return
      call send(comm, result%soc_singlet_states, dest, tag)
      call send(comm, result%soc_triplet_states, dest, tag)
      call send(comm, result%soc_ground_triplet, dest, tag)
      call send(comm, result%soc_singlet_triplet, dest, tag)
      call send(comm, result%soc_level_energies, dest, tag)
      call send(comm, result%soc_level_singlet_weight, dest, tag)
      call send(comm, allocated(result%soc_level_oscillator_strength), dest, tag)
      if (.not. allocated(result%soc_level_oscillator_strength)) return
      call send(comm, result%soc_level_oscillator_strength, dest, tag)
      call send(comm, result%soc_lowest_triplet, dest, tag)
      call send(comm, result%soc_phosphorescence_levels, dest, tag)
      call send(comm, result%soc_phosphorescence_weight, dest, tag)
      call send(comm, result%soc_phosphorescence_rates, dest, tag)
      call send(comm, result%soc_phosphorescence_lifetime, dest, tag)
   end subroutine send_spin_orbit

   subroutine send_polarizability_derivatives(result, comm, dest, tag)
      !! The polarizability derivatives, for Raman activities, when there are any
      !!
      !! The same shape as the dipole derivatives with six rows in place of
      !! three.
      type(calculation_result_t), intent(in) :: result
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: dest, tag

      call send(comm, allocated(result%polarizability_derivatives), dest, tag)
      if (allocated(result%polarizability_derivatives)) then
         call send(comm, result%polarizability_derivatives, dest, tag)
      end if
   end subroutine send_polarizability_derivatives

   subroutine recv_polarizability_derivatives(result, comm, source, tag, status)
      !! The polarizability derivatives, when the sender had them
      type(calculation_result_t), intent(inout) :: result
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: source, tag
      type(MPI_Status), intent(inout) :: status

      logical :: present_here

      call recv(comm, present_here, source, tag, status)
      if (present_here) call recv(comm, result%polarizability_derivatives, source, tag, status)
   end subroutine recv_polarizability_derivatives

   subroutine send_bond_orders(result, comm, dest, tag)
      !! The bond-order matrix, its valences, and the two names that say what it is
      !!
      !! Sent so that a fragmented run can assemble the system's matrix from
      !! every term's. pic-mpi carries no character type, so the scheme and
      !! the density's name go as character codes.
      type(calculation_result_t), intent(in) :: result
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: dest, tag

      logical :: has_matrix

      has_matrix = result%has_bond_orders .and. allocated(result%bond_orders)
      call send(comm, has_matrix, dest, tag)
      if (.not. has_matrix) return
      call send(comm, result%bond_orders, dest, tag)
      call send(comm, allocated(result%bond_order_valences), dest, tag)
      if (allocated(result%bond_order_valences)) then
         call send(comm, result%bond_order_valences, dest, tag)
      end if
      call send(comm, encode_text(result%bond_order_scheme), dest, tag)
      call send(comm, encode_text(result%analysis_density), dest, tag)
   end subroutine send_bond_orders

   subroutine recv_bond_orders(result, comm, source, tag, status)
      !! The bond orders, as `send_bond_orders` sent them
      type(calculation_result_t), intent(inout) :: result
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: source, tag
      type(MPI_Status), intent(inout) :: status

      integer(int32), allocatable :: encoded(:)
      logical :: present_here

      call recv(comm, present_here, source, tag, status)
      if (.not. present_here) return
      call recv(comm, result%bond_orders, source, tag, status)
      call recv(comm, present_here, source, tag, status)
      if (present_here) call recv(comm, result%bond_order_valences, source, tag, status)
      call recv(comm, encoded, source, tag, status)
      result%bond_order_scheme = decode_text(encoded)
      call recv(comm, encoded, source, tag, status)
      result%analysis_density = decode_text(encoded)
      result%has_bond_orders = .true.
   end subroutine recv_bond_orders

   pure function encode_text(text) result(encoded)
      !! A string as one character code per element, never empty
      !!
      !! A blank string goes as a single blank, since a zero-length message
      !! is not one every MPI receive handles.
      character(len=*), intent(in) :: text
      integer(int32), allocatable :: encoded(:)

      integer :: i, n

      n = max(1, len_trim(text))
      allocate (encoded(n))
      encoded = iachar(" ")
      do i = 1, len_trim(text)
         encoded(i) = iachar(text(i:i))
      end do
   end function encode_text

   pure function decode_text(encoded) result(text)
      !! The string `encode_text` made, trailing blanks dropped
      integer(int32), intent(in) :: encoded(:)
      character(len=:), allocatable :: text

      integer :: i

      allocate (character(len=size(encoded)) :: text)
      do i = 1, size(encoded)
         text(i:i) = achar(encoded(i))
      end do
      text = trim(text)
   end function decode_text

   subroutine send_shielding(result, comm, dest, tag)
      !! The shielding tensors, flattened to one column of nine per atom
      !!
      !! The diamagnetic and paramagnetic parts are not sent: only their sum
      !! is assembled across fragments.
      type(calculation_result_t), intent(in) :: result
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: dest, tag

      call send(comm, allocated(result%nmr_shielding), dest, tag)
      if (allocated(result%nmr_shielding)) then
         call send(comm, reshape(result%nmr_shielding, &
                                 [NMR_TENSOR_SIZE, size(result%nmr_shielding, 3)]), dest, tag)
      end if
   end subroutine send_shielding

   subroutine recv_shielding(result, comm, source, tag, status)
      !! The shielding tensors, as `send_shielding` flattened them
      type(calculation_result_t), intent(inout) :: result
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: source, tag
      type(MPI_Status), intent(inout) :: status

      real(dp), allocatable :: flat(:, :)
      logical :: present_here

      call recv(comm, present_here, source, tag, status)
      if (.not. present_here) return
      call recv(comm, flat, source, tag, status)
      result%nmr_shielding = reshape(flat, [N_CARTESIAN, N_CARTESIAN, size(flat, 2)])
   end subroutine recv_shielding

   subroutine recv_quao_rows(result, comm, source, tag)
      !! The bonding-analysis rows, into a result `destroy` has emptied
      type(calculation_result_t), intent(inout) :: result
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: source, tag

      integer, allocatable :: integers(:)
      real(dp), allocatable :: reals(:)
      type(MPI_Status) :: status
      integer :: n
      logical :: has_atom_pairs

      call recv(comm, result%has_quao_rows, source, tag, status)
      if (.not. result%has_quao_rows) return
      call recv(comm, n, source, tag, status)
      call recv(comm, result%quao_rows%threshold, source, tag, status)
      call recv(comm, result%quao_rows%orientation_stalled, source, tag, status)
      if (n > 0) then
         call recv(comm, integers, source, tag, status)
         call recv(comm, reals, source, tag, status)
      else
         allocate (integers(0), reals(0))
      end if
      call result%quao_rows%unpack(integers, reals)
      call recv(comm, has_atom_pairs, source, tag, status)
      if (has_atom_pairs) then
         call recv(comm, result%quao_rows%atom_bond_index, source, tag, status)
         call recv(comm, result%quao_rows%atom_kinetic_bond_order, source, tag, status)
      end if
   end subroutine recv_quao_rows

   subroutine recv_spin_orbit(result, comm, source, tag)
      !! The spin-orbit coupling of the roots, into a result `destroy` has emptied
      type(calculation_result_t), intent(inout) :: result
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: source, tag

      type(MPI_Status) :: status
      logical :: present

      call recv(comm, present, source, tag, status)
      if (.not. present) return
      call recv(comm, result%soc_singlet_states, source, tag, status)
      call recv(comm, result%soc_triplet_states, source, tag, status)
      call recv(comm, result%soc_ground_triplet, source, tag, status)
      call recv(comm, result%soc_singlet_triplet, source, tag, status)
      call recv(comm, result%soc_level_energies, source, tag, status)
      call recv(comm, result%soc_level_singlet_weight, source, tag, status)
      call recv(comm, present, source, tag, status)
      if (.not. present) return
      call recv(comm, result%soc_level_oscillator_strength, source, tag, status)
      call recv(comm, result%soc_lowest_triplet, source, tag, status)
      call recv(comm, result%soc_phosphorescence_levels, source, tag, status)
      call recv(comm, result%soc_phosphorescence_weight, source, tag, status)
      call recv(comm, result%soc_phosphorescence_rates, source, tag, status)
      call recv(comm, result%soc_phosphorescence_lifetime, source, tag, status)
   end subroutine recv_spin_orbit

   subroutine result_send(result, comm, dest, tag)
      !! Send calculation result over MPI (blocking)
      type(calculation_result_t), intent(in) :: result
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: dest, tag

      ! Send energy components
      call send(comm, result%energy%scf, dest, tag)
      call send(comm, result%energy%dispersion, dest, tag)
      call send(comm, result%energy%dh_pt2, dest, tag)
      call send(comm, result%energy%mrpt2, dest, tag)
      call send(comm, result%energy%solvation, dest, tag)
      call send(comm, result%energy%mp2%ss_scale, dest, tag)
      call send(comm, result%energy%mp2%os_scale, dest, tag)
      call send(comm, result%energy%mp2%ss, dest, tag)
      call send(comm, result%energy%mp2%os, dest, tag)
      call send(comm, result%energy%f12%correction, dest, tag)
      call send(comm, result%energy%f12%cabs_singles, dest, tag)
      call send(comm, result%energy%cc%singles, dest, tag)
      call send(comm, result%energy%cc%doubles, dest, tag)
      call send(comm, result%energy%cc%triples, dest, tag)

      ! Send fragment metadata. A field added to the type and not to these
      ! four routines leaves every parallel run reporting the default.
      call send(comm, result%distance, dest, tag)
      call send(comm, result%scf_status, dest, tag)
      call send(comm, result%scf_iterations, dest, tag)
      call send(comm, result%has_orbitals, dest, tag)
      call send(comm, result%homo, dest, tag)
      call send(comm, result%lumo, dest, tag)

      ! Send gradient flag and data if present
      call send(comm, result%has_gradient, dest, tag)
      if (result%has_gradient) then
         call send(comm, result%gradient, dest, tag)
      end if

      ! Send Hessian flag and data if present
      call send(comm, result%has_hessian, dest, tag)
      if (result%has_hessian) then
         call send(comm, result%hessian, dest, tag)
      end if

      ! Send dipole flag and data if present
      call send(comm, result%has_dipole, dest, tag)
      if (result%has_dipole) then
         call send(comm, result%dipole, dest, tag)
      end if

      ! Send dipole derivatives flag and data if present
      call send(comm, result%has_dipole_derivatives, dest, tag)
      if (result%has_dipole_derivatives) then
         call send(comm, result%dipole_derivatives, dest, tag)
      end if

      call send_shielding(result, comm, dest, tag)
      call send_polarizability_derivatives(result, comm, dest, tag)
      call send_bond_orders(result, comm, dest, tag)

      ! Excited states, every array under one flag: the solver and the
      ! properties fill them together, so a receiver that got the energies
      ! without the spins could not label a single root.
      call send(comm, result%has_excited_states, dest, tag)
      if (result%has_excited_states) then
         call send(comm, allocated(result%excitation_energies), dest, tag)
         if (allocated(result%excitation_energies)) then
            call send(comm, result%excitation_energies, dest, tag)
         end if
         call send(comm, allocated(result%excited_total_energies), dest, tag)
         if (allocated(result%excited_total_energies)) then
            call send(comm, result%excited_total_energies, dest, tag)
         end if
         call send(comm, allocated(result%oscillator_strengths), dest, tag)
         if (allocated(result%oscillator_strengths)) then
            call send(comm, result%oscillator_strengths, dest, tag)
         end if
         call send(comm, allocated(result%oscillator_strengths_velocity), dest, tag)
         if (allocated(result%oscillator_strengths_velocity)) then
            call send(comm, result%oscillator_strengths_velocity, dest, tag)
         end if
         call send(comm, allocated(result%transition_dipoles), dest, tag)
         if (allocated(result%transition_dipoles)) then
            call send(comm, result%transition_dipoles, dest, tag)
         end if
         call send(comm, allocated(result%transition_velocities), dest, tag)
         if (allocated(result%transition_velocities)) then
            call send(comm, result%transition_velocities, dest, tag)
         end if
         call send(comm, allocated(result%transition_dipole_origin), dest, tag)
         if (allocated(result%transition_dipole_origin)) then
            call send(comm, result%transition_dipole_origin, dest, tag)
         end if
         call send(comm, allocated(result%nto_leading_weight), dest, tag)
         if (allocated(result%nto_leading_weight)) then
            call send(comm, result%nto_leading_weight, dest, tag)
         end if
         call send(comm, allocated(result%excited_spin_square), dest, tag)
         if (allocated(result%excited_spin_square)) then
            call send(comm, result%excited_spin_square, dest, tag)
         end if
         call send(comm, allocated(result%state_spin), dest, tag)
         if (allocated(result%state_spin)) then
            call send(comm, result%state_spin, dest, tag)
         end if
      end if

      call send_quao_rows(result, comm, dest, tag)
      call send_spin_orbit(result, comm, dest, tag)

      ! Failure state last, so the receiver has the whole payload drained
      ! before it decides whether to trust any of it.
      call send_error_state(result, comm, dest, tag)
   end subroutine result_send

   subroutine result_isend(result, comm, dest, tag, req)
      !! Send calculation result over MPI (non-blocking)
      !! Sends SCF energy (non-blocking) and other components (blocking)
      type(calculation_result_t), intent(in) :: result
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: dest, tag
      type(request_t), intent(out) :: req

      ! Send SCF energy (non-blocking)
      call isend(comm, result%energy%scf, dest, tag, req)

      ! Send other energy components (blocking to avoid needing multiple request handles)
      call send(comm, result%energy%dispersion, dest, tag)
      call send(comm, result%energy%dh_pt2, dest, tag)
      call send(comm, result%energy%mrpt2, dest, tag)
      call send(comm, result%energy%solvation, dest, tag)
      call send(comm, result%energy%mp2%ss_scale, dest, tag)
      call send(comm, result%energy%mp2%os_scale, dest, tag)
      call send(comm, result%energy%mp2%ss, dest, tag)
      call send(comm, result%energy%mp2%os, dest, tag)
      call send(comm, result%energy%f12%correction, dest, tag)
      call send(comm, result%energy%f12%cabs_singles, dest, tag)
      call send(comm, result%energy%cc%singles, dest, tag)
      call send(comm, result%energy%cc%doubles, dest, tag)
      call send(comm, result%energy%cc%triples, dest, tag)

      ! Send fragment metadata. A field added to the type and not to these
      ! four routines leaves every parallel run reporting the default.
      call send(comm, result%distance, dest, tag)
      call send(comm, result%scf_status, dest, tag)
      call send(comm, result%scf_iterations, dest, tag)
      call send(comm, result%has_orbitals, dest, tag)
      call send(comm, result%homo, dest, tag)
      call send(comm, result%lumo, dest, tag)

      ! Send gradient flag and data (blocking to avoid needing multiple request handles)
      call send(comm, result%has_gradient, dest, tag)
      if (result%has_gradient) then
         call send(comm, result%gradient, dest, tag)
      end if

      ! Send Hessian flag and data (blocking to avoid needing multiple request handles)
      call send(comm, result%has_hessian, dest, tag)
      if (result%has_hessian) then
         call send(comm, result%hessian, dest, tag)
      end if

      ! Send dipole flag and data (blocking to avoid needing multiple request handles)
      call send(comm, result%has_dipole, dest, tag)
      if (result%has_dipole) then
         call send(comm, result%dipole, dest, tag)
      end if

      ! Send dipole derivatives flag and data (blocking to avoid needing multiple request handles)
      call send(comm, result%has_dipole_derivatives, dest, tag)
      if (result%has_dipole_derivatives) then
         call send(comm, result%dipole_derivatives, dest, tag)
      end if

      call send_shielding(result, comm, dest, tag)
      call send_polarizability_derivatives(result, comm, dest, tag)
      call send_bond_orders(result, comm, dest, tag)

      ! Excited states, every array under one flag: the solver and the
      ! properties fill them together, so a receiver that got the energies
      ! without the spins could not label a single root.
      call send(comm, result%has_excited_states, dest, tag)
      if (result%has_excited_states) then
         call send(comm, allocated(result%excitation_energies), dest, tag)
         if (allocated(result%excitation_energies)) then
            call send(comm, result%excitation_energies, dest, tag)
         end if
         call send(comm, allocated(result%excited_total_energies), dest, tag)
         if (allocated(result%excited_total_energies)) then
            call send(comm, result%excited_total_energies, dest, tag)
         end if
         call send(comm, allocated(result%oscillator_strengths), dest, tag)
         if (allocated(result%oscillator_strengths)) then
            call send(comm, result%oscillator_strengths, dest, tag)
         end if
         call send(comm, allocated(result%oscillator_strengths_velocity), dest, tag)
         if (allocated(result%oscillator_strengths_velocity)) then
            call send(comm, result%oscillator_strengths_velocity, dest, tag)
         end if
         call send(comm, allocated(result%transition_dipoles), dest, tag)
         if (allocated(result%transition_dipoles)) then
            call send(comm, result%transition_dipoles, dest, tag)
         end if
         call send(comm, allocated(result%transition_velocities), dest, tag)
         if (allocated(result%transition_velocities)) then
            call send(comm, result%transition_velocities, dest, tag)
         end if
         call send(comm, allocated(result%transition_dipole_origin), dest, tag)
         if (allocated(result%transition_dipole_origin)) then
            call send(comm, result%transition_dipole_origin, dest, tag)
         end if
         call send(comm, allocated(result%nto_leading_weight), dest, tag)
         if (allocated(result%nto_leading_weight)) then
            call send(comm, result%nto_leading_weight, dest, tag)
         end if
         call send(comm, allocated(result%excited_spin_square), dest, tag)
         if (allocated(result%excited_spin_square)) then
            call send(comm, result%excited_spin_square, dest, tag)
         end if
         call send(comm, allocated(result%state_spin), dest, tag)
         if (allocated(result%state_spin)) then
            call send(comm, result%state_spin, dest, tag)
         end if
      end if

      call send_quao_rows(result, comm, dest, tag)
      call send_spin_orbit(result, comm, dest, tag)

      ! Failure state last, so the receiver has the whole payload drained
      ! before it decides whether to trust any of it.
      call send_error_state(result, comm, dest, tag)
   end subroutine result_isend

   subroutine result_recv(result, comm, source, tag, status)
      !! Receive calculation result over MPI (blocking)
      type(calculation_result_t), intent(inout) :: result
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: source, tag
      type(MPI_Status), intent(out) :: status
      logical :: present_excitation_energies, present_excited_total_energies
      logical :: present_oscillator_strengths, present_oscillator_strengths_velocity
      logical :: present_transition_dipoles, present_transition_velocities
      logical :: present_transition_dipole_origin, present_nto_leading_weight
      logical :: present_state_spin, present_spin_square
         !! Presence bytes for the excited-state arrays, read off the
         !! wire ahead of each one. A spectrum can arrive without its
         !! transition properties; see the note at the send.

      ! Same reuse hazard as result_irecv -- see the note there.
      call result%destroy()

      ! Receive energy components
      call recv(comm, result%energy%scf, source, tag, status)
      call recv(comm, result%energy%dispersion, source, tag, status)
      call recv(comm, result%energy%dh_pt2, source, tag, status)
      call recv(comm, result%energy%mrpt2, source, tag, status)
      call recv(comm, result%energy%solvation, source, tag, status)
      call recv(comm, result%energy%mp2%ss_scale, source, tag, status)
      call recv(comm, result%energy%mp2%os_scale, source, tag, status)
      call recv(comm, result%energy%mp2%ss, source, tag, status)
      call recv(comm, result%energy%mp2%os, source, tag, status)
      call recv(comm, result%energy%f12%correction, source, tag, status)
      call recv(comm, result%energy%f12%cabs_singles, source, tag, status)
      call recv(comm, result%energy%cc%singles, source, tag, status)
      call recv(comm, result%energy%cc%doubles, source, tag, status)
      call recv(comm, result%energy%cc%triples, source, tag, status)
      result%has_energy = .true.

      ! Receive fragment metadata
      call recv(comm, result%distance, source, tag, status)
      call recv(comm, result%scf_status, source, tag, status)
      call recv(comm, result%scf_iterations, source, tag, status)
      call recv(comm, result%has_orbitals, source, tag, status)
      call recv(comm, result%homo, source, tag, status)
      call recv(comm, result%lumo, source, tag, status)

      ! Receive gradient flag and data if present
      call recv(comm, result%has_gradient, source, tag, status)
      if (result%has_gradient) then
         ! Receive allocatable gradient array (MPI lib handles allocation)
         call recv(comm, result%gradient, source, tag, status)
      end if

      ! Receive Hessian flag and data if present
      call recv(comm, result%has_hessian, source, tag, status)
      if (result%has_hessian) then
         ! Receive allocatable Hessian array (MPI lib handles allocation)
         call recv(comm, result%hessian, source, tag, status)
      end if

      ! Receive dipole flag and data if present
      call recv(comm, result%has_dipole, source, tag, status)
      if (result%has_dipole) then
         ! Receive allocatable dipole array (MPI lib handles allocation)
         call recv(comm, result%dipole, source, tag, status)
      end if

      ! Receive dipole derivatives flag and data if present
      call recv(comm, result%has_dipole_derivatives, source, tag, status)
      if (result%has_dipole_derivatives) then
         ! Receive allocatable dipole derivatives array (MPI lib handles allocation)
         call recv(comm, result%dipole_derivatives, source, tag, status)
      end if

      call recv_shielding(result, comm, source, tag, status)
      call recv_polarizability_derivatives(result, comm, source, tag, status)
      call recv_bond_orders(result, comm, source, tag, status)

      ! Receive excited states, every array under one flag
      call recv(comm, result%has_excited_states, source, tag, status)
      if (result%has_excited_states) then
         call recv(comm, present_excitation_energies, source, tag, status)
         if (present_excitation_energies) then
            call recv(comm, result%excitation_energies, source, tag, status)
         end if
         call recv(comm, present_excited_total_energies, source, tag, status)
         if (present_excited_total_energies) then
            call recv(comm, result%excited_total_energies, source, tag, status)
         end if
         call recv(comm, present_oscillator_strengths, source, tag, status)
         if (present_oscillator_strengths) then
            call recv(comm, result%oscillator_strengths, source, tag, status)
         end if
         call recv(comm, present_oscillator_strengths_velocity, source, tag, status)
         if (present_oscillator_strengths_velocity) then
            call recv(comm, result%oscillator_strengths_velocity, source, tag, status)
         end if
         call recv(comm, present_transition_dipoles, source, tag, status)
         if (present_transition_dipoles) then
            call recv(comm, result%transition_dipoles, source, tag, status)
         end if
         call recv(comm, present_transition_velocities, source, tag, status)
         if (present_transition_velocities) then
            call recv(comm, result%transition_velocities, source, tag, status)
         end if
         call recv(comm, present_transition_dipole_origin, source, tag, status)
         if (present_transition_dipole_origin) then
            call recv(comm, result%transition_dipole_origin, source, tag, status)
         end if
         call recv(comm, present_nto_leading_weight, source, tag, status)
         if (present_nto_leading_weight) then
            call recv(comm, result%nto_leading_weight, source, tag, status)
         end if
         call recv(comm, present_spin_square, source, tag, status)
         if (present_spin_square) then
            call recv(comm, result%excited_spin_square, source, tag, status)
         end if
         call recv(comm, present_state_spin, source, tag, status)
         if (present_state_spin) then
            call recv(comm, result%state_spin, source, tag, status)
         end if
      end if

      call recv_quao_rows(result, comm, source, tag)
      call recv_spin_orbit(result, comm, source, tag)

      call recv_error_state(result, comm, source, tag)
   end subroutine result_recv

   subroutine result_irecv(result, comm, source, tag, req)
      !! Receive calculation result over MPI (non-blocking)
      !! Receives SCF energy (non-blocking) and other components (blocking)
      type(calculation_result_t), intent(inout) :: result
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: source, tag
      type(request_t), intent(out) :: req
      type(MPI_Status) :: status
      logical :: present_excitation_energies, present_excited_total_energies
      logical :: present_oscillator_strengths, present_oscillator_strengths_velocity
      logical :: present_transition_dipoles, present_transition_velocities
      logical :: present_transition_dipole_origin, present_nto_leading_weight
      logical :: present_state_spin, present_spin_square
         !! Presence bytes for the excited-state arrays, read off the
         !! wire ahead of each one. A spectrum can arrive without its
         !! transition properties; see the note at the send.

      ! Start from an empty result. pic-mpi's array receives allocate only when
      ! the target is unallocated -- they will not resize a buffer that is
      ! already there, yet still receive the sender's full element count into
      ! it, so reusing one result across messages of different shapes would
      ! overflow the smaller allocation and corrupt the heap.
      call result%destroy()

      ! Receive SCF energy (non-blocking)
      call irecv(comm, result%energy%scf, source, tag, req)

      ! Receive other energy components (blocking to avoid needing multiple request handles)
      call recv(comm, result%energy%dispersion, source, tag, status)
      call recv(comm, result%energy%dh_pt2, source, tag, status)
      call recv(comm, result%energy%mrpt2, source, tag, status)
      call recv(comm, result%energy%solvation, source, tag, status)
      call recv(comm, result%energy%mp2%ss_scale, source, tag, status)
      call recv(comm, result%energy%mp2%os_scale, source, tag, status)
      call recv(comm, result%energy%mp2%ss, source, tag, status)
      call recv(comm, result%energy%mp2%os, source, tag, status)
      call recv(comm, result%energy%f12%correction, source, tag, status)
      call recv(comm, result%energy%f12%cabs_singles, source, tag, status)
      call recv(comm, result%energy%cc%singles, source, tag, status)
      call recv(comm, result%energy%cc%doubles, source, tag, status)
      call recv(comm, result%energy%cc%triples, source, tag, status)
      result%has_energy = .true.

      ! Receive fragment metadata
      call recv(comm, result%distance, source, tag, status)
      call recv(comm, result%scf_status, source, tag, status)
      call recv(comm, result%scf_iterations, source, tag, status)
      call recv(comm, result%has_orbitals, source, tag, status)
      call recv(comm, result%homo, source, tag, status)
      call recv(comm, result%lumo, source, tag, status)

      ! Receive gradient flag and data (blocking to avoid needing multiple request handles)
      call recv(comm, result%has_gradient, source, tag, status)
      if (result%has_gradient) then
         ! Receive allocatable gradient array (MPI lib handles allocation)
         call recv(comm, result%gradient, source, tag, status)
      end if

      ! Receive Hessian flag and data (blocking to avoid needing multiple request handles)
      call recv(comm, result%has_hessian, source, tag, status)
      if (result%has_hessian) then
         ! Receive allocatable Hessian array (MPI lib handles allocation)
         call recv(comm, result%hessian, source, tag, status)
      end if

      ! Receive dipole flag and data (blocking to avoid needing multiple request handles)
      call recv(comm, result%has_dipole, source, tag, status)
      if (result%has_dipole) then
         ! Receive allocatable dipole array (MPI lib handles allocation)
         call recv(comm, result%dipole, source, tag, status)
      end if

      ! Receive dipole derivatives flag and data (blocking to avoid needing multiple request handles)
      call recv(comm, result%has_dipole_derivatives, source, tag, status)
      if (result%has_dipole_derivatives) then
         ! Receive allocatable dipole derivatives array (MPI lib handles allocation)
         call recv(comm, result%dipole_derivatives, source, tag, status)
      end if

      call recv_shielding(result, comm, source, tag, status)
      call recv_polarizability_derivatives(result, comm, source, tag, status)
      call recv_bond_orders(result, comm, source, tag, status)

      ! Receive excited states, every array under one flag
      call recv(comm, result%has_excited_states, source, tag, status)
      if (result%has_excited_states) then
         call recv(comm, present_excitation_energies, source, tag, status)
         if (present_excitation_energies) then
            call recv(comm, result%excitation_energies, source, tag, status)
         end if
         call recv(comm, present_excited_total_energies, source, tag, status)
         if (present_excited_total_energies) then
            call recv(comm, result%excited_total_energies, source, tag, status)
         end if
         call recv(comm, present_oscillator_strengths, source, tag, status)
         if (present_oscillator_strengths) then
            call recv(comm, result%oscillator_strengths, source, tag, status)
         end if
         call recv(comm, present_oscillator_strengths_velocity, source, tag, status)
         if (present_oscillator_strengths_velocity) then
            call recv(comm, result%oscillator_strengths_velocity, source, tag, status)
         end if
         call recv(comm, present_transition_dipoles, source, tag, status)
         if (present_transition_dipoles) then
            call recv(comm, result%transition_dipoles, source, tag, status)
         end if
         call recv(comm, present_transition_velocities, source, tag, status)
         if (present_transition_velocities) then
            call recv(comm, result%transition_velocities, source, tag, status)
         end if
         call recv(comm, present_transition_dipole_origin, source, tag, status)
         if (present_transition_dipole_origin) then
            call recv(comm, result%transition_dipole_origin, source, tag, status)
         end if
         call recv(comm, present_nto_leading_weight, source, tag, status)
         if (present_nto_leading_weight) then
            call recv(comm, result%nto_leading_weight, source, tag, status)
         end if
         call recv(comm, present_spin_square, source, tag, status)
         if (present_spin_square) then
            call recv(comm, result%excited_spin_square, source, tag, status)
         end if
         call recv(comm, present_state_spin, source, tag, status)
         if (present_state_spin) then
            call recv(comm, result%state_spin, source, tag, status)
         end if
      end if

      call recv_quao_rows(result, comm, source, tag)
      call recv_spin_orbit(result, comm, source, tag)

      call recv_error_state(result, comm, source, tag)
   end subroutine result_irecv

   pure function scf_not_converged_message(iterations) result(text)
      !! What to say when an SCF runs out of cycles and the run must stop
      !!
      !! Shared by every backend. **The escape hatch is named, and so is its
      !! cost**: `allow_crap_scf` lets a fragmented run finish, and the total it
      !! then reports is built partly from unconverged fragments.
      integer, intent(in) :: iterations
      character(len=:), allocatable :: text

      character(len=16) :: cycles

      write (cycles, "(i0)") iterations
      text = "the SCF did not converge in "//trim(cycles)//" cycles at the "// &
             "requested threshold. Raise keywords.scf.maxiter, or loosen "// &
             "keywords.scf.tolerance, or -- in a fragmented run where a few "// &
             "fragments out of many will not converge whatever you do -- set "// &
             "keywords.scf.allow_crap_scf to true. That lets the calculation "// &
             "finish and records every fragment that failed in the output "// &
             "under 'unconverged', with the monomers each was built from and "// &
             "how much energy they carry, which is enough for the Python "// &
             "interface to build a follow-up job over just those. The total "// &
             "reported by such a run is built partly from unconverged "// &
             "fragments, so it is a result to follow up rather than to trust."
   end function scf_not_converged_message

   pure function scf_status_label(status) result(text)
      !! One word for a status, for a table column or a log line
      integer, intent(in) :: status
      character(len=3) :: text

      select case (status)
      case (SCF_CONVERGED)
         text = "yes"
      case (SCF_NOT_CONVERGED)
         text = "NO "
      case default
         text = "?  "
      end select
   end function scf_status_label

   pure subroutine frontier_orbitals(energies, occupations, homo, lumo, found)
      !! Pick HOMO and LUMO out of an ascending orbital spectrum
      !!
      !! Occupation-driven rather than counting electrons, so the same routine
      !! serves restricted and unrestricted spectra. The threshold is half an
      !! electron, which under Fermi smearing names the same pair as any other
      !! cut for a molecule with a real gap, and is arbitrary without one.
      real(dp), intent(in) :: energies(:)
      real(dp), intent(in) :: occupations(:)
      real(dp), intent(out) :: homo, lumo
      logical, intent(out) :: found

      integer :: i, i_homo

      homo = 0.0_dp
      lumo = 0.0_dp
      found = .false.
      i_homo = 0
      do i = 1, min(size(energies), size(occupations))
         if (occupations(i) > 0.5_dp) i_homo = i
      end do

      ! Nothing occupied, or nothing empty: no frontier pair to report.
      if (i_homo < 1 .or. i_homo >= size(energies)) return

      homo = energies(i_homo)
      lumo = energies(i_homo + 1)
      found = .true.
   end subroutine frontier_orbitals

end module mqc_result_types
