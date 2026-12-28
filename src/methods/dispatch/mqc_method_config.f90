!! Unified configuration type for quantum chemistry method creation
module mqc_method_config
   !! Configuration types for every quantum chemistry method.
   !!
   !! `method_config_t` holds one nested config per method family, and the
   !! factory reads from whichever one the method type names.
   use pic_types, only: int32, dp
   use mqc_program_limits, only: MAX_ORBITAL_LABEL_LEN
   use mqc_scf_types, only: guess_step_t, scf_numerics_t, deltascf_options_t
   use mqc_method_types, only: METHOD_TYPE_UNKNOWN
   use mqc_cube_config, only: cube_config_t
   use mqc_local_correlation, only: local_correlation_t
   use mqc_calculation_defaults, only: N_COUPLING_TERMS, &
                                       DEFAULT_DISPLACEMENT, DEFAULT_VDW_SCALE, DEFAULT_DYNAMIC_TOL, &
                                       DEFAULT_DYNAMIC_MAXITER, EFP_RESPONSE_AUTO, HESSIAN_METHOD_ANALYTIC, &
                                       RAMAN_METHOD_ANALYTIC, &
                                       DEFAULT_RESPONSE_BATCH, DEFAULT_RESPONSE_TOL, &
                                       DEFAULT_RESPONSE_MAX_ITER, &
                                       DEFAULT_STABILITY_TOL, &
                                       DEFAULT_STABILITY_MAX_ITER, &
                                       DEFAULT_EXCITED_TOL, &
                                       DEFAULT_EXCITED_MAX_ITER, &
                                       DEFAULT_EXCITED_BATCH, &
                                       DEFAULT_SOSCF_START, DEFAULT_COSX_GRID, &
                                       DEFAULT_GDM_START, DEFAULT_GDM_MAX_ROTATION
   implicit none
   private

   public :: method_config_t
   public :: scf_config_t, xtb_config_t, dft_config_t, mcscf_config_t
   public :: scf_options_t
   public :: scf_numerics_t, deltascf_options_t  !! Re-exported from mqc_config_types
   public :: correlation_config_t, cc_config_t, f12_config_t
   public :: excited_config_t
   public :: efp_config_t
   public :: efmo_config_t
   public :: neo_config_t
   public :: pcm_config_t
   public :: properties_config_t

   !============================================================================
   ! SCF Configuration (shared by HF and DFT)
   !============================================================================
   type :: scf_config_t
      !! Shared SCF settings for HF and DFT methods
      logical :: cartesian = .false.
         !! `model.cartesian`; see `mqc_config_t`.
      integer :: max_iter = 100
         !! Maximum SCF iterations
      real(dp) :: energy_convergence = 1.0e-8_dp
         !! Energy convergence threshold (Hartree)
      real(dp) :: density_convergence = 1.0e-6_dp
         !! Density matrix convergence threshold
      real(dp) :: gradient_convergence = 0.0_dp
         !! `keywords.scf.gradient_tolerance` -- pyscf's `conv_tol_grad`.
         !!
         !! Zero means "not set", and the SCF then derives `sqrt(tolerance)`,
         !! pyscf's own default. Set it when what you want from the run is the
         !! *density* rather than the energy: the energy's error goes as the
         !! commutator squared and the density's only as the commutator, so the
         !! derived value bounds the second far more loosely than the first.
      real(dp) :: linear_dependence = 0.0_dp
         !! `keywords.scf.linear_dependence_threshold`. Overlap eigenvalues at
         !! or below this are dropped as linearly dependent. Raise it to shed
         !! more of a diffuse basis, lower it to keep modes the default would
         !! discard.
         !!
         !! Zero means "not set", and the orthogonaliser then uses
         !! `LINEAR_DEPENDENCE_TOL` in `mqc_scf_common`. A sentinel rather than
         !! a second copy of that constant.
      logical :: max_iter_set = .false.
         !! Whether the deck named `keywords.scf.maxiter`. A path whose own
         !! default differs from the shared one -- MAKEFP, at 200 iterations --
         !! needs to tell "the deck asked for 100" from "the deck said nothing".
      logical :: energy_convergence_set = .false.
      logical :: density_convergence_set = .false.
         !! Whether the deck named these, as opposed to inheriting them. A
         !! caller with a stricter default of its own -- MAKEFP -- keeps that
         !! default when they are false and honours the deck when they are true.
      real(dp) :: level_shift = 0.0_dp
         !! Hartree added to the virtual block of the Fock matrix before each
         !! diagonalisation, to widen the gap the next density is built through.
         !! Zero is off. Tapered to zero as the SCF converges, so that the
         !! orbitals and orbital energies reported at exit belong to the
         !! unshifted operator -- see `mqc_czt_rhf`, where that matters more
         !! than it looks.
      logical :: use_diis = .true.
         !! Use DIIS acceleration
      integer :: diis_size = 8
         !! Number of Fock matrices for DIIS
      logical :: incremental_fock = .true.
         !! Build each iteration's Fock matrix from the density *change* since
         !! the last full build, rather than from the density.
         !!
         !! On by default: exact to the convergence threshold and several times
         !! cheaper late in an SCF. False forces a full build every iteration,
         !! which is what to reach for when an SCF stalls or wanders, since the
         !! incremental path accumulates a correction. It is also the honest
         !! setting for timing a Fock build.
      character(len=32) :: accelerator = "diis"
         !! `keywords.scf.accelerator`: 'diis' (the default), 'adiis' or
         !! 'ediis'. The energy-based pair runs only while the error is large
         !! and hands over to DIIS below `ACCEL_SWITCH`, so naming one chooses a
         !! different opening, not a different endgame.
      character(len=32) :: convergence_metric = "standard"
         !! `keywords.scf.convergence_metric`; see `mqc_scf_convergence`.
      character(len=32) :: guess = "auto"
         !! Initial guess: 'core', 'gwh', 'sac', 'sad', 'sap', 'minao', 'basis_set_projection',
         !! or 'auto'
         !!
         !! 'auto' lets the backend pick: the CPU path resolves it to 'sad'
         !! and cuEST to 'gwh'. An explicit spelling wins over both.
      logical :: guess_set = .false.
         !! The deck named it, as `scf_numerics_t` has it
      character(len=32) :: eri_path = "hybrid"
         !! `keywords.scf.eri_path`: which four-centre integral path the CPU
         !! backend takes. 'hybrid' (the default) for the rotated-axis path on
         !! s, p and L shell quartets, Head-Gordon-Pople on those that touch d
         !! and Rys on the rest; 'rys' for every quartet by Rys; 'rotaxis' for
         !! the rotated-axis McMurchie-Davidson path up to L, Rys on the rest;
         !! 'hgp' for the Obara-Saika path with the Head-Gordon-Pople
         !! contract-then-transfer split up to d, Rys on the rest; 'auto' is
         !! 'rotaxis'. Chosen once per run, in `set_eri_path`.
      type(guess_step_t), allocatable :: guess_steps(:)
         !! The basis ladder for 'basis_set_projection', one entry per
         !! preliminary SCF in order. The target basis is the model's and is not
         !! repeated here.
      logical :: allow_crap_scf = .false.
         !! Accept a non-converged SCF rather than stopping. See mqc_config_types.
      logical :: unrestricted = .false.
         !! Force an unrestricted (UHF/UKS) treatment even for a closed shell.
         !! Needed for broken-symmetry singlets, and the cleanest check that
         !! the unrestricted code reduces to the restricted result.
      logical :: restricted_open = .false.
         !! Restricted open-shell (ROHF/ROKS) treatment of an open shell.
      character(len=32) :: aux_basis_set = "def2-universal-jkfit"
         !! Auxiliary (JKFIT) basis for the density-fitted J and K. Required,
         !! not optional, for the cuEST backend, which exposes no conventional
         !! four-index ERI path and so always fits.
      logical :: aux_basis_named = .false.
         !! Whether a deck actually asked for the set above, as opposed to
         !! inheriting the default.
         !!
         !! **`len_trim(aux_basis_set) > 0` cannot answer that**, because the
         !! default is not optional: it is true whether or not anyone asked. A
         !! double hybrid's perturbative term used it that way and so fitted
         !! itself with a JKFIT set nobody named -- exactly the kind of
         !! auxiliary `correlation_aux_basis` warns against for an (ia|jb) block.
      logical :: density_fitting = .false.
         !! Fit J and K against `aux_basis_set` on the CPU backend.
         !!
         !! Off by default, and only the CPU backend reads it: cuEST has no
         !! four-index path and fits whether or not this is set. libcint has
         !! both, and `aux_basis_set` carries a default, so which one runs has
         !! to be asked for rather than inferred from an auxiliary being present.
      logical :: cosx = .false.
         !! `keywords.scf.exchange: "cosx"`. Build the exchange matrix by
         !! chain-of-spheres quadrature, with the Coulomb matrix still fitted.
         !! CPU backend only, restricted only, and only with `density_fitting`.
      integer :: cosx_grid = DEFAULT_COSX_GRID
         !! `keywords.scf.cosx_grid`, 1 to 3: the size of the exchange grids
      logical :: cosx_final_grid = .true.
         !! `keywords.scf.cosx_final_grid`: the final energy on the larger grid
   end type scf_config_t

   !============================================================================
   ! EFP Configuration (MAKEFP)
   !============================================================================
   type :: efp_config_t
      !! What `keywords.efp` carries into a MAKEFP run
      !!
      !! None of it is an SCF setting: the SCF a potential runs is configured by
      !! `keywords.scf`, and what is here belongs to the stages after it -- the
      !! response solve and the screening fit.
      real(dp) :: dynamic_tolerance = DEFAULT_DYNAMIC_TOL
         !! Residual target for the frequency-dependent response solve. The one
         !! setting in this group that changes the numbers written: the dynamic
         !! polarizabilities, and every dispersion energy computed from them
         !! downstream, are converged to this and no further.
      integer :: dynamic_maxiter = DEFAULT_DYNAMIC_MAXITER
         !! Iterations that solve gets per system before it declines to converge.
      integer :: response_batch = DEFAULT_RESPONSE_BATCH
         !! Densities per integral pass in the matrix-free response. A tuning
         !! knob, not physics -- the answer does not change, only how long it
         !! takes. See `DEFAULT_RESPONSE_BATCH`.
      logical :: allow_crap_response = .false.
         !! Take whatever the response solve reached when it runs out of
         !! iterations, instead of refusing.
         !!
         !! Named after `allow_crap_scf` and meant as literally: the potential
         !! that comes out is wrong, and how wrong is not bounded by anything.
         !! `dynamic_maxiter: 1` with this on is one pass through the whole
         !! pipeline, which is what profiling wants.
      integer :: response = EFP_RESPONSE_AUTO
         !! Build the response operator, never build it, or decide on size.
      real(dp) :: vdw_scale = DEFAULT_VDW_SCALE
         !! Innermost layer of the charge-penetration screening grid, as a
         !! fraction of a van der Waals radius. GAMESS's `VDWSCL`.
      logical :: quadrupole_blocks = .true.
         !! Write the dipole-quadrupole and quadrupole-quadrupole dynamic
         !! blocks, which cost the response solve five quadrupole-driven
         !! perturbations on top of the three dipole ones. GAMESS's `DISP7` and
         !! `DISP8`, both on by default there too.
   end type efp_config_t

   type :: efmo_config_t
      !! What an EFMO run needs beyond the basis and the SCF settings
      !!
      !! Two numbers, from two places on purpose. `rcut` decides which pairs
      !! are solved quantum mechanically, which is a property of the partition,
      !! so a deck sets it in `keywords.fragmentation` beside FMO's `resppc`.
      !! `charge_transfer` says what the method does with the pairs once split,
      !! and lives in `keywords.efmo`.
      !!
      !! The MAKEFP settings an EFMO run also needs are not duplicated here:
      !! `keywords.efp` already carries them and reaches the backend through
      !! `efp_config_t`, the same object a MakeFP run uses.
      real(dp) :: rcut = 2.0_dp
         !! `R_cut` of eq 2, **unitless**: an interatomic separation divided by
         !! the two van der Waals radii, so 1 is contact. A pair at or inside it
         !! is an in-vacuo quantum dimer with its pair induction subtracted; a
         !! pair beyond it is Coulomb, dispersion, exchange repulsion and charge
         !! transfer between two effective fragments. Nothing to do with
         !! `keywords.fragmentation.cutoffs`, which is in Angstrom.
      logical :: charge_transfer = .true.
         !! Include `E_IJ^CT` in the far pairs. GAMESS's EFMO does; the original
         !! 2012 method used electrostatics alone, so it is switchable.
      real(dp) :: induction_damping = 0.0_dp
         !! `keywords.efmo.induction_damping`: `a` in the Tang-Toennies-like
         !! factor `1 - exp(-a R^2)(1 + a R^2)` applied to every induction
         !! field, pair and total alike. Zero is off; 0.6 is GAMESS's cluster
         !! value.
   end type efmo_config_t

   type :: neo_config_t
      !! What `keywords.neo` carries: which nuclei get orbitals, and in what basis
      !!
      !! Nuclear-electronic orbital theory. Absent from the deck, every nucleus
      !! is classical and the rest of this is never read.
      logical :: active = .false.
      character(len=64) :: nuclear_basis = "pb4-d"
         !! The proton basis, resolved through the ordinary basis lookup from
         !! `basis_sets/neo/`
      integer, allocatable :: quantum_indices(:)
         !! Atoms to quantise, 1-based here; the deck writes them 0-based
      character(len=8), allocatable :: quantum_symbols(:)
         !! Or every atom of these elements, e.g. ["H"]
      character(len=8) :: epc = ""
         !! Electron-proton correlation functional for NEO-DFT: "17-1",
         !! "17-2", or empty for none
   end type neo_config_t

   !============================================================================
   ! XTB Configuration (GFN1, GFN2)
   !============================================================================
   type :: xtb_config_t
      !! Configuration for semi-empirical xTB methods
      real(dp) :: accuracy = 0.01_dp
         !! Numerical accuracy parameter
      real(dp) :: electronic_temp = 300.0_dp
         !! Electronic temperature in Kelvin (Fermi smearing)

      ! Solvation
      character(len=32) :: solvent = ""
         !! Solvent name: "water", "ethanol", etc. Empty for gas phase
      character(len=16) :: solvation_model = ""
         !! Solvation model: "alpb", "gbsa", "cpcm"
      logical :: use_cds = .true.
         !! Include non-polar CDS terms
      logical :: use_shift = .true.
         !! Include solution state shift
      real(dp) :: dielectric = -1.0_dp
         !! Dielectric constant (-1 = use solvent table)
      integer :: cpcm_nang = 110
         !! Angular grid points for CPCM
      real(dp) :: cpcm_rscale = 1.0_dp
         !! Radii scaling for CPCM
   contains
      procedure :: has_solvation => xtb_has_solvation
      procedure :: configure => xtb_configure
      procedure :: get_solvation_info => xtb_get_solvation_info
   end type xtb_config_t

   !============================================================================
   ! DFT Configuration (uses scf_config_t for SCF settings)
   !============================================================================
   type :: dft_config_t
      !! Configuration for Kohn-Sham DFT. SCF settings come from `scf_config_t`.
      character(len=32) :: functional = "b3lyp"
         !! XC functional: "lda", "pbe", "b3lyp", "m06-2x", etc.

      ! Integration grid
      character(len=16) :: grid_type = "medium"
         !! Grid quality: "coarse", "medium", "fine", "ultrafine"
      integer :: grid_level = 3
         !! Standard grid tables, 0 to 9. Three is the usual production default.
      integer :: nlc_grid_level = -1
         !! `keywords.dft.nlc_grid_level`, the quadrature VV10's double integral
         !! uses. Separate from `grid_level` because the non-local term costs
         !! the *product* of two grid sizes while everything else costs one.
         !! Negative means the backend's own default.
      real(dp) :: screening_tolerance = 1.0e-12_dp
         !! AO value below which a shell is dropped from a grid block.
      real(dp) :: small_rho_cutoff = 0.0_dp
         !! Grid points with `abs(rho*w)` not above this over the grid size, on the
         !! guess density, are dropped once per SCF; zero or negative keeps the whole grid.
      integer :: block_size = -1
         !! Grid points per block; -1 keeps the backend default.
      integer :: radial_points = 75
         !! Radial grid points per atom
      integer :: angular_points = 302
         !! Angular grid points (Lebedev)

      ! Density fitting
      logical :: use_density_fitting = .false.
         !! Use RI-J approximation
      character(len=32) :: aux_basis_set = ""
         !! Auxiliary basis for density fitting

      ! Dispersion correction
      logical :: use_dispersion = .false.
         !! Add empirical dispersion
      character(len=16) :: dispersion_type = "d3bj"
         !! Which correction, in the spelling `keywords.dft.dispersion` uses:
         !! "d3bj" or "d4". See `DISPERSION_KINDS` in `mqc_dispersion_names`.
   end type dft_config_t

   !============================================================================
   ! MCSCF/CASSCF Configuration
   !============================================================================
   type :: pcm_config_t
      !! A polarizable continuum: the cavity, the solvent, and the charge solve
      !!
      !! Backend-neutral in shape. The cuEST path hands the cavity and the charge
      !! solve to the library; the CPU path builds both itself in
      !! `mqc_czt_pcm`. tblite's CPCM is configured through `xtb_config_t`
      !! and builds its own cavity; the two are separate models and share no
      !! settings.
      logical :: enabled = .false.
      character(len=16) :: method = "cpcm"
         !! Which continuum model the surface charges solve: "cpcm"
         !! (conductor-like, scale factor (eps-1)/eps) or "iefpcm" (the integral
         !! equation formalism, scale (eps-1)/(eps+1) with the D-matrix terms).
         !! Two different models with different energies, so the choice is
         !! named, not defaulted per backend. Only the CPU path reads it;
         !! cuEST's solver is fixed and refuses "iefpcm" rather than
         !! substituting.
      character(len=16) :: correlation = "none"
         !! How a correlated method meets the continuum. "none" refuses the
         !! combination. "pte": the reference is solvated and the correlation
         !! runs on its orbitals, the reaction field staying the reference's.
         !! "ptd": reference and correlation run in the gas phase, and the
         !! solvation free energy is then evaluated once with the relaxed
         !! correlated density. Two different energies; only the CPU path
         !! reads it.
      real(dp) :: dielectric = -1.0_dp
         !! Solvent dielectric. No solvent-name table on this path, on purpose:
         !! see `mqc_config_types`.
      integer :: angular_points = 110
         !! Lebedev points per atom on the cavity surface.
      real(dp) :: radii_scale = 1.2_dp
         !! Scaling from van der Waals radii, per `mqc_pcm_radii`.
      real(dp) :: zeta = 2.0_dp
         !! Gaussian switching prefactor for the smooth surface. Unverified
         !! against cuEST's convention -- see `DEFAULT_PCM_ZETA`.
      real(dp) :: tolerance = 1.0e-8_dp
         !! Residual the surface-charge solve must reach.
      integer :: max_iter = 100
         !! Iterations that solve is allowed.
   end type pcm_config_t

   type :: properties_config_t
      !! Analyses to run once the wave function exists
      character(len=32) :: bonding_analysis = "none"
      character(len=:), allocatable :: fukui_population
      character(len=:), allocatable :: fukui_guess
         !! "neutral" (default) or "independent". See `mqc_config_t`.
      type(deltascf_options_t) :: fukui_scf
         !! How the ion SCFs converge. Already resolved against `keywords.scf`
         !! by the time it reaches here, so a consumer reads these fields
         !! directly and never tests a sentinel.
      character(len=:), allocatable :: charges_scheme
         !! Allocated when `properties.charges` asked for partial charges;
         !! "mulliken", "chelpg", "hirshfeld" or "mbis". Unallocated means no charges, which is why
         !! this is allocatable rather than a "none" sentinel like
         !! `bonding_analysis` -- there is no scheme that means "do not".
      logical :: raman = .false.
         !! `properties.raman` asked for Raman activities with the Hessian.
      integer :: raman_method = RAMAN_METHOD_ANALYTIC
         !! How the polarizability derivatives are obtained, one of the
         !! `RAMAN_METHOD_*` constants.
      logical :: nmr_shielding = .false.
         !! `properties.nmr` asked for nuclear magnetic shielding tensors.
      real(dp), allocatable :: nmr_probes(:, :)
         !! (3, n) Bohr: points with no nucleus at which to take the
         !! shielding too. Unallocated when the deck gave none.
      logical :: electric_field_gradient = .false.
         !! `properties.electric_field_gradient` asked for the field
         !! gradient at each nucleus.
      logical :: spin_spin_coupling = .false.
         !! `properties.spin_spin_coupling` asked for the J couplings.
      logical :: spin_spin_terms(N_COUPLING_TERMS) = .true.
      logical :: spin_spin_terms_named = .false.
         !! The deck named the terms, and did not leave them at the default.
         !! Which of the four terms of a coupling, indexed by `COUPLING_*`.
      logical :: polarizability = .false.
         !! `properties.polarizability` asked for the static polarizability.
      logical :: natural_orbitals = .false.
         !! `properties.natural_orbitals` asked for natural occupations
      logical :: intrinsic_orbitals = .false.
         !! `properties.intrinsic_orbitals` asked for IAO charges and IBOs
      integer :: intrinsic_exponent = 4
         !! The localisation exponent for the bond orbitals, 2 or 4
      character(len=16) :: density = "scf"
         !! Which density `charges`, `bond_orders` and `bonding_analysis` are
         !! of. "scf" is the reference's, whatever method runs on top of it.
         !! "relaxed" is the correlated method's relaxed density, which exists
         !! for closed-shell `ri-mp2` only; the bonding analysis then runs on
         !! that density's natural orbitals.
      character(len=:), allocatable :: bond_order_scheme
         !! Allocated when `properties.bond_orders` asked for bond orders over
         !! the converged density; "mayer". Unallocated means none, for the
         !! same reason `charges_scheme` is allocatable.
      logical :: bonding_energy = .false.
      logical :: bonding_no_sharing = .false.
      logical :: bonding_adaptation_split = .false.
         !! `properties.bonding_analysis.adaptation_split`
      logical :: bonding_restrict_localization = .false.
      character(len=32) :: bonding_no_sharing_ci = "transform"
      character(len=16) :: bonding_free_atom = "uhf"
         !! The free atom `adaptation_split` measures each atom against: "uhf",
         !! "mcscf" or "mcscf_cartesian".
      integer, allocatable :: bonding_atom_charges(:)
         !! The charge each atom carries free and in the no-sharing wave
         !! function; unallocated is every atom neutral.
      character(len=64) :: bonding_minimal_basis = "aambs"
         !! The free-atom minimal basis the bonding analysis projects on, a
         !! file stem under `basis_sets/aambs/`.
      real(dp) :: bonding_threshold = 1.0_dp
      integer :: bonding_max_sweeps = 2000
      type(cube_config_t) :: bonding_cube
         !! Quasi-atomic orbitals to write as cube files; nothing by default.
      logical :: bonding_molden = .false.
         !! Write the core and quasi-atomic orbitals to one Molden file.
   end type properties_config_t

   !============================================================================
   ! Excited-state (linear response) Configuration
   !============================================================================
   type :: excited_config_t
      !! Linear-response excited states: how many, of what kind, how they solve
      !!
      !! Backend-neutral in shape, and separate from `cc_config_t` on purpose:
      !! these are the TDHF/TDDFT roots of the reference itself, not an EOM
      !! treatment on top of a coupled-cluster wave function. The cenzontle
      !! backend solves it, on an `Energy` driver; see
      !! `excited_decline_reason` in `mqc_czt_bridge` for the calculations it
      !! is refused on and why.
      logical :: enabled = .false.
         !! Whether any excited state was asked for. Derived from
         !! `n_states > 0` by the adapter rather than read from a deck, so
         !! there is no second way to turn the block on and off.
      integer :: n_states = 0
         !! Roots to converge. Zero leaves the calculation exactly as it was.
      character(len=16) :: method = "rpa"
         !! "tda" or "rpa"; see `mqc_config_types` for what each one is.
      character(len=16) :: spin = "singlet"
         !! "singlet", "triplet" or "both".
      logical :: spin_set = .false.
         !! Whether `spin` came from the deck rather than from the default
         !! above. A backend whose reference has no spin-adapted manifolds
         !! refuses an explicit request and answers a silent one.
      character(len=16) :: spin_orbit = "none"
         !! "none", "somf", "one_electron" or "koseki": the operator the roots
         !! are coupled through, if any.
      real(dp) :: tolerance = DEFAULT_EXCITED_TOL
         !! Residual at which a root is accepted.
      integer :: max_iter = DEFAULT_EXCITED_MAX_ITER
         !! Cycles the solver may take.
      integer :: max_subspace = 0
         !! Trial vectors the subspace may hold; zero is the solver's own rule.
      integer :: batch = DEFAULT_EXCITED_BATCH
         !! Trial vectors sharing one pass over the integrals.
   end type excited_config_t

   type, extends(scf_numerics_t) :: scf_options_t
      !! What every self-consistent-field method carries, defined once
      !!
      !! **The convergence knobs live one level down, in `scf_numerics_t`.**
      !! `max_iter`, the tolerances, the level shift, DIIS and the accelerator
      !! are inherited from there rather than declared here, so that a second
      !! SCF in the same run -- the deltaSCF ions behind a Fukui analysis --
      !! can carry them without also carrying a basis, a `pcm` and a
      !! `properties` block it has no use for. Reading `options%max_iter` is
      !! unchanged by that; the field is inherited, not moved away.
      !!
      !! Method options **extend** this rather than holding it as a component,
      !! so a method cannot forget a field it does not own. Anything specific to
      !! one reference -- a functional, a grid, coupled-cluster settings --
      !! belongs in the extending type.
      !!
      !! **Adding a field here means adding it in two more places**:
      !! `configure_scf` in `mqc_method_factory`, which fills it from the deck,
      !! and `apply_scf_settings` in `mqc_cuest_iface`, which hands it to the
      !! backend. `test/test_mqc_scf_options.f90` asserts the second for every
      !! field, so add it there too.
      character(len=32) :: basis_set = "sto-3g"
         !! Orbital basis set name
      character(len=32) :: ecp_set = ""
         !! Effective core potential set, empty for an all-electron run
      character(len=16) :: relativistic = "none"
         !! `model.relativistic`: "none", or "sfx2c1e" for the spin-free
         !! one-electron X2C core Hamiltonian
      character(len=32) :: aux_basis_set = "def2-universal-jkfit"
         !! Auxiliary (JKFIT) basis for the density-fitted J and K
      logical :: aux_basis_named = .false.
         !! Whether the deck asked for `aux_basis_set`. See `scf_config_t`.
      character(len=32) :: corr_aux_basis_set = ""
         !! `keywords.correlation.aux_basis`; blank takes `aux_basis_set`
      type(local_correlation_t) :: local
         !! `keywords.correlation.local`. Here and not on the Hartree-Fock
         !! options because a double hybrid's second-order term takes it too.
      logical :: cartesian = .false.
         !! `model.cartesian`; see `mqc_config_t`.
      logical :: spherical = .true.
         !! Use spherical (true) or Cartesian (false) basis
      logical :: unrestricted = .false.
         !! Force UHF/UKS even for a closed shell
      logical :: restricted_open = .false.
         !! ROHF/ROKS for an open shell
      logical :: density_fitting = .false.
         !! Fit J and K rather than computing exact integrals
      logical :: cosx = .false.
         !! Build the exchange matrix by chain-of-spheres quadrature; see
         !! `scf_config_t`
      integer :: cosx_grid = DEFAULT_COSX_GRID  !! See `scf_config_t`
      logical :: cosx_final_grid = .true.  !! See `scf_config_t`
      logical :: freeze_core = .true.
         !! Exclude core orbitals from a post-SCF correlation treatment. Always
         !! filled from `correlation_config_t`, whose default this must match:
         !! a mismatch bites whenever this type is constructed directly, in a
         !! test or a new call path.
      integer :: n_frozen_core = -1
         !! Core orbitals to freeze; -1 counts them from the elements
      character(len=16) :: backend = "auto"
         !! Which backend evaluates the integrals
      integer :: device_rank = 0
         !! Node-local MPI rank, for spreading ranks across a node's GPUs
      logical :: verbose = .false.
         !! Print SCF iterations
      real(dp) :: hessian_displacement = DEFAULT_DISPLACEMENT
         !! Step for a finite-difference Hessian, in Bohr.
         !!
         !! Here because the method is what runs the displacements.
      real(dp) :: hessian_response_tol = DEFAULT_RESPONSE_TOL
      integer :: hessian_response_max_iter = DEFAULT_RESPONSE_MAX_ITER
      integer :: hessian_response_batch = DEFAULT_RESPONSE_BATCH
         !! The analytic Hessian's coupled-perturbed solve: where it stops, how
         !! long it may take, and how many perturbations share a pass.
      integer :: hessian_method = HESSIAN_METHOD_ANALYTIC
         !! How the Hessian is obtained, one of the `HESSIAN_METHOD_*`
         !! constants; `keywords.hessian.method`.
      logical :: stability = .false.
         !! Diagonalise the electronic Hessian after the SCF converges and
         !! report whether the solution is a minimum. See
         !! `mqc_czt_ov_hessian` for what "a minimum" covers.
      real(dp) :: stability_tol = DEFAULT_STABILITY_TOL
      integer :: stability_max_iter = DEFAULT_STABILITY_MAX_ITER
         !! Where that diagonalisation stops and how long it may take.
         !!
         !! `second_order` and `soscf_start` are **not** here: they say how the
         !! SCF is driven rather than what is analysed afterwards, so they live
         !! in `scf_numerics_t`, which this type extends and every SCF in the
         !! program is configured by.
      type(pcm_config_t) :: pcm
         !! Continuum solvation. A property of the reference rather than of the
         !! functional, so every extending type inherits it.
      type(properties_config_t) :: properties
         !! Population analysis and other post-SCF properties
      type(excited_config_t) :: excited
         !! Linear-response excited states, when a deck asked for any. Carried
         !! as one component rather than as seven flat fields for the reason
         !! `pcm` is: the whole block copies in one assignment at each of the
         !! three layers below, so a field added to it cannot be dropped on the
         !! way to the backend.
   end type scf_options_t

   type :: mcscf_config_t
      !! Configuration for MCSCF/CASSCF method

      ! Active space definition
      character(len=MAX_ORBITAL_LABEL_LEN), allocatable :: avas_orbitals(:)
         !! Atomic orbital labels the active space should be built from, e.g.
         !! "N 2p". Unallocated means the space was given by counts instead.
      logical :: full_valence = .false.
         !! Take the whole valence shell as the active space
      real(dp) :: avas_threshold = 0.2_dp
      integer :: n_active_electrons = 0
         !! Number of active electrons
      integer :: n_active_orbitals = 0
         !! Number of active orbitals
      integer :: n_inactive_orbitals = -1
         !! Inactive orbitals (-1 = auto from nelec)
      logical :: optimize_orbitals = .true.
         !! Move the orbitals as well as the CI coefficients.
         !!
         !! True is CASSCF, false is CASCI on whatever the reference SCF
         !! produced. Both spellings parse to `METHOD_TYPE_MCSCF`, so the
         !! distinction is carried here instead: defaulted from the method name
         !! by the reader and overridable by `keywords.mcscf.optimize_orbitals`.
      logical :: freeze_core = .false.
         !! Leave the core orbitals as the reference SCF made them while the
         !! others are optimised
      integer :: n_frozen_core = -1
         !! How many of them; -1 counts them from the elements
      character(len=:), allocatable :: checkpoint
         !! File the orbitals are written to at every macro-iteration, and
         !! started from where it exists. Unallocated is neither.

      ! State averaging
      integer :: n_states = 1
         !! Number of states for SA-CASSCF
      real(dp), allocatable :: state_weights(:)
         !! State weights (must sum to 1)
      integer, allocatable :: gradient_roots(:)
         !! `keywords.mcscf.gradient_roots`, 1-based. Unallocated means every
         !! state. Only meaningful on a Gradient driver with `n_states > 1`;
         !! `mqc_czt_bridge`'s `run_czt_mcscf` refuses it otherwise.
      integer, allocatable :: nac_pairs(:, :)
         !! `keywords.mcscf.nac_pairs`, shape (2, n_pairs), 1-based. Explicit
         !! opt-in only -- no "every pair" default. Only meaningful on a
         !! Gradient driver with `n_states > 1`; `mqc_czt_bridge`'s
         !! `run_czt_mcscf` refuses it otherwise.
      integer :: interstate_pair(2) = 0
         !! The pair, 1-based, whose undivided interstate coupling a gradient
         !! returns beside the state gradients. Zero for none. Set by the
         !! conical intersection search; no deck key reaches it.
      logical :: keep_orbitals = .false.
         !! Hand the converged orbitals back on the result, for the next
         !! geometry. No deck key reaches this or the two below.
      real(dp), allocatable :: initial_orbitals(:, :)
         !! (n_ao, n_mo) orbitals of a nearby geometry to start the CASSCF from
         !! in place of the reference SCF's. Orthonormalised here before use.
      integer :: initial_space(4) = 0
         !! The active space `initial_orbitals` were ordered for, as
         !! `calculation_result_t%mcscf_orbital_space`.

      ! Convergence
      integer :: max_macro_iter = 100
         !! Maximum orbital optimization iterations
      integer :: max_micro_iter = 50
         !! Maximum CI iterations per macro
      real(dp) :: orbital_convergence = 1.0e-6_dp
         !! Orbital gradient threshold
      logical :: orbital_convergence_set = .false.
         !! The deck named `orbital_convergence`, so it is used as it stands
      real(dp) :: ci_convergence = 1.0e-8_dp
         !! CI energy threshold

      ! Perturbative corrections
      logical :: use_pt2 = .false.
         !! `keywords.mcscf.pt2`: apply a perturbative correction after the
         !! CASSCF or CASCI
      character(len=16) :: pt2_type = "nevpt2"
         !! "nevpt2", strongly contracted; the reader refuses every other
         !! flavour
      real(dp) :: ipea_shift = 0.25_dp
         !! IPEA shift for CASPT2
      real(dp) :: imaginary_shift = 0.0_dp
         !! Imaginary shift for intruder states
      integer, allocatable :: ormas_subspaces(:)
         !! Active orbital each subspace starts at, from
         !! `keywords.mcscf.ormas`. Unallocated is a complete active space.
      integer, allocatable :: ormas_min_electrons(:)
      integer, allocatable :: ormas_max_electrons(:)
         !! Electrons allowed in each subspace, both spins together
      integer :: ormas_lone_pair_holes = -1
         !! `keywords.mcscf.ormas.lone_pair_holes`: the partition is the
         !! one-centre lone pairs, short of at most this many electrons, and
         !! the rest of the full valence space. Negative is not asked for.
      integer, allocatable :: ormas_lone_pairs(:)
         !! `keywords.mcscf.ormas.lone_pairs`: how many lone pairs each atom
         !! has. Unallocated decides it by each orbital's share on one atom.
      logical :: ormas_atomic_partition = .false.
         !! `keywords.mcscf.ormas.lone_pair_partition`: hold every lone pair to
         !! one atom's quasi-atomic orbitals while the orbitals are optimised
      logical :: ormas_coupled_steps = .true.
         !! `keywords.mcscf.ormas.coupled_steps`: false steps the orbitals at a
         !! fixed CI vector. Read with `ormas_atomic_partition` alone.
   end type mcscf_config_t

   !============================================================================
   ! Correlation Configuration (shared by MP2, CC, etc.)
   !============================================================================
   type :: correlation_config_t
      !! Shared settings for all post-HF correlation methods
      real(dp) :: energy_convergence = 1.0e-8_dp
         !! Correlation energy convergence threshold

      ! Frozen core
      integer :: n_frozen_core = -1
         !! Number of frozen core orbitals (-1 = auto from elements)
      logical :: freeze_core = .true.
         !! Whether to freeze core orbitals

      ! Density fitting for correlation
      logical :: use_df = .true.
         !! Use density fitting (RI) for correlation integrals

      ! Local correlation
      type(local_correlation_t) :: local
         !! Domains of localised pair natural orbitals, off unless `enabled`

      character(len=32) :: aux_basis_set = ""
         !! The correlation step's own fitting basis; blank takes the
         !! reference's

      ! Spin-component scaling (for MP2)
      logical :: use_scs = .false.
         !! Use spin-component scaled MP2
      real(dp) :: scs_ss = 1.0_dp/3.0_dp
         !! Same-spin scaling factor (default: 1/3 for SCS-MP2)
      real(dp) :: scs_os = 1.2_dp
         !! Opposite-spin scaling factor (default: 6/5 for SCS-MP2)
   end type correlation_config_t

   !============================================================================
   ! Coupled Cluster Configuration
   !============================================================================
   type :: cc_config_t
      !! Coupled-cluster specific settings (CCSD, CCSD(T), CC2, CC3, etc.)
      integer :: max_iter = 100
         !! Maximum CC iterations
      real(dp) :: amplitude_convergence = 1.0e-8_dp
         !! T-amplitude convergence threshold

      ! Excitation level
      logical :: include_triples = .false.
         !! Include (T) triples correction
      logical :: perturbative_triples = .true.
         !! Use perturbative (T) vs full CCSDT

      ! DIIS for CC
      logical :: use_diis = .true.
         !! Use DIIS for amplitude equations
      integer :: diis_size = 8
         !! DIIS subspace size
      logical :: spin_adapted = .true.
         !! Spatial-orbital (spin-adapted) formulation rather than spin orbitals.
         !! See mqc_config_types for why this is the default.

   end type cc_config_t

   !============================================================================
   ! F12 Explicitly Correlated Configuration
   !============================================================================
   type :: f12_config_t
      !! Settings for explicitly correlated F12 methods (MP2-F12, CCSD-F12, etc.)
      real(dp) :: geminal_exponent = 1.0_dp
         !! Slater-type geminal exponent (beta), 1/Bohr
      character(len=32) :: cabs_basis = ""
         !! Complementary basis for the resolutions of the identity. Empty
         !! means the orbital set's own, `<basis>-optri`.
      character(len=8) :: cc_variant = "(2)"
         !! How the geminals enter coupled cluster: "(2)", "f12a", "f12b" or
         !! "f12c", the last being (F12*)
   end type f12_config_t

   !============================================================================
   ! Main Configuration Type (Composition)
   !============================================================================
   type :: method_config_t
      !! Master configuration containing all method-specific configs

      !----- Common settings (all ab-initio methods) -----
      integer(int32) :: method_type = METHOD_TYPE_UNKNOWN
         !! Method type constant
      logical :: verbose = .false.
         !! Enable verbose output
      real(dp) :: hessian_displacement = DEFAULT_DISPLACEMENT
         !! Step for a finite-difference Hessian, in Bohr
      real(dp) :: hessian_response_tol = DEFAULT_RESPONSE_TOL
      integer :: hessian_response_max_iter = DEFAULT_RESPONSE_MAX_ITER
      integer :: hessian_response_batch = DEFAULT_RESPONSE_BATCH
         !! The analytic Hessian's coupled-perturbed solve
      integer :: hessian_method = HESSIAN_METHOD_ANALYTIC
         !! How the Hessian is obtained, one of the `HESSIAN_METHOD_*`
         !! constants; `keywords.hessian.method`.
      logical :: stability = .false.
         !! Diagonalise the electronic Hessian after the SCF converges and
         !! report whether the solution is a minimum. See
         !! `mqc_czt_ov_hessian` for what "a minimum" covers.
      real(dp) :: stability_tol = DEFAULT_STABILITY_TOL
      integer :: stability_max_iter = DEFAULT_STABILITY_MAX_ITER
         !! Where that diagonalisation stops and how long it may take.
      logical :: second_order = .false.
         !! Converge the SCF by trust-region Newton on the orbital rotations
         !! once DIIS has brought the commutator below `soscf_start`.
      real(dp) :: soscf_start = DEFAULT_SOSCF_START
         !! Where that switch happens, as a commutator.
      logical :: gdm = .false.
         !! Finish the SCF by geometric direct minimisation once DIIS has
         !! brought the commutator below `gdm_start`.
      real(dp) :: gdm_start = DEFAULT_GDM_START
         !! Where that switch happens, as a commutator.
      real(dp) :: gdm_max_rotation = DEFAULT_GDM_MAX_ROTATION
         !! Largest element of one step's rotation, radians.
      character(len=32) :: basis_set = "sto-3g"
         !! Basis set name (HF, DFT, MCSCF)
      character(len=32) :: ecp_set = ""
         !! Effective core potential set, empty for an all-electron run
      character(len=16) :: relativistic = "none"
         !! `model.relativistic`: "none" or "sfx2c1e"
      logical :: use_spherical = .true.
         !! Spherical vs Cartesian basis functions
      character(len=16) :: backend = "auto"
         !! Integral backend request; see `parse_backend_name`.
      integer :: device_rank = 0
         !! Node-local MPI rank, used to spread ranks across the GPUs on a
         !! node. Zero is correct for a serial run; a fragmented run must set
         !! the real value or every rank binds to device 0.

      !----- Shared configurations -----
      type(scf_config_t) :: scf
         !! Shared SCF settings, used by HF, DFT and MCSCF
      type(pcm_config_t) :: pcm
         !! Continuum solvation
      type(properties_config_t) :: properties
         !! Analyses to run once the wave function exists
      type(correlation_config_t) :: corr
         !! Shared correlation settings (used by MP2, CC, etc.)

      !----- Method-specific configurations -----
      type(xtb_config_t) :: xtb
         !! XTB settings (GFN1, GFN2)
      type(dft_config_t) :: dft
         !! DFT-specific settings (functional, grid, dispersion)
      type(mcscf_config_t) :: mcscf
         !! MCSCF/CASSCF settings
      type(cc_config_t) :: cc
         !! Coupled-cluster specific settings (CCSD, CCSD(T), etc.)
      type(f12_config_t) :: f12
         !! F12 explicitly correlated settings
      type(efp_config_t) :: efp
         !! MAKEFP settings: the response solve and the screening grid
      type(efmo_config_t) :: efmo
         !! EFMO settings: the dimer cutoff and the charge-transfer switch
      type(neo_config_t) :: neo
         !! Quantum nuclei, from `keywords.neo`
      type(excited_config_t) :: excited
         !! Linear-response excited states, from `keywords.excited_states`

   contains
      procedure :: reset => config_reset
      procedure :: log_settings => config_log_settings
   end type method_config_t

contains

   pure function xtb_has_solvation(this) result(has_solvation)
      !! Check if solvation is configured for XTB
      class(xtb_config_t), intent(in) :: this
      logical :: has_solvation
      has_solvation = len_trim(this%solvent) > 0 .or. this%dielectric > 0.0_dp
   end function xtb_has_solvation

   subroutine xtb_configure(this, use_cds, use_shift, dielectric, cpcm_nang, cpcm_rscale, solvent, solvation_model)
      !! Set the XTB solvation parameters, defaulting the model to "alpb" when
      !! a solvent or dielectric was given without one
      class(xtb_config_t), intent(inout) :: this
      logical, intent(in) :: use_cds             !! Include CDS non-polar terms
      logical, intent(in) :: use_shift           !! Include solution state shift
      real(dp), intent(in) :: dielectric         !! Direct dielectric constant (-1 = use solvent lookup)
      integer, intent(in) :: cpcm_nang           !! Angular grid points for CPCM
      real(dp), intent(in) :: cpcm_rscale        !! Radii scaling for CPCM
      character(len=*), intent(in), optional :: solvent          !! Solvent name
      character(len=*), intent(in), optional :: solvation_model  !! Solvation model name

      this%use_cds = use_cds
      this%use_shift = use_shift
      this%dielectric = dielectric
      this%cpcm_nang = cpcm_nang
      this%cpcm_rscale = cpcm_rscale

      if (present(solvent)) this%solvent = solvent
      if (present(solvation_model)) then
         this%solvation_model = solvation_model
      else if (len_trim(this%solvent) > 0 .or. dielectric > 0.0_dp) then
         this%solvation_model = "alpb"  ! Default solvation model
      end if
   end subroutine xtb_configure

   subroutine xtb_get_solvation_info(this, info_lines, n_lines)
      !! Describe the solvation setup for the log; `n_lines` is 0 for gas phase
      use pic_io, only: to_char
      class(xtb_config_t), intent(in) :: this
      character(len=128), intent(out) :: info_lines(4)  !! Up to 4 lines of info
      integer, intent(out) :: n_lines                    !! Number of lines populated

      n_lines = 0
      info_lines = ""

      if (.not. this%has_solvation()) return

      n_lines = 1
      if (trim(this%solvation_model) == "cpcm") then
         if (this%dielectric > 0.0_dp) then
            info_lines(1) = "XTB solvation enabled: cpcm with dielectric = "//to_char(this%dielectric)
         else
            info_lines(1) = "XTB solvation enabled: cpcm with "//trim(this%solvent)
         end if
         n_lines = 3
         info_lines(2) = "  CPCM grid points (nang): "//to_char(this%cpcm_nang)
         info_lines(3) = "  CPCM radii scale: "//to_char(this%cpcm_rscale)
      else
         info_lines(1) = "XTB solvation enabled: "//trim(this%solvation_model)//" with "//trim(this%solvent)
         if (this%use_cds) then
            n_lines = n_lines + 1
            info_lines(n_lines) = "  CDS (non-polar) terms: enabled"
         end if
         if (this%use_shift) then
            n_lines = n_lines + 1
            info_lines(n_lines) = "  Solution state shift: enabled"
         end if
      end if
   end subroutine xtb_get_solvation_info

   subroutine config_reset(this)
      !! Reset configuration values to defaults
      ! TODO(mqc): partial, despite the name. `ecp_set`, `backend`,
      ! `device_rank`, most of `scf` (cartesian, guess, level_shift,
      ! linear_dependence, unrestricted, allow_crap_scf, density_fitting,
      ! accelerator, convergence_metric, incremental_fock,
      ! gradient_convergence), `dft%grid_level` and its neighbours, `cc`'s
      ! `spin_adapted`, and the whole of `pcm`, `properties` and `efp` are
      ! never touched, so a reused `method_config_t` keeps them.
      class(method_config_t), intent(inout) :: this

      ! Common settings
      this%method_type = METHOD_TYPE_UNKNOWN
      this%verbose = .false.
      this%hessian_displacement = DEFAULT_DISPLACEMENT
      this%hessian_response_tol = DEFAULT_RESPONSE_TOL
      this%hessian_response_max_iter = DEFAULT_RESPONSE_MAX_ITER
      this%hessian_response_batch = DEFAULT_RESPONSE_BATCH
      this%hessian_method = HESSIAN_METHOD_ANALYTIC
      this%stability = .false.
      this%stability_tol = DEFAULT_STABILITY_TOL
      this%stability_max_iter = DEFAULT_STABILITY_MAX_ITER
      this%second_order = .false.
      this%soscf_start = DEFAULT_SOSCF_START
      this%gdm = .false.
      this%gdm_start = DEFAULT_GDM_START
      this%gdm_max_rotation = DEFAULT_GDM_MAX_ROTATION
      this%basis_set = "sto-3g"
      this%use_spherical = .true.

      ! XTB defaults
      this%xtb%accuracy = 0.01_dp
      this%xtb%electronic_temp = 300.0_dp
      this%xtb%solvent = ""
      this%xtb%solvation_model = ""
      this%xtb%use_cds = .true.
      this%xtb%use_shift = .true.
      this%xtb%dielectric = -1.0_dp
      this%xtb%cpcm_nang = 110
      this%xtb%cpcm_rscale = 1.0_dp

      ! SCF defaults (shared by HF and DFT)
      this%scf%max_iter = 100
      this%scf%energy_convergence = 1.0e-8_dp
      this%scf%density_convergence = 1.0e-6_dp
      this%scf%use_diis = .true.
      this%scf%diis_size = 8

      ! DFT-specific defaults
      this%dft%functional = "b3lyp"
      this%dft%grid_type = "medium"
      this%dft%radial_points = 75
      this%dft%angular_points = 302
      this%dft%use_density_fitting = .false.
      this%dft%aux_basis_set = ""
      this%scf%aux_basis_named = .false.
      this%dft%use_dispersion = .false.
      this%dft%dispersion_type = "d3bj"

      ! MCSCF defaults
      if (allocated(this%mcscf%ormas_subspaces)) deallocate (this%mcscf%ormas_subspaces)
      if (allocated(this%mcscf%ormas_min_electrons)) then
         deallocate (this%mcscf%ormas_min_electrons)
      end if
      if (allocated(this%mcscf%ormas_max_electrons)) then
         deallocate (this%mcscf%ormas_max_electrons)
      end if
      this%mcscf%ormas_lone_pair_holes = -1
      if (allocated(this%mcscf%ormas_lone_pairs)) deallocate (this%mcscf%ormas_lone_pairs)
      this%mcscf%ormas_atomic_partition = .false.
      this%mcscf%ormas_coupled_steps = .true.
      this%mcscf%full_valence = .false.
      this%mcscf%n_active_electrons = 0
      this%mcscf%n_active_orbitals = 0
      this%mcscf%n_inactive_orbitals = -1
      this%mcscf%optimize_orbitals = .true.
      this%mcscf%freeze_core = .false.
      this%mcscf%n_frozen_core = -1
      if (allocated(this%mcscf%checkpoint)) deallocate (this%mcscf%checkpoint)
      this%mcscf%n_states = 1
      if (allocated(this%mcscf%state_weights)) deallocate (this%mcscf%state_weights)
      if (allocated(this%mcscf%gradient_roots)) deallocate (this%mcscf%gradient_roots)
      if (allocated(this%mcscf%nac_pairs)) deallocate (this%mcscf%nac_pairs)
      if (allocated(this%mcscf%initial_orbitals)) deallocate (this%mcscf%initial_orbitals)
      this%mcscf%interstate_pair = 0
      this%mcscf%keep_orbitals = .false.
      this%mcscf%initial_space = 0
      this%mcscf%max_macro_iter = 100
      this%mcscf%max_micro_iter = 50
      this%mcscf%orbital_convergence = 1.0e-6_dp
      this%mcscf%orbital_convergence_set = .false.
      this%mcscf%ci_convergence = 1.0e-8_dp
      this%mcscf%use_pt2 = .false.
      this%mcscf%pt2_type = "nevpt2"
      this%mcscf%ipea_shift = 0.25_dp
      this%mcscf%imaginary_shift = 0.0_dp

      ! Correlation defaults (shared by MP2, CC, etc.)
      this%corr%energy_convergence = 1.0e-8_dp
      this%corr%n_frozen_core = -1
      this%corr%freeze_core = .true.
      this%corr%use_df = .true.
      this%corr%local = local_correlation_t()
      this%corr%aux_basis_set = ""
      this%corr%use_scs = .false.
      this%corr%scs_ss = 1.0_dp/3.0_dp
      this%corr%scs_os = 1.2_dp

      ! Coupled-cluster defaults
      this%cc%max_iter = 100
      this%cc%amplitude_convergence = 1.0e-8_dp
      this%cc%include_triples = .false.
      this%cc%perturbative_triples = .true.
      this%cc%use_diis = .true.
      this%cc%diis_size = 8

      ! Excited-state defaults
      this%excited%enabled = .false.
      this%excited%n_states = 0
      this%excited%method = "rpa"
      this%excited%spin = "singlet"
      this%excited%spin_set = .false.
      this%excited%spin_orbit = "none"
      this%excited%tolerance = DEFAULT_EXCITED_TOL
      this%excited%max_iter = DEFAULT_EXCITED_MAX_ITER
      this%excited%max_subspace = 0
      this%excited%batch = DEFAULT_EXCITED_BATCH

      ! F12 defaults
      this%f12%geminal_exponent = 1.0_dp
      this%f12%cabs_basis = ""
      this%f12%cc_variant = "(2)"
   end subroutine config_reset

   subroutine config_log_settings(this)
      !! Log method-specific settings, so the driver need not know the details
      use mqc_method_types, only: METHOD_TYPE_GFN1, METHOD_TYPE_GFN2, METHOD_TYPE_HF, &
                                  METHOD_TYPE_DFT, METHOD_TYPE_MCSCF, method_type_to_string
      use pic_logger, only: logger => global_logger
      class(method_config_t), intent(in) :: this

      character(len=128) :: info_lines(4)
      integer :: n_lines, i

      select case (this%method_type)
      case (METHOD_TYPE_GFN1, METHOD_TYPE_GFN2)
         ! Semi-empirical: no basis to report, but solvation matters
         call this%xtb%get_solvation_info(info_lines, n_lines)
         do i = 1, n_lines
            call logger%info(trim(info_lines(i)))
         end do

      case (METHOD_TYPE_HF, METHOD_TYPE_DFT, METHOD_TYPE_MCSCF)
         ! Which basis a run actually used is the first thing anyone needs when
         ! comparing two energies, so report it rather than leaving it implicit.
         call logger%info("Method settings:")
         call logger%info("  Method:          "//trim(method_type_to_string(this%method_type)))
         if (this%method_type == METHOD_TYPE_DFT) then
            call logger%info("  Functional:      "//trim(this%dft%functional))
         end if
         call logger%info("  Basis set:       "//trim(this%basis_set))
         ! Only when it is actually fitting something: the aux basis has a
         ! non-empty default, so printing it unconditionally reads as "this is
         ! density-fitted" on a run that is not.
         if (this%scf%density_fitting) then
            call logger%info("  Density fitting: "//trim(this%scf%aux_basis_set))
         end if
         ! The angular form is deliberately not reported here. `use_spherical`
         ! is the flag cuEST builds its AO shells with, not a statement about
         ! the basis: the basis file decides through its `function_type`
         ! entries, and 6-31G* is Cartesian whatever this says. The SCF prints
         ! the form it actually used, with the function count that
         ! distinguishes the two.
         if (this%method_type == METHOD_TYPE_DFT) then
            block
               character(len=80) :: grid_line
               ! The level unless a deck overrode it with explicit counts,
               ! because the level is what the CPU path actually uses. The
               ! counts appear only when they are the thing in force.
               if (this%dft%radial_points > 0 .and. this%dft%angular_points > 0 &
                   .and. this%dft%grid_level < 0) then
                  write (grid_line, "(a,i0,a,i0)") "  XC grid:         ", &
                     this%dft%radial_points, " radial x ", this%dft%angular_points
               else
                  write (grid_line, "(a,i0)") "  XC grid:         level ", &
                     this%dft%grid_level
               end if
               call logger%info(trim(grid_line))
            end block
         end if

         ! Only when roots were actually asked for. The block has defaults
         ! whatever a deck says, so printing them unconditionally would read
         ! as "this run computes excited states" on every SCF.
         if (this%excited%enabled) then
            block
               character(len=96) :: excited_line

               write (excited_line, "(a,i0,a,a,a,a)") "  Excited states:  ", &
                  this%excited%n_states, " ", trim(this%excited%spin), " root(s), ", &
                  trim(this%excited%method)
               call logger%info(trim(excited_line))
            end block
         end if

      case default
         return
      end select

   end subroutine config_log_settings

end module mqc_method_config
