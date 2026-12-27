!! Adapter module to convert mqc_config_t to internal driver structures
module mqc_config_adapter
   !! Converts a parsed input deck into the structures the driver and the
   !! methods read: `driver_config_t` and `system_geometry_t`.
   use pic_types, only: dp, int32
   use mqc_config_types, only: mqc_config_t, bond_t
   use mqc_physical_constants, only: ANGSTROM_TO_BOHR
   use mqc_physical_fragment, only: system_geometry_t, to_bohr
   use mqc_elements, only: element_symbol_to_number
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_string_utils, only: int_to_text
   use mqc_calc_types, only: CALC_TYPE_ENERGY, CALC_TYPE_GRADIENT, CALC_TYPE_HESSIAN, CALC_TYPE_OPTIMIZE, &
                             CALC_TYPE_DYNAMICS, CALC_TYPE_MAKEFP, &
                             CALC_TYPE_INTERACTION_ENERGY, CALC_TYPE_COMPOSITE, &
                             calc_type_to_string
   use mqc_composite_types, only: composite_settings_t
   use mqc_calculation_keywords, only: hessian_keywords_t, aimd_keywords_t, scf_keywords_t, &
                                       MD_THERMOSTAT_NONE, MD_THERMOSTAT_UNKNOWN, &
                                       MD_THERMOSTAT_NOSE_HOOVER, MD_THERMOSTAT_NAMES, &
                                       md_thermostat_from_string, &
                                       MD_BAROSTAT_NONE, MD_BAROSTAT_UNKNOWN, &
                                       MD_BAROSTAT_MTTK, MD_BAROSTAT_NAMES, &
                                       md_barostat_from_string
   use mqc_optimizer_types, only: optimizer_settings_t, &
                                  coordinates_from_string, algorithm_from_string, &
                                  hessian_update_from_string, target_from_string, &
                                  OPT_COORDS_UNKNOWN, OPT_ALGO_UNKNOWN, &
                                  OPT_HESSIAN_UPDATE_ENGINE, OPT_TARGET_MINIMUM, &
                                  OPT_TARGET_SADDLE, OPT_COORDS_CARTESIAN, &
                                  algorithm_to_string, algorithm_finds_saddle, &
                                  neb_ends_from_string, NEB_ENDS_FROZEN, &
                                  saddle_method_from_string, SADDLE_METHOD_PRFO, &
                                  MIN_NEB_IMAGES, OPT_TARGET_CONICAL, &
                                  algorithm_finds_conical, conical_method_from_string, &
                                  target_to_string, &
                                  CONICAL_METHOD_UNKNOWN, CONICAL_METHOD_PENALTY, &
                                  CONICAL_METHOD_LAGRANGE_NEWTON
   use mqc_method_config, only: method_config_t
   use mqc_method_types, only: METHOD_TYPE_CCSD_T, METHOD_TYPE_GFN1, &
                               METHOD_TYPE_GFN2, METHOD_TYPE_EFP2, METHOD_TYPE_MP2, METHOD_TYPE_MP2_F12, &
                               METHOD_TYPE_CCSD, METHOD_TYPE_MCSCF, &
                               METHOD_TYPE_CCSD_F12, METHOD_TYPE_CCSD_T_F12, method_type_to_string
   use mqc_xc_spec, only: DOUBLE_HYBRID_NAMES
   use mqc_dispersion_apply, only: dispersion_kind_available, dispersion_kind_option
   use pic_logger, only: logger => global_logger
   use pic_ascii, only: to_upper
   implicit none
   private

   public :: driver_config_t  !! Minimal config for driver
   public :: config_to_driver, config_to_system_geometry
   public :: get_logger_level  !! Convert log level string to integer
   public :: functional_ignored_warning  !! Text of the warning for a functional an MP2 or coupled cluster deck drops
   public :: check_fragment_overlap  !! Check for overlapping fragments (for testing)
   public :: check_counterpoise_support  !! Refuse a counterpoise this expansion cannot honour
   public :: check_pieda_support  !! Refuse a PIEDA request this expansion or driver cannot honour
   public :: check_interaction_energy_support, check_local_correlation_support
   public :: check_efp_support
   public :: check_periodic_support
      !! Refuse a periodic cell where nothing would honour it
   public :: check_property_support
   public :: check_raman_support
      !! Refuse an interaction-energy run the reduced expansion cannot honour
   public :: check_bond_order_support
      !! Refuse bond orders where the fragmentation does not assemble them
   public :: check_adaptation_split_support
      !! Refuse the resolution of the energy of formation in a fragmented run
   public :: check_bonding_analysis_support
      !! Refuse a bonding analysis request the run would drop or get wrong

   type :: driver_config_t
      !! Runtime configuration for the driver (internal use only)
      ! Core calculation settings
      integer(int32) :: calc_type = CALC_TYPE_ENERGY   !! Calculation type constant

      ! Method configuration (includes XTB solvation, DFT settings, etc.)
      type(method_config_t) :: method_config  !! Complete method configuration
      character(len=:), allocatable :: checkpoint_file  !! Append/resume path, empty for neither

      ! Fragmentation settings
      integer :: nlevel = 0         !! Fragmentation level (0 = unfragmented)
      logical :: nlevel_set = .false.
         !! Whether the deck wrote `keywords.fragmentation.level`. EFMO's own
         !! default level is two and this is how it tells that apart from a deck
         !! that asked for one.
      logical :: allow_overlapping_fragments = .false.  !! Enable GMBE for overlapping fragments
      character(len=16) :: expansion_kind = "mbe"  !! "mbe", "fmo" or "ee-mbe"
      character(len=16) :: embedding = ""
         !! What field the fragments sit in: "exact" for the neighbours' own
         !! densities, "ptc" for atomic point charges, "none" for no field at
         !! all. Empty means the deck said nothing and the method picks: an
         !! exact field for `fmo`, point charges for `ee-mbe`. It overrides the
         !! field only -- which expansion is summed still follows `method`.
      character(len=16) :: bond_breaking = "none"
         !! How a cut covalent bond is represented; "none" refuses one
      character(len=8) :: afo_localization = "er"
         !! How a cut bond's model system is localized; "er" or "boys"
      integer, allocatable :: detached_atoms(:)
         !! Detached ends of cut bonds, **1-based** here, converted from the
         !! deck's 0-based list
      real(dp) :: cap_scale = 1.0_dp
         !! Where a cap sits along the bond it closes
      character(len=16) :: counterpoise = "none"   !! "none", "vmfc" or "ssfc"
      integer :: reference_fragment = 0
         !! The fragment a `driver: "InteractionEnergy"` run reports the
         !! interactions of, as a monomer number -- 1-based, the way a term list
         !! names monomers, where the deck's own index is 0-based. 0 means none
         !! was given; -1 means one was given that no fragment can have.
      character(len=16) :: fmo_far_field = "mulliken"  !! mulliken, chelpg or ignore
      real(dp) :: fmo_resppc = 2.0_dp    !! Point-charge cutoff; negative disables it
      real(dp) :: fmo_resdim = -1.0_dp   !! Separated-dimer cutoff; negative is "not given"
      integer :: fmo_max_outer = 50
      real(dp) :: fmo_tolerance = 1.0e-7_dp
      integer :: fmo_scf_max_iter = 100         !! Inner per-fragment SCF iteration cap
      real(dp) :: fmo_scf_energy_tol = 1.0e-9_dp   !! Inner SCF energy convergence
      real(dp) :: fmo_scf_density_tol = 1.0e-7_dp  !! Inner SCF density convergence
      logical :: fmo_pieda = .false.     !! Decompose each FMO2 pair (GAMESS's IPIEDA=1)
      character(len=16) :: fmo_pieda_hl = "gamess"  !! "gamess" or "projected"
      character(len=16) :: fmo_pieda_dispersion = "none"  !! "none", "d4" or "d3bj"
      integer :: max_intersection_level = 999  !! Maximum k-way intersection depth for GMBE (default: no limit)
      real(dp), allocatable :: fragment_cutoffs(:)  !! Distance cutoffs for n-mer screening (Angstrom)
      integer :: global_groups = 0
      integer :: nodes_per_group = 0

      ! Calculation-specific keywords (structured)
      type(hessian_keywords_t) :: hessian  !! Hessian calculation keywords
      type(aimd_keywords_t) :: aimd        !! AIMD calculation keywords
      type(optimizer_settings_t) :: optimization  !! Geometry optimization keywords
      type(composite_settings_t) :: composite  !! The recipe of a composite energy
      ! TODO(mqc): `scf` is written by `config_to_driver` and read nowhere in
      ! the tree; every backend takes its SCF settings from
      ! `method_config%scf`. Two structures named scf, one of them wired up.
      type(scf_keywords_t) :: scf          !! SCF calculation keywords

      character(len=256), allocatable :: fragment_potentials(:)
         !! The effective fragment potential describing each fragment, in
         !! fragment order and empty where a fragment carries none. Fixed-length
         !! because this is a flat array of paths and a deferred-length one
         !! cannot be.

      ! Output control
      logical :: skip_json_output = .false.  !! Skip JSON output for large calculations
      logical :: unchecked_input = .false.   !! Validation warns instead of refusing
      character(len=16) :: fragment_breakdown = "csv"  !! Per-fragment table: csv, json or none
   end type driver_config_t

contains

   subroutine config_to_driver(mqc_config, driver_config, molecule_index, node_rank, &
                               n_fragments, error)
      !! Convert mqc_config_t to minimal driver_config_t
      !! Extracts only the fields needed by the driver
      !! If molecule_index is provided, uses that molecule's fragment count
      type(mqc_config_t), intent(in) :: mqc_config
      type(driver_config_t), intent(out) :: driver_config
      integer, intent(in), optional :: molecule_index  !! Which molecule to use (for multi-molecule mode)
      integer, intent(in), optional :: node_rank  !! Node-local MPI rank, for GPU binding
      type(error_t), intent(inout), optional :: error
         !! Refuses a setting spelled in a way this program does not know.
         !! Optional, so the callers which cannot fail are unchanged; an
         !! unrecognised spelling then reaches `run_geometry_optimization`,
         !! which refuses it there.
      integer, intent(in), optional :: n_fragments
         !! How many fragments the system actually has, when the config does
         !! not say. A settings-only document carries no molecules, so its own
         !! `nfrag` is 0, and the rule below would read that as "unfragmented"
         !! and compute the whole system as one piece -- which converges and
         !! looks right. Pass the count from wherever the geometry came from.

      integer :: nfrag_to_use

      ! Build method configuration
      driver_config%method_config%method_type = mqc_config%method
      ! **True, and not derived from the log level.** This flag answers *whose*
      ! calculation this is, not how much of it to print: an unfragmented run
      ! IS the calculation the user asked for, so its method may speak. How
      ! much it says is the level's business -- the iteration table emits at
      ! `info`, the energy components at `large_info`.
      !
      ! It was pinned `.false.` here, deferring to the fragment scheduler, which
      ! meant an unfragmented run reached no scheduler and every method's output
      ! was unreachable at every level. `E(CASSCF)` and `E(CASCI)` were
      ! invisible for that reason, and so was the SCF iteration table.
      !
      ! Inner SCFs that this run owns -- an atomic guess, a basis-ladder rung, a
      ! Fukui ion -- pass `.false.` themselves at their own call sites, which is
      ! the only thing a flag can express and a level cannot.
      driver_config%method_config%verbose = .true.

      ! Node-local rank, so several ranks on one node land on distinct GPUs.
      if (present(node_rank)) driver_config%method_config%device_rank = node_rank

      ! Basis sets. Ignored by the semi-empirical methods, required by HF/DFT.
      ! The auxiliary set is not optional for the cuEST backend: J and K are
      ! always density-fitted there, so leaving it unset would fail at run time
      ! rather than silently fall back.
      if (allocated(mqc_config%basis)) then
         driver_config%method_config%basis_set = mqc_config%basis
      end if
      driver_config%method_config%scf%cartesian = mqc_config%cartesian
      if (allocated(mqc_config%ecp)) then
         driver_config%method_config%ecp_set = mqc_config%ecp
      end if
      if (allocated(mqc_config%relativistic)) then
         driver_config%method_config%relativistic = mqc_config%relativistic
      end if
      if (allocated(mqc_config%aux_basis)) then
         driver_config%method_config%scf%aux_basis_set = mqc_config%aux_basis
         driver_config%method_config%scf%aux_basis_named = .true.
      end if
      if (allocated(mqc_config%functional)) then
         driver_config%method_config%dft%functional = mqc_config%functional
      end if

      ! Configure XTB solvation settings
      call driver_config%method_config%xtb%configure( &
         use_cds=mqc_config%use_cds, &
         use_shift=mqc_config%use_shift, &
         dielectric=mqc_config%dielectric, &
         cpcm_nang=mqc_config%cpcm_nang, &
         cpcm_rscale=mqc_config%cpcm_rscale, &
         solvent=mqc_config%solvent, &
         solvation_model=mqc_config%solvation_model)

      ! Copy calc_type
      driver_config%calc_type = mqc_config%calc_type

      ! Determine fragment count
      if (present(n_fragments)) then
         nfrag_to_use = n_fragments
      else if (present(molecule_index)) then
         ! Multi-molecule mode: use specific molecule's fragment count
         if (molecule_index < 1 .or. molecule_index > mqc_config%nmol) then
            nfrag_to_use = 0
         else
            nfrag_to_use = mqc_config%molecules(molecule_index)%nfrag
         end if
      else
         ! Single molecule mode (backward compatible)
         nfrag_to_use = mqc_config%nfrag
      end if

      ! Carry each fragment's potential through, in fragment order. Blank where a
      ! fragment has none, which is a quantum fragment rather than a missing entry.
      call copy_fragment_potentials(mqc_config, driver_config, molecule_index)

      ! Set fragmentation level
      ! For unfragmented calculations (nfrag=0), nlevel must be 0
      if (nfrag_to_use == 0) then
         driver_config%nlevel = 0
      else
         driver_config%nlevel = mqc_config%frag_level
      end if
      driver_config%nlevel_set = mqc_config%frag_level_set

      ! **`keywords.fragmentation.method` decides the expansion.** It used to be
      ! required, validated for presence and then never read -- the choice came
      ! from `expansion` and `allow_overlapping_fragments` instead, so every
      ! deck in the tree said "MBE" including the ones running FMO, and
      ! `method: "wibble"` was accepted just as happily.
      !
      ! The two older keys still work and now have to AGREE. Refusing a
      ! contradiction rather than picking a winner: a deck that says both is a
      ! deck someone half-migrated, and whichever lost would lose silently.
      ! `error` is optional here, so the resolver takes it optionally too and
      ! the refusal is only raised for a caller that asked to hear about it.
      ! Passing it unconditionally referenced an absent dummy and segfaulted a
      ! test that had nothing to do with fragmentation.
      call resolve_fragmentation_method(mqc_config, driver_config, error)
      if (present(error)) then
         if (error%has_error()) return
      end if
      if (allocated(mqc_config%counterpoise)) then
         driver_config%counterpoise = mqc_config%counterpoise
      end if
      if (allocated(mqc_config%embedding)) then
         driver_config%embedding = mqc_config%embedding
      end if
      if (allocated(mqc_config%bond_breaking)) then
         driver_config%bond_breaking = mqc_config%bond_breaking
      end if
      driver_config%afo_localization = mqc_config%afo_localization
      if (allocated(mqc_config%detached_atoms)) then
         driver_config%detached_atoms = mqc_config%detached_atoms + 1
      end if
      driver_config%cap_scale = mqc_config%cap_scale
      ! `expansion_kind` is NOT copied from the deck here any more --
      ! `resolve_fragmentation_method` above derives it from `method` and has
      ! already refused a deck whose `expansion` disagrees. Copying it again
      ! would put the deprecated key back in charge.
      if (allocated(mqc_config%fmo_far_field)) then
         driver_config%fmo_far_field = mqc_config%fmo_far_field
      end if
      driver_config%fmo_resppc = mqc_config%fmo_resppc
      driver_config%fmo_resdim = mqc_config%fmo_resdim
      driver_config%fmo_max_outer = mqc_config%fmo_max_outer
      driver_config%fmo_tolerance = mqc_config%fmo_tolerance
      driver_config%fmo_scf_max_iter = mqc_config%fmo_scf_max_iter
      driver_config%fmo_scf_energy_tol = mqc_config%fmo_scf_energy_tol
      driver_config%fmo_scf_density_tol = mqc_config%fmo_scf_density_tol
      driver_config%fmo_pieda = mqc_config%fmo_pieda
      if (allocated(mqc_config%fmo_pieda_hl)) then
         driver_config%fmo_pieda_hl = mqc_config%fmo_pieda_hl
      end if
      driver_config%fmo_pieda_dispersion = mqc_config%fmo_pieda_dispersion

      ! Set GMBE maximum intersection level
      driver_config%max_intersection_level = mqc_config%max_intersection_level

      ! Copy fragment distance cutoffs if present
      if (allocated(mqc_config%fragment_cutoffs)) then
         allocate (driver_config%fragment_cutoffs(size(mqc_config%fragment_cutoffs)))
         driver_config%fragment_cutoffs = mqc_config%fragment_cutoffs
      end if

      driver_config%global_groups = mqc_config%global_groups
      driver_config%nodes_per_group = mqc_config%nodes_per_group

      ! Set calculation-specific keywords
      driver_config%hessian%displacement = mqc_config%hessian_displacement
      ! ...and to the method, which is what actually runs the displacements.
      driver_config%method_config%hessian_displacement = mqc_config%hessian_displacement
      driver_config%method_config%hessian_response_tol = mqc_config%hessian_response_tol
      driver_config%method_config%hessian_response_max_iter = &
         mqc_config%hessian_response_max_iter
      driver_config%method_config%hessian_response_batch = mqc_config%hessian_response_batch
      driver_config%method_config%hessian_method = mqc_config%hessian_method
      driver_config%method_config%stability = mqc_config%scf_stability
      driver_config%method_config%stability_tol = mqc_config%scf_stability_tolerance
      driver_config%method_config%stability_max_iter = mqc_config%scf_stability_maxiter
      driver_config%method_config%second_order = mqc_config%scf_second_order
      driver_config%method_config%soscf_start = mqc_config%scf_soscf_start
      driver_config%method_config%gdm = mqc_config%scf_gdm
      driver_config%method_config%gdm_start = mqc_config%scf_gdm_start
      driver_config%method_config%gdm_max_rotation = mqc_config%scf_gdm_max_rotation
      driver_config%hessian%temperature = mqc_config%hessian_temperature
      driver_config%hessian%pressure = mqc_config%hessian_pressure

      ! Linear-response excited states. `enabled` is derived here and nowhere
      ! else: a root count and a switch that could disagree would be two ways
      ! to ask the same question, and the deck has only one.
      driver_config%method_config%excited%n_states = mqc_config%excited_n_states
      driver_config%method_config%excited%enabled = mqc_config%excited_n_states > 0
      driver_config%method_config%excited%method = mqc_config%excited_method
      driver_config%method_config%excited%spin = mqc_config%excited_spin
      driver_config%method_config%excited%spin_set = mqc_config%excited_spin_set
      driver_config%method_config%excited%spin_orbit = mqc_config%excited_spin_orbit
      driver_config%method_config%excited%tolerance = mqc_config%excited_tolerance
      driver_config%method_config%excited%max_iter = mqc_config%excited_max_iter
      driver_config%method_config%excited%max_subspace = mqc_config%excited_max_subspace
      driver_config%method_config%excited%batch = mqc_config%excited_batch
      driver_config%aimd%dt = mqc_config%aimd_dt
      driver_config%aimd%nsteps = mqc_config%aimd_nsteps
      driver_config%aimd%initial_temperature = mqc_config%aimd_initial_temperature
      driver_config%aimd%output_frequency = mqc_config%aimd_output_frequency
      driver_config%aimd%seed = mqc_config%aimd_seed
      driver_config%aimd%restart_frequency = mqc_config%aimd_restart_frequency
      driver_config%aimd%freeze_terms = mqc_config%aimd_freeze_terms
      driver_config%aimd%refresh_terms = mqc_config%aimd_refresh_terms
      if (allocated(mqc_config%aimd_restart)) then
         driver_config%aimd%restart = mqc_config%aimd_restart
      end if
      call set_barostat(mqc_config, driver_config, error)
      call set_thermostat(mqc_config, driver_config, error)
      call set_confinement(mqc_config, driver_config, error)
      driver_config%optimization%max_steps = mqc_config%opt_max_steps
      driver_config%optimization%gradient_tolerance = mqc_config%opt_gradient_tolerance
      driver_config%optimization%energy_tolerance = mqc_config%opt_energy_tolerance
      driver_config%optimization%max_step = mqc_config%opt_max_step
      driver_config%optimization%lbfgs_memory = mqc_config%opt_lbfgs_memory
      driver_config%optimization%print_level = mqc_config%opt_print_level
      driver_config%optimization%trajectory = mqc_config%opt_trajectory
      driver_config%optimization%freeze_terms = mqc_config%opt_freeze_terms
      driver_config%optimization%hess_end = mqc_config%opt_hess_end
      driver_config%optimization%timestep = mqc_config%opt_timestep
      driver_config%optimization%friction = mqc_config%opt_friction
      driver_config%optimization%friction_factor = mqc_config%opt_friction_factor
      driver_config%optimization%friction_rising = mqc_config%opt_friction_rising
      if (allocated(mqc_config%opt_frozen_atoms)) then
         driver_config%optimization%frozen_atoms = mqc_config%opt_frozen_atoms
      end if
      call set_optimization_constraints(mqc_config, driver_config)
      call set_optimization_vocabulary(mqc_config, driver_config, error)
      call set_conical_intersection(mqc_config, driver_config, error)

      driver_config%scf%max_iterations = mqc_config%scf_maxiter
      driver_config%scf%convergence_threshold = mqc_config%scf_tolerance
      ! And again into the method's own SCF settings, which is the copy every
      ! backend actually reads -- `configure_hf` and the xTB calculator both
      ! take max_iter and the tolerances from `method_config%scf`.
      driver_config%method_config%scf%max_iter = mqc_config%scf_maxiter
      driver_config%method_config%scf%max_iter_set = mqc_config%scf_maxiter_set
      driver_config%method_config%scf%energy_convergence = mqc_config%scf_tolerance
      driver_config%method_config%scf%density_convergence = mqc_config%scf_density_tolerance
      driver_config%method_config%scf%gradient_convergence = mqc_config%scf_gradient_tolerance
      driver_config%method_config%scf%level_shift = mqc_config%scf_level_shift
      driver_config%method_config%scf%use_diis = mqc_config%scf_use_diis
      driver_config%method_config%scf%diis_size = mqc_config%scf_diis_size
      driver_config%method_config%scf%incremental_fock = mqc_config%scf_incremental_fock
      if (allocated(mqc_config%scf_accelerator)) then
         driver_config%method_config%scf%accelerator = mqc_config%scf_accelerator
      end if
      if (allocated(mqc_config%scf_convergence_metric)) then
         driver_config%method_config%scf%convergence_metric = &
            mqc_config%scf_convergence_metric
      end if
      driver_config%method_config%scf%linear_dependence = mqc_config%scf_linear_dependence
      ! Carry across whether the deck actually named them, not just what they
      ! came out as: MAKEFP, whose own default is stricter, cannot otherwise
      ! tell "the user wants 1e-6" from "nobody said anything".
      driver_config%method_config%scf%energy_convergence_set = mqc_config%scf_tolerance_set
      driver_config%method_config%scf%density_convergence_set = &
         mqc_config%scf_density_tolerance_set
      ! The MAKEFP group. No presence flags here: these have one default each,
      ! named once in `mqc_calculation_defaults` and read by both the deck and
      ! the solver, so a silent deck carries the solver's own number back to it.
      driver_config%method_config%efp%dynamic_tolerance = mqc_config%efp_dynamic_tolerance
      driver_config%method_config%efp%dynamic_maxiter = mqc_config%efp_dynamic_maxiter
      driver_config%method_config%efp%allow_crap_response = mqc_config%efp_allow_crap_response
      driver_config%method_config%efp%response_batch = mqc_config%efp_response_batch
      driver_config%method_config%efp%response = mqc_config%efp_response
      driver_config%method_config%efp%vdw_scale = mqc_config%efp_vdw_scale
      driver_config%method_config%efp%quadrupole_blocks = mqc_config%efp_quadrupole_blocks
      ! EFMO. `rcut` comes from `keywords.fragmentation` and the switch from
      ! `keywords.efmo`; both land in one object here so the backend reads one
      ! place.
      driver_config%method_config%efmo%rcut = mqc_config%efmo_rcut
      driver_config%method_config%efmo%charge_transfer = mqc_config%efmo_charge_transfer
      driver_config%method_config%efmo%induction_damping = mqc_config%efmo_induction_damping
      ! Quantum nuclei. The two lists are exclusive and one of them is absent.
      driver_config%method_config%neo%active = mqc_config%neo_active
      driver_config%method_config%neo%nuclear_basis = mqc_config%neo_nuclear_basis
      driver_config%method_config%neo%epc = mqc_config%neo_epc
      if (allocated(mqc_config%neo_quantum_indices)) then
         driver_config%method_config%neo%quantum_indices = mqc_config%neo_quantum_indices
      end if
      if (allocated(mqc_config%neo_quantum_symbols)) then
         driver_config%method_config%neo%quantum_symbols = mqc_config%neo_quantum_symbols
      end if
      if (allocated(mqc_config%checkpoint_file)) then
         driver_config%checkpoint_file = mqc_config%checkpoint_file
      end if
      driver_config%method_config%scf%allow_crap_scf = mqc_config%allow_crap_scf
      driver_config%method_config%scf%unrestricted = mqc_config%unrestricted
      driver_config%method_config%scf%restricted_open = mqc_config%restricted_open
      driver_config%method_config%scf%density_fitting = mqc_config%scf_density_fitting
      driver_config%method_config%scf%cosx = mqc_config%scf_cosx
      driver_config%method_config%scf%cosx_grid = mqc_config%scf_cosx_grid
      driver_config%method_config%scf%cosx_final_grid = mqc_config%scf_cosx_final_grid
      driver_config%method_config%corr%freeze_core = mqc_config%corr_freeze_core
      driver_config%method_config%corr%n_frozen_core = mqc_config%corr_n_frozen_core
      driver_config%method_config%corr%use_df = mqc_config%corr_density_fitting
      driver_config%method_config%corr%use_scs = mqc_config%corr_scs
      driver_config%method_config%corr%scs_ss = mqc_config%corr_scs_ss
      driver_config%method_config%corr%scs_os = mqc_config%corr_scs_os
      driver_config%method_config%corr%local = mqc_config%corr_local
      if (allocated(mqc_config%corr_aux_basis)) then
         driver_config%method_config%corr%aux_basis_set = mqc_config%corr_aux_basis
      end if
      if (allocated(mqc_config%corr_cabs_basis)) then
         driver_config%method_config%f12%cabs_basis = mqc_config%corr_cabs_basis
      end if
      driver_config%method_config%f12%geminal_exponent = mqc_config%corr_f12_exponent
      driver_config%method_config%f12%cc_variant = mqc_config%cc_f12_variant
      driver_config%method_config%dft%grid_level = mqc_config%dft_grid_level
      driver_config%method_config%dft%nlc_grid_level = &
         mqc_config%dft_nlc_grid_level
      driver_config%method_config%dft%screening_tolerance = &
         mqc_config%dft_screening_tolerance
      driver_config%method_config%dft%small_rho_cutoff = &
         mqc_config%dft_small_rho_cutoff
      driver_config%method_config%dft%block_size = mqc_config%dft_block_size
      ! `keywords.dft.dispersion`. Both halves travel, because "off" and "off
      ! but it would have been d3bj" are the same calculation and the method
      ! layer should not have to reconstruct which was meant.
      driver_config%method_config%dft%use_dispersion = mqc_config%dft_dispersion
      driver_config%method_config%dft%dispersion_type = mqc_config%dft_dispersion_type
      driver_config%method_config%backend = mqc_config%backend
      if (allocated(mqc_config%charges_scheme)) then
         driver_config%method_config%properties%charges_scheme = &
            mqc_config%charges_scheme
      end if
      driver_config%method_config%properties%raman = mqc_config%raman
      driver_config%method_config%properties%raman_method = mqc_config%raman_method
      driver_config%method_config%properties%nmr_shielding = mqc_config%nmr_shielding
      if (allocated(mqc_config%nmr_probes)) then
         ! In the unit the deck writes its geometry in, like the geometry.
         driver_config%method_config%properties%nmr_probes = mqc_config%nmr_probes
         if (.not. deck_in_bohr(mqc_config)) then
            driver_config%method_config%properties%nmr_probes = to_bohr(mqc_config%nmr_probes)
         end if
      end if
      driver_config%method_config%properties%spin_spin_coupling = &
         mqc_config%spin_spin_coupling
      driver_config%method_config%properties%spin_spin_terms = mqc_config%spin_spin_terms
      driver_config%method_config%properties%spin_spin_terms_named = &
         mqc_config%spin_spin_terms_named
      driver_config%method_config%properties%polarizability = mqc_config%polarizability
      driver_config%method_config%properties%electric_field_gradient = &
         mqc_config%electric_field_gradient
      if (allocated(mqc_config%bond_order_scheme)) then
         driver_config%method_config%properties%bond_order_scheme = &
            mqc_config%bond_order_scheme
      end if
      driver_config%method_config%properties%natural_orbitals = mqc_config%natural_orbitals
      driver_config%method_config%properties%intrinsic_orbitals = &
         mqc_config%intrinsic_orbitals
      driver_config%method_config%properties%intrinsic_exponent = &
         mqc_config%intrinsic_exponent
      driver_config%method_config%properties%density = mqc_config%properties_density
      if (allocated(mqc_config%bonding_analysis)) then
         driver_config%method_config%properties%bonding_analysis = &
            mqc_config%bonding_analysis
      end if
      driver_config%method_config%properties%bonding_threshold = &
         mqc_config%bonding_threshold
      driver_config%method_config%properties%bonding_energy = &
         mqc_config%bonding_energy
      if (allocated(mqc_config%fukui_population)) then
         driver_config%method_config%properties%fukui_population = &
            mqc_config%fukui_population
      end if
      if (allocated(mqc_config%fukui_guess)) then
         driver_config%method_config%properties%fukui_guess = mqc_config%fukui_guess
      end if
      ! One assignment, and no test: the reader already resolved this against
      ! `keywords.scf`, so every field holds the value the ions should use.
      driver_config%method_config%properties%fukui_scf = mqc_config%fukui_scf
      driver_config%method_config%properties%bonding_no_sharing = &
         mqc_config%bonding_no_sharing
      driver_config%method_config%properties%bonding_adaptation_split = &
         mqc_config%bonding_adaptation_split
      driver_config%method_config%properties%bonding_restrict_localization = &
         mqc_config%bonding_restrict_localization
      driver_config%method_config%properties%bonding_max_sweeps = &
         mqc_config%bonding_max_sweeps
      driver_config%method_config%properties%bonding_cube = mqc_config%bonding_cube
      driver_config%method_config%properties%bonding_molden = mqc_config%bonding_molden
      if (allocated(mqc_config%bonding_no_sharing_ci)) then
         driver_config%method_config%properties%bonding_no_sharing_ci = &
            mqc_config%bonding_no_sharing_ci
      end if
      if (allocated(mqc_config%bonding_free_atom)) then
         driver_config%method_config%properties%bonding_free_atom = &
            mqc_config%bonding_free_atom
      end if
      if (allocated(mqc_config%bonding_atom_charges)) then
         driver_config%method_config%properties%bonding_atom_charges = &
            mqc_config%bonding_atom_charges
      end if
      if (allocated(mqc_config%bonding_minimal_basis)) then
         driver_config%method_config%properties%bonding_minimal_basis = &
            mqc_config%bonding_minimal_basis
      end if

      driver_config%method_config%pcm%enabled = mqc_config%pcm_enabled
      driver_config%method_config%pcm%method = mqc_config%pcm_method
      driver_config%method_config%pcm%correlation = mqc_config%pcm_correlation
      driver_config%method_config%pcm%dielectric = mqc_config%pcm_dielectric
      driver_config%method_config%pcm%angular_points = mqc_config%pcm_angular_points
      driver_config%method_config%pcm%radii_scale = mqc_config%pcm_radii_scale
      driver_config%method_config%pcm%zeta = mqc_config%pcm_zeta
      driver_config%method_config%pcm%tolerance = mqc_config%pcm_tolerance
      driver_config%method_config%pcm%max_iter = mqc_config%pcm_max_iter
      ! Only overridden when a deck asked; -1 leaves the level in charge, and
      ! the grid builder refuses one without the other rather than half-applying.
      if (mqc_config%dft_radial_points > 0 .and. mqc_config%dft_angular_points > 0) then
         driver_config%method_config%dft%radial_points = mqc_config%dft_radial_points
         driver_config%method_config%dft%angular_points = mqc_config%dft_angular_points
         ! Negative level means "the counts are in charge", which is what the
         ! banner and the grid builder both read to decide which was asked for.
         driver_config%method_config%dft%grid_level = -1
      end if
      driver_config%method_config%cc%max_iter = mqc_config%cc_maxiter
      driver_config%method_config%cc%amplitude_convergence = mqc_config%cc_tolerance
      driver_config%method_config%cc%use_diis = mqc_config%cc_diis
      driver_config%method_config%cc%diis_size = mqc_config%cc_diis_size
      driver_config%method_config%cc%spin_adapted = mqc_config%cc_spin_adapted
      ! The method name settles the triples unless a deck said otherwise:
      ! "ccsd(t)" and "ccsd" are separate method types, so the distinction
      ! survives the parse, unlike RI.
      driver_config%method_config%cc%include_triples = &
         (mqc_config%method == METHOD_TYPE_CCSD_T .or. mqc_config%method == METHOD_TYPE_CCSD_T_F12)
      if (mqc_config%cc_triples_set) then
         driver_config%method_config%cc%include_triples = mqc_config%cc_triples
      end if
      if (allocated(mqc_config%mcscf_avas_orbitals)) then
         driver_config%method_config%mcscf%avas_orbitals = mqc_config%mcscf_avas_orbitals
      end if
      driver_config%method_config%mcscf%avas_threshold = mqc_config%mcscf_avas_threshold
      driver_config%method_config%mcscf%full_valence = mqc_config%mcscf_full_valence
      if (allocated(mqc_config%mcscf_ormas_subspaces)) then
         driver_config%method_config%mcscf%ormas_subspaces = &
            mqc_config%mcscf_ormas_subspaces
         driver_config%method_config%mcscf%ormas_min_electrons = &
            mqc_config%mcscf_ormas_min_electrons
         driver_config%method_config%mcscf%ormas_max_electrons = &
            mqc_config%mcscf_ormas_max_electrons
      end if
      driver_config%method_config%mcscf%ormas_lone_pair_holes = &
         mqc_config%mcscf_ormas_lone_pair_holes
      if (allocated(mqc_config%mcscf_ormas_lone_pairs)) then
         driver_config%method_config%mcscf%ormas_lone_pairs = &
            mqc_config%mcscf_ormas_lone_pairs
      end if
      driver_config%method_config%mcscf%ormas_atomic_partition = &
         mqc_config%mcscf_ormas_atomic_partition
      driver_config%method_config%mcscf%ormas_coupled_steps = &
         mqc_config%mcscf_ormas_coupled_steps
      driver_config%method_config%mcscf%n_active_electrons = &
         mqc_config%mcscf_n_active_electrons
      driver_config%method_config%mcscf%n_active_orbitals = &
         mqc_config%mcscf_n_active_orbitals
      driver_config%method_config%mcscf%n_inactive_orbitals = &
         mqc_config%mcscf_n_inactive_orbitals
      ! Already settled against the method spelling by the reader, which is the
      ! only place that spelling exists -- unlike the triples above, whose two
      ! method types survive the parse and so are resolved here.
      driver_config%method_config%mcscf%optimize_orbitals = &
         mqc_config%mcscf_optimize_orbitals
      driver_config%method_config%mcscf%freeze_core = mqc_config%mcscf_freeze_core
      driver_config%method_config%mcscf%n_frozen_core = mqc_config%mcscf_n_frozen_core
      if (allocated(mqc_config%mcscf_checkpoint)) then
         driver_config%method_config%mcscf%checkpoint = trim(mqc_config%mcscf_checkpoint)
      end if
      driver_config%method_config%mcscf%max_macro_iter = mqc_config%mcscf_max_macro_iter
      driver_config%method_config%mcscf%orbital_convergence = &
         mqc_config%mcscf_orbital_convergence
      driver_config%method_config%mcscf%orbital_convergence_set = &
         mqc_config%mcscf_orbital_convergence_set
      driver_config%method_config%mcscf%n_states = mqc_config%mcscf_n_states
      driver_config%method_config%mcscf%use_pt2 = mqc_config%mcscf_nevpt2
      if (mqc_config%mcscf_nevpt2) driver_config%method_config%mcscf%pt2_type = "nevpt2"
      if (allocated(mqc_config%mcscf_state_weights)) then
         driver_config%method_config%mcscf%state_weights = mqc_config%mcscf_state_weights
      end if
      if (allocated(mqc_config%mcscf_gradient_roots)) then
         driver_config%method_config%mcscf%gradient_roots = mqc_config%mcscf_gradient_roots
      end if
      if (allocated(mqc_config%mcscf_nac_pairs)) then
         driver_config%method_config%mcscf%nac_pairs = mqc_config%mcscf_nac_pairs
      end if
      ! `guess_type` is the current spelling and `scf_guess` the superseded one.
      ! The schema has already refused a deck that sets both, so whichever is
      ! allocated is the one the user meant.
      if (allocated(mqc_config%scf_guess)) then
         driver_config%method_config%scf%guess = mqc_config%scf_guess
      end if
      if (allocated(mqc_config%guess_type)) then
         driver_config%method_config%scf%guess = mqc_config%guess_type
      end if
      driver_config%method_config%scf%guess_set = allocated(mqc_config%scf_guess) .or. &
                                                  allocated(mqc_config%guess_type)
      if (allocated(mqc_config%guess_steps)) then
         driver_config%method_config%scf%guess_steps = mqc_config%guess_steps
      end if
      if (allocated(mqc_config%scf_eri_path)) then
         driver_config%method_config%scf%eri_path = mqc_config%scf_eri_path
      end if

      ! The deck counts fragments from zero, and the term list the reference is
      ! matched against counts monomers from one.
      if (mqc_config%reference_fragment_set) then
         driver_config%reference_fragment = mqc_config%reference_fragment + 1
         if (driver_config%reference_fragment < 1) driver_config%reference_fragment = -1
      end if
      if (present(error)) then
         if (.not. error%has_error()) then
            call check_interaction_energy_support(driver_config, nfrag_to_use, error)
         end if
      end if
      if (present(error)) then
         if (.not. error%has_error()) call check_efp_support(driver_config, error)
         ! TODO(mqc): a caller that passes no `error` (the session interface,
         ! a multi-molecule deck) skips every check in this block, so a
         ! fragmented run there computes a property per fragment that nothing
         ! assembles, and writes none.
         if (.not. error%has_error()) call check_property_support(driver_config, error)
         if (.not. error%has_error()) call check_raman_support(driver_config, error)
         if (.not. error%has_error()) call check_bond_order_support(driver_config, error)
         if (.not. error%has_error()) call check_adaptation_split_support(driver_config, error)
         if (.not. error%has_error()) call check_bonding_analysis_support(driver_config, error)
         if (.not. error%has_error()) call check_local_correlation_support(driver_config, error)
      end if

      driver_config%composite = mqc_config%composite
      if (present(error)) then
         if (.not. error%has_error()) then
            call check_composite_support(mqc_config, nfrag_to_use, error)
         end if
      end if

      ! Output control
      driver_config%skip_json_output = mqc_config%skip_json_output
      driver_config%unchecked_input = mqc_config%unchecked_input
      if (allocated(mqc_config%fragment_breakdown)) then
         driver_config%fragment_breakdown = mqc_config%fragment_breakdown
      end if

   end subroutine config_to_driver

   pure function functional_ignored_warning(mqc_config) result(message)
      !! The warning for a deck that names `model.functional` under MP2 or coupled cluster
      !!
      !! Empty when there is nothing to say: no functional, or a method that
      !! uses one. Every spelling that parses to `METHOD_TYPE_MP2` (`mp2`,
      !! `scs-mp2`, `sos-mp2` and their `ri-`/`df-` forms), `METHOD_TYPE_CCSD` or
      !! `METHOD_TYPE_CCSD_T` (`ccsd`, `ccsd(t)` and their `ri-`/`df-` forms) runs
      !! on a Hartree-Fock reference and drops the functional; `model.method`
      !! `dft` is not asked, because a double hybrid there is the intended route.
      !! The functional is echoed as the deck spelled it, and the method is
      !! named by its method type, upper-cased (`MP2`, `CCSD`, `CCSD(T)`).
      type(mqc_config_t), intent(in) :: mqc_config
      character(len=:), allocatable :: message

      character(len=:), allocatable :: names, method_name
      integer :: i

      message = ""
      if (mqc_config%method /= METHOD_TYPE_MP2 .and. mqc_config%method /= METHOD_TYPE_MP2_F12 &
          .and. mqc_config%method /= METHOD_TYPE_CCSD &
          .and. mqc_config%method /= METHOD_TYPE_CCSD_T &
          .and. mqc_config%method /= METHOD_TYPE_CCSD_F12 &
          .and. mqc_config%method /= METHOD_TYPE_CCSD_T_F12) return
      if (.not. allocated(mqc_config%functional)) return
      if (len_trim(mqc_config%functional) == 0) return

      method_name = to_upper(method_type_to_string(mqc_config%method))

      names = trim(DOUBLE_HYBRID_NAMES(1))
      do i = 2, size(DOUBLE_HYBRID_NAMES)
         names = names//", "//trim(DOUBLE_HYBRID_NAMES(i))
      end do

      message = "model.functional '"//trim(adjustl(mqc_config%functional))// &
                "' is ignored: "//method_name//" runs on a Hartree-Fock reference, and a "// &
                "correlated calculation on a Kohn-Sham reference does not make sense from the "// &
                "theory perspective. If you want DFT with an MP2 term, use a double "// &
                "hybrid: model.method 'dft' with model.functional one of: "//names
   end function functional_ignored_warning

   subroutine set_thermostat(mqc_config, driver_config, error)
      !! Resolve the thermostat's name, and the settings that go with it
      type(mqc_config_t), intent(in) :: mqc_config
      type(driver_config_t), intent(inout) :: driver_config
      type(error_t), intent(inout), optional :: error

      associate (md => driver_config%aimd)
         if (allocated(mqc_config%aimd_thermostat)) then
            md%thermostat = md_thermostat_from_string(mqc_config%aimd_thermostat)
         end if

         md%thermostat_temperature = md%initial_temperature
         if (allocated(mqc_config%aimd_thermostat_temperature)) then
            md%thermostat_temperature = mqc_config%aimd_thermostat_temperature
         end if
         if (allocated(mqc_config%aimd_relaxation_time)) then
            md%relaxation_time = mqc_config%aimd_relaxation_time
         end if
         md%final_temperature = md%thermostat_temperature
         if (allocated(mqc_config%aimd_final_temperature)) then
            md%final_temperature = mqc_config%aimd_final_temperature
         end if
         if (allocated(mqc_config%aimd_chain_length)) md%chain_length = mqc_config%aimd_chain_length

         if (.not. present(error)) return
         if (error%has_error()) return
         if (md%thermostat == MD_THERMOSTAT_UNKNOWN) then
            call error%set(ERROR_VALIDATION, "Unknown keywords.aimd.thermostat: '"// &
                           trim(mqc_config%aimd_thermostat)//"'. Use "//MD_THERMOSTAT_NAMES//".")
         else if (md%thermostat == MD_THERMOSTAT_NONE .and. &
                  (allocated(mqc_config%aimd_thermostat_temperature) .or. &
                   allocated(mqc_config%aimd_final_temperature) .or. &
                   allocated(mqc_config%aimd_relaxation_time)) .and. &
                  .not. (md%barostat == MD_BAROSTAT_MTTK .and. &
                         .not. allocated(mqc_config%aimd_final_temperature) .and. &
                         .not. allocated(mqc_config%aimd_relaxation_time))) then
            ! Dropped silently, the run would be at constant energy with a
            ! deck that reads as constant temperature.
            call error%set(ERROR_VALIDATION, "keywords.aimd sets thermostat_temperature, "// &
                           "thermostat_final_temperature or relaxation_time and names no "// &
                           "thermostat, so it would not be used. Set keywords.aimd.thermostat "// &
                           "to one of "//MD_THERMOSTAT_NAMES(7:)//".")
         else if (allocated(mqc_config%aimd_thermostat_temperature) .and. &
                  md%thermostat_temperature < 0.0_dp) then
            call error%set(ERROR_VALIDATION, "keywords.aimd.thermostat_temperature cannot be "// &
                           "negative.")
         else if (allocated(mqc_config%aimd_final_temperature) .and. &
                  md%final_temperature < 0.0_dp) then
            call error%set(ERROR_VALIDATION, "keywords.aimd.thermostat_final_temperature cannot "// &
                           "be negative.")
         else if (allocated(mqc_config%aimd_chain_length) .and. &
                  md%thermostat /= MD_THERMOSTAT_NOSE_HOOVER) then
            call error%set(ERROR_VALIDATION, "keywords.aimd.chain_length is the nose-hoover "// &
                           "thermostat's, and this deck does not name it.")
         else if (md%thermostat /= MD_THERMOSTAT_NONE .and. md%relaxation_time <= 0.0_dp) then
            call error%set(ERROR_VALIDATION, "keywords.aimd.relaxation_time has to be positive.")
         end if
      end associate
   end subroutine set_thermostat

   subroutine set_barostat(mqc_config, driver_config, error)
      !! Resolve the barostat's name, and the settings that go with it
      type(mqc_config_t), intent(in) :: mqc_config
      type(driver_config_t), intent(inout) :: driver_config
      type(error_t), intent(inout), optional :: error

      associate (md => driver_config%aimd)
         if (allocated(mqc_config%aimd_barostat)) then
            md%barostat = md_barostat_from_string(mqc_config%aimd_barostat)
         end if
         if (allocated(mqc_config%aimd_pressure)) md%pressure = mqc_config%aimd_pressure
         if (allocated(mqc_config%aimd_barostat_time)) then
            md%barostat_time = mqc_config%aimd_barostat_time
         end if
         if (allocated(mqc_config%aimd_compressibility)) then
            md%compressibility = mqc_config%aimd_compressibility
         end if

         if (.not. present(error)) return
         if (error%has_error()) return
         if (md%barostat == MD_BAROSTAT_UNKNOWN) then
            call error%set(ERROR_VALIDATION, "Unknown keywords.aimd.barostat: '"// &
                           trim(mqc_config%aimd_barostat)//"'. Use "//MD_BAROSTAT_NAMES//".")
         else if (md%barostat == MD_BAROSTAT_NONE .and. &
                  (allocated(mqc_config%aimd_pressure) .or. &
                   allocated(mqc_config%aimd_barostat_time) .or. &
                   allocated(mqc_config%aimd_compressibility))) then
            call error%set(ERROR_VALIDATION, "keywords.aimd sets pressure, barostat_time or "// &
                           "compressibility and names no barostat, so the volume would not "// &
                           "change. Set keywords.aimd.barostat to one of "// &
                           MD_BAROSTAT_NAMES(7:)//".")
         else if (md%barostat == MD_BAROSTAT_MTTK .and. &
                  allocated(mqc_config%aimd_compressibility)) then
            call error%set(ERROR_VALIDATION, "keywords.aimd.compressibility is not used by the "// &
                           "mttk barostat, whose speed is barostat_time alone.")
         end if
      end associate
   end subroutine set_barostat

   subroutine set_confinement(mqc_config, driver_config, error)
      !! The wall around a cluster, if the deck asks for one
      type(mqc_config_t), intent(in) :: mqc_config
      type(driver_config_t), intent(inout) :: driver_config
      type(error_t), intent(inout), optional :: error

      if (allocated(mqc_config%aimd_confinement_radius)) then
         driver_config%aimd%confinement_radius = mqc_config%aimd_confinement_radius
      end if
      if (.not. allocated(mqc_config%aimd_confinement_force_constant)) return
      driver_config%aimd%confinement_force_constant = mqc_config%aimd_confinement_force_constant
      if (allocated(mqc_config%aimd_confinement_radius) .or. .not. present(error)) return
      if (error%has_error()) return
      call error%set(ERROR_VALIDATION, "keywords.aimd.confinement_force_constant needs a "// &
                     "confinement_radius to start from.")
   end subroutine set_confinement

   subroutine set_optimization_vocabulary(mqc_config, driver_config, error)
      !! Turn the two spelled optimization settings into constants
      !!
      !! The vocabulary lives with the type that holds the constants rather
      !! than in the reader. An unrecognised spelling is refused here by name,
      !! this being the last place that still has the string the user typed.
      use pic_io, only: to_char
      type(mqc_config_t), intent(in) :: mqc_config
      type(driver_config_t), intent(inout) :: driver_config
      type(error_t), intent(inout), optional :: error

      integer :: want

      if (allocated(mqc_config%opt_coordinates)) then
         driver_config%optimization%coordinates = &
            coordinates_from_string(mqc_config%opt_coordinates)
         if (driver_config%optimization%coordinates == OPT_COORDS_UNKNOWN) then
            if (present(error)) then
               call error%set(ERROR_VALIDATION, &
                              "Unknown keywords.optimization.coordinates: '"// &
                              trim(mqc_config%opt_coordinates)// &
                              "'. Use cartesian, hdlc or dlc.")
            end if
            return
         end if
      end if

      if (allocated(mqc_config%opt_algorithm)) then
         driver_config%optimization%algorithm = &
            algorithm_from_string(mqc_config%opt_algorithm)
         if (driver_config%optimization%algorithm == OPT_ALGO_UNKNOWN) then
            if (present(error)) then
               call error%set(ERROR_VALIDATION, &
                              "Unknown keywords.optimization.algorithm: '"// &
                              trim(mqc_config%opt_algorithm)// &
                              "'. Use lbfgs, cg, cg-auto, sd, prfo, nr or damped.")
            end if
            return
         end if
      end if

      ! "auto" is a spelling of "leave DL-FIND's own choice alone", so it maps
      ! to the sentinel rather than to a scheme -- which is why the refusal
      ! below tests for the parse failure and not for the sentinel.
      if (allocated(mqc_config%opt_hessian_update)) then
         driver_config%optimization%hessian_update = &
            hessian_update_from_string(mqc_config%opt_hessian_update)
         if (driver_config%optimization%hessian_update < OPT_HESSIAN_UPDATE_ENGINE) then
            if (present(error)) then
               call error%set(ERROR_VALIDATION, &
                              "Unknown keywords.optimization.hessian_update: '"// &
                              trim(mqc_config%opt_hessian_update)// &
                              "'. Use none, powell, bofill or auto.")
            end if
            return
         end if
      end if

      ! Parsed into a local and only then stored: `error` is optional, and a
      ! caller that omits it would otherwise carry the parse failure into the
      ! driver, where a sentinel below OPT_TARGET_MINIMUM reads as "not a
      ! saddle" and runs a minimisation.
      if (allocated(mqc_config%opt_target)) then
         want = target_from_string(mqc_config%opt_target)
         if (want < OPT_TARGET_MINIMUM) then
            if (present(error)) then
               call error%set(ERROR_VALIDATION, &
                              "Unknown keywords.optimization.target: '"// &
                              trim(mqc_config%opt_target)// &
                              "'. Use minimum, saddle or conical_intersection.")
            end if
            return
         end if
         driver_config%optimization%target = want
      end if

      if (allocated(mqc_config%opt_endpoint)) then
         driver_config%optimization%endpoint = mqc_config%opt_endpoint
      end if
      driver_config%optimization%n_images = mqc_config%opt_n_images
      driver_config%optimization%neb_spring = mqc_config%opt_neb_spring

      if (allocated(mqc_config%opt_neb_ends)) then
         driver_config%optimization%neb_ends = neb_ends_from_string(mqc_config%opt_neb_ends)
         if (driver_config%optimization%neb_ends < NEB_ENDS_FROZEN) then
            if (present(error)) then
               call error%set(ERROR_VALIDATION, &
                              "Unknown keywords.optimization.neb_endpoints: '"// &
                              trim(mqc_config%opt_neb_ends)// &
                              "'. Use frozen, perpendicular or free.")
            end if
            return
         end if
      end if

      ! The path keywords describe a band, and a band needs two structures. A
      ! deck that sets images or a spring without an endpoint would otherwise
      ! get the ordinary single-structure optimization, which is different work
      ! from the one asked for.
      if (.not. allocated(driver_config%optimization%endpoint)) then
         if (mqc_config%opt_n_images > 0 .or. allocated(mqc_config%opt_neb_ends) .or. &
             mqc_config%opt_neb_spring >= 0.0_dp) then
            if (present(error)) then
               call error%set(ERROR_VALIDATION, &
                              "keywords.optimization sets a path option (images, "// &
                              "neb_spring or neb_endpoints) but no 'endpoint'. A "// &
                              "chain-of-states run needs a second structure to run "// &
                              "between; give the product geometry as "// &
                              "keywords.optimization.endpoint.")
            end if
            return
         end if
      else
         ! Two images are the endpoints and nothing in between, so there is no
         ! band to relax. DL-FIND refuses it too, but from inside the engine and
         ! with a message about its own variable.
         if (mqc_config%opt_n_images > 0 .and. mqc_config%opt_n_images < MIN_NEB_IMAGES) then
            if (present(error)) then
               call error%set(ERROR_VALIDATION, &
                              "keywords.optimization.images is "// &
                              trim(int_to_text(mqc_config%opt_n_images))// &
                              ". A path needs at least "// &
                              trim(int_to_text(MIN_NEB_IMAGES))//": two of them are the "// &
                              "endpoints, so fewer leaves nothing between them to relax.")
            end if
            return
         end if
      end if

      driver_config%optimization%dimer_separation = mqc_config%opt_dimer_separation
      driver_config%optimization%dimer_max_rotations = mqc_config%opt_dimer_max_rotations
      driver_config%optimization%dimer_rotation_tolerance = mqc_config%opt_dimer_rot_tol

      if (allocated(mqc_config%opt_saddle_method)) then
         driver_config%optimization%saddle_method = &
            saddle_method_from_string(mqc_config%opt_saddle_method)
         if (driver_config%optimization%saddle_method < SADDLE_METHOD_PRFO) then
            if (present(error)) then
               call error%set(ERROR_VALIDATION, &
                              "Unknown keywords.optimization.saddle_method: '"// &
                              trim(mqc_config%opt_saddle_method)// &
                              "'. Use prfo or dimer.")
            end if
            return
         end if
      end if

      driver_config%optimization%zero_modes = mqc_config%opt_zero_modes
      driver_config%optimization%soft_mode_threshold = mqc_config%opt_soft_modes
      driver_config%optimization%connect = mqc_config%opt_connect
      driver_config%optimization%connect_distort = mqc_config%opt_connect_distort

      ! Following a saddle downhill needs a saddle to follow. Asked for
      ! alongside a minimisation, running it anyway would report success for
      ! half of what the deck asked.
      if (mqc_config%opt_connect .and. &
          driver_config%optimization%target /= OPT_TARGET_SADDLE) then
         if (present(error)) then
            call error%set(ERROR_VALIDATION, &
                           "keywords.optimization.connect asks for the minima on either "// &
                           "side of a transition state, but target is '"// &
                           target_to_string(driver_config%optimization%target)// &
                           "'. Set target to 'saddle'.")
         end if
         return
      end if

      ! A connect run does not stop at the saddle -- it carries on downhill
      ! twice -- so the geometry it finishes with is the second minimum. A
      ! Hessian there describes that minimum and reports, correctly, that it
      ! has no imaginary frequencies, which would read as the saddle having
      ! been checked and failed.
      if (mqc_config%opt_connect .and. mqc_config%opt_hess_end) then
         if (present(error)) then
            call error%set(ERROR_VALIDATION, &
                           "keywords.optimization sets both connect and hess_end. A "// &
                           "connect run ends at one of the minima rather than at the "// &
                           "saddle, so the final Hessian would describe the wrong "// &
                           "structure. Run the saddle search with hess_end first, then "// &
                           "connect from the geometry it found.")
         end if
         return
      end if

      ! A saddle is not something every algorithm can look for. Steepest
      ! descent and the quasi-Newton minimisers go downhill by construction and
      ! report a minimum however the target is spelled, so asking them for a
      ! saddle is a deck that cannot be satisfied. Refused rather than silently
      ! switched to one that can.
      if (driver_config%optimization%target == OPT_TARGET_SADDLE) then
         ! The dimer finds a saddle by construction -- it inverts the force
         ! along the softest direction -- so the algorithm beside it is only
         ! translating and rotating the pair, and a minimiser is the right
         ! thing there. The P-RFO requirement applies to the P-RFO path only.
         if (driver_config%optimization%saddle_method == SADDLE_METHOD_PRFO .and. &
             .not. algorithm_finds_saddle(driver_config%optimization%algorithm)) then
            if (present(error)) then
               ! Named or defaulted, said differently. A deck with no
               ! `algorithm` key at all gets the default, and a message that
               ! quotes it back as though the user had chosen it sends them
               ! looking for a line their file does not contain.
               if (allocated(mqc_config%opt_algorithm)) then
                  call error%set(ERROR_VALIDATION, &
                                 "keywords.optimization.target is 'saddle' but the algorithm is '"// &
                                 algorithm_to_string(driver_config%optimization%algorithm)// &
                                 "', which descends to a minimum. Use prfo, which "// &
                                 "maximises along one mode and minimises along the rest, or nr.")
               else
                  call error%set(ERROR_VALIDATION, &
                                 "keywords.optimization.target is 'saddle' but no algorithm was "// &
                                 "named, so the default '"// &
                                 algorithm_to_string(driver_config%optimization%algorithm)// &
                                 "' applies, and it descends to a minimum. Set "// &
                                 "keywords.optimization.algorithm to prfo, which maximises along "// &
                                 "one mode and minimises along the rest, or nr.")
               end if
            end if
            return
         end if
         ! Cartesian P-RFO maximises along the lowest eigenvalue, and in
         ! Cartesian coordinates the lowest six are translations and rotations.
         ! It follows one of those instead of the reaction mode and wanders.
         ! Warned rather than refused: from a guess close enough that the
         ! reaction mode is already the lowest eigenvalue this can be
         ! satisfied, where a downhill algorithm cannot. Cartesian is also the
         ! default, so a deck that never mentioned coordinates lands here.
         if (driver_config%optimization%coordinates == OPT_COORDS_CARTESIAN .and. &
             driver_config%optimization%saddle_method == SADDLE_METHOD_PRFO .and. &
             driver_config%optimization%zero_modes < 0) then
            if (allocated(mqc_config%opt_coordinates)) then
               call logger%warning("  keywords.optimization: a saddle search in Cartesian "// &
                                   "coordinates follows a rotation, not the reaction mode.")
            else
               call logger%warning("  keywords.optimization: no coordinates were named, so this "// &
                                   "saddle search runs in Cartesians, where it follows a "// &
                                   "rotation rather than the reaction mode.")
            end if
            call logger%warning("     Expect it to wander for all "// &
                                to_char(driver_config%optimization%max_steps)// &
                                " steps without converging.")
            call logger%warning("     Use coordinates 'dlc' (or 'hdlc' for a cluster), or "// &
                                "set zero_modes to 6 (5 if linear) so the")
            call logger%warning("     translations and rotations are recognised as zero "// &
                                "rather than followed.")
         end if
      end if

   end subroutine set_optimization_vocabulary

   subroutine set_conical_intersection(mqc_config, driver_config, error)
      !! Read a conical intersection search, and refuse the ones that cannot run
      !!
      !! `conical_states` is left at zero whenever anything is refused, so a
      !! caller that passed no `error` is stopped by the optimizer's own check
      !! instead of searching for something else.
      type(mqc_config_t), intent(in) :: mqc_config
      type(driver_config_t), intent(inout) :: driver_config
      type(error_t), intent(inout), optional :: error

      character(len=:), allocatable :: reason
      integer :: method

      if (present(error)) then
         if (error%has_error()) return
      end if

      method = driver_config%optimization%conical_method
      if (allocated(mqc_config%opt_conical_method)) then
         method = conical_method_from_string(mqc_config%opt_conical_method)
      end if

      reason = conical_refusal(mqc_config, driver_config, method)
      if (len(reason) > 0) then
         if (present(error)) call error%set(ERROR_VALIDATION, reason)
         return
      end if
      if (driver_config%optimization%target /= OPT_TARGET_CONICAL) return

      driver_config%optimization%conical_method = method
      driver_config%optimization%conical_states = &
         [minval(mqc_config%opt_conical_states), maxval(mqc_config%opt_conical_states)]
      if (mqc_config%opt_penalty_strength > 0.0_dp) then
         driver_config%optimization%conical_penalty_strength = mqc_config%opt_penalty_strength
      end if
      if (mqc_config%opt_penalty_width > 0.0_dp) then
         driver_config%optimization%conical_penalty_width = mqc_config%opt_penalty_width
      end if
      if (mqc_config%opt_gap_tolerance > 0.0_dp) then
         driver_config%optimization%conical_gap_tolerance = mqc_config%opt_gap_tolerance
      end if
   end subroutine set_conical_intersection

   function conical_refusal(mqc_config, driver_config, method) result(reason)
      !! Why this deck's conical intersection search cannot run; empty if it can
      !!
      !! Also catches the reverse: keys only that search reads, in a deck whose
      !! target is something else.
      use pic_io, only: to_char
      type(mqc_config_t), intent(in) :: mqc_config
      type(driver_config_t), intent(in) :: driver_config
      integer, intent(in) :: method   !! As `conical_method_from_string` parsed it
      character(len=:), allocatable :: reason

      character(len=*), parameter :: BLOCK = "keywords.optimization."
      character(len=*), parameter :: SEARCH = "A conical intersection search "// &
                                     "(keywords.optimization.target 'conical_intersection') "
      real(dp), parameter :: EQUAL_WEIGHT_TOL = 1.0e-8_dp
         !! The bound the state-averaged gradient itself refuses beyond

      reason = ""
      if (driver_config%optimization%target /= OPT_TARGET_CONICAL) then
         if (allocated(mqc_config%opt_conical_states) .or. &
             allocated(mqc_config%opt_conical_method) .or. &
             mqc_config%opt_penalty_strength > 0.0_dp .or. &
             mqc_config%opt_penalty_width > 0.0_dp .or. &
             mqc_config%opt_gap_tolerance > 0.0_dp) then
            reason = BLOCK//"states, conical_method, penalty_strength, penalty_width and "// &
                     "gap_tolerance are only read by a conical intersection search, and "// &
                     "the target is something else. Set "//BLOCK//"target to "// &
                     "'conical_intersection', or drop them."
         end if
         return
      end if

      ! ---- the wave function -------------------------------------------------
      if (mqc_config%method /= METHOD_TYPE_MCSCF .or. &
          .not. mqc_config%mcscf_optimize_orbitals .or. mqc_config%mcscf_n_states < 2) then
         reason = SEARCH//"needs a state-averaged CASSCF: model.method 'casscf' with "// &
                  "keywords.mcscf.n_states of at least 2. No other method here gives "// &
                  "both states' gradients from one balanced set of orbitals."
         return
      end if
      if (mqc_config%mcscf_nevpt2) then
         reason = SEARCH//"has no NEVPT2 gradient to follow. Drop keywords.mcscf.pt2."
         return
      end if
      if (allocated(mqc_config%mcscf_state_weights)) then
         if (maxval(mqc_config%mcscf_state_weights) - &
             minval(mqc_config%mcscf_state_weights) > EQUAL_WEIGHT_TOL) then
            reason = SEARCH//"needs equal keywords.mcscf.weights: the state-averaged "// &
                     "gradient is implemented for equal weights only."
            return
         end if
      end if
      if (allocated(mqc_config%mcscf_nac_pairs) .or. &
          allocated(mqc_config%mcscf_gradient_roots)) then
         reason = SEARCH//"chooses its own gradients and coupling from "//BLOCK//"states. "// &
                  "Drop keywords.mcscf.gradient_roots and nac_pairs; a nac_pairs coupling "// &
                  "also divides by the gap this search closes."
         return
      end if
      if (driver_config%nlevel > 0) then
         reason = SEARCH//"cannot be combined with a fragmented calculation: the states "// &
                  "of one fragment are not the states of the system."
         return
      end if

      ! ---- the pair ----------------------------------------------------------
      if (.not. allocated(mqc_config%opt_conical_states)) then
         reason = SEARCH//"needs the pair of states to intersect. Give "//BLOCK// &
                  "states, for example [1, 2]."
         return
      end if
      associate (states => mqc_config%opt_conical_states)
         if (minval(states) < 1 .or. maxval(states) > mqc_config%mcscf_n_states) then
            reason = BLOCK//"states ["//trim(to_char(states(1)))//", "// &
                     trim(to_char(states(2)))//"] is out of range: states are 1-based and "// &
                     "keywords.mcscf.n_states is "// &
                     trim(to_char(mqc_config%mcscf_n_states))//"."
            return
         end if
         if (states(1) == states(2)) then
            reason = BLOCK//"states names state "//trim(to_char(states(1)))// &
                     " twice. An intersection needs two different states."
            return
         end if
         ! States are numbered in ascending energy, so these two can only meet
         ! where every state between them does too. That is a three-state
         ! intersection, whose branching space is larger than a plane.
         if (abs(states(1) - states(2)) /= 1) then
            reason = BLOCK//"states must be neighbours. States are numbered by energy, so ["// &
                     trim(to_char(states(1)))//", "//trim(to_char(states(2)))//"] could "// &
                     "only meet at an intersection of three or more states, which is not "// &
                     "implemented."
            return
         end if
      end associate

      ! ---- the search --------------------------------------------------------
      if (method == CONICAL_METHOD_LAGRANGE_NEWTON) then
         reason = BLOCK//"conical_method 'lagrange_newton' is not implemented. Use "// &
                  "penalty or gradient_projection."
         return
      end if
      if (method == CONICAL_METHOD_UNKNOWN) then
         reason = "Unknown "//BLOCK//"conical_method: '"// &
                  trim(mqc_config%opt_conical_method)//"'. Use penalty or gradient_projection."
         return
      end if
      if (.not. algorithm_finds_conical(driver_config%optimization%algorithm)) then
         reason = SEARCH//"cannot use the algorithm '"// &
                  algorithm_to_string(driver_config%optimization%algorithm)// &
                  "'. Use lbfgs, cg, cg-auto or sd."
         return
      end if
      if (allocated(mqc_config%opt_endpoint)) then
         reason = SEARCH//"cannot be combined with "//BLOCK//"endpoint: a nudged elastic "// &
                  "band runs on one surface."
         return
      end if
      if (allocated(mqc_config%opt_saddle_method)) then
         reason = SEARCH//"cannot be combined with "//BLOCK//"saddle_method: the dimer and "// &
                  "P-RFO look for a saddle on one surface."
         return
      end if
      if (mqc_config%opt_zero_modes > 0) then
         reason = SEARCH//"builds no Hessian, and DL-FIND refuses "//BLOCK//"zero_modes "// &
                  "with it. Drop zero_modes."
         return
      end if
      if (mqc_config%opt_hess_end) then
         reason = SEARCH//"does not end at a stationary point of either state, so "// &
                  "frequencies there would mean nothing. Drop "//BLOCK//"hess_end."
         return
      end if
      if (allocated(mqc_config%opt_frozen_atoms) .or. &
          allocated(mqc_config%opt_constraint_kinds)) then
         reason = SEARCH//"is not implemented together with "//BLOCK//"frozen_atoms or "// &
                  "constraints: the convergence test would count the forces they hold back."
         return
      end if
      if (.not. penalty_keys_apply(mqc_config, method)) then
         reason = BLOCK//"penalty_strength and penalty_width only enter the penalty "// &
                  "function, and conical_method is 'gradient_projection'. Drop them."
      end if
   end function conical_refusal

   pure function penalty_keys_apply(mqc_config, method) result(apply)
      !! False when a deck sets the penalty's parameters for the other method
      type(mqc_config_t), intent(in) :: mqc_config
      integer, intent(in) :: method
      logical :: apply

      apply = method == CONICAL_METHOD_PENALTY .or. &
              (mqc_config%opt_penalty_strength <= 0.0_dp .and. &
               mqc_config%opt_penalty_width <= 0.0_dp)
   end function penalty_keys_apply

   subroutine set_optimization_constraints(mqc_config, driver_config)
      !! Gather the constrained coordinates into the optimizer's own type
      !!
      !! The reader has already checked that each type is one this program
      !! knows and that its atom count matches, so this only rearranges the two
      !! parallel arrays into the one array of records the engine iterates.
      type(mqc_config_t), intent(in) :: mqc_config
      type(driver_config_t), intent(inout) :: driver_config

      integer :: i, n

      if (.not. allocated(mqc_config%opt_constraint_kinds)) return
      n = size(mqc_config%opt_constraint_kinds)
      if (n < 1) return

      allocate (driver_config%optimization%constraints(n))
      do i = 1, n
         driver_config%optimization%constraints(i)%kind = mqc_config%opt_constraint_kinds(i)
         driver_config%optimization%constraints(i)%atoms = mqc_config%opt_constraint_atoms(:, i)
      end do
   end subroutine set_optimization_constraints

   subroutine check_counterpoise_support(driver_config, error)
      !! Refuse a counterpoise request the chosen expansion cannot honour
      !!
      !! Counterpoise is carried by ghosted rows in the MBE term list and by
      !! the `is_ghost` mask on the fragments those rows build. Several things
      !! read neither, and each fails differently:
      !!
      !!   * **GMBE** and **FMO/EE-MBE** build their own term lists and never
      !!     call `generate_mbe_term_list`, so the setting is not seen and the
      !!     answer is a valid uncorrected one -- the number the deck asked
      !!     this program *not* to produce, with nothing about it saying so.
      !!   * the **xTB and EFP** paths take `element_numbers` as the atom list
      !!     and never consult `is_ghost`, so a ghosted monomer is computed as
      !!     though its ghost centres were nuclei, against an electron count
      !!     derived without them. That is a different molecule with the wrong
      !!     charge, not an approximation.
      !!   * the **cuEST backend** does the same: it cannot place a centre
      !!     with basis functions and no nucleus. That covers `auto` on a build
      !!     that resolves it to cuEST. terco can, and is allowed.
      !!
      !! An unrecognised spelling is refused too: once it reaches the term list
      !! it cannot be told from `none`.
      !!
      !! Counterpoise with a **gradient, Hessian or optimization** is refused
      !! too, ahead of the checks on the expansion, so that no fragment has run
      !! when it fires. Every refusal here applies to `vmfc` and `ssfc` alike.
      !!
      !! A **supplied term list** is not refused: the driver builds the
      !! scheme's ghosted rows for the terms it names, once it has checked the
      !! list is closed under subsets.
      type(driver_config_t), intent(in) :: driver_config
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: scheme

      scheme = trim(driver_config%counterpoise)
      if (scheme == "none" .or. len(scheme) == 0) return

      if (scheme /= "vmfc" .and. scheme /= "ssfc") then
         call error%set(ERROR_VALIDATION, &
                        "Unknown keywords.fragmentation.counterpoise: '"//scheme// &
                        "'. Use vmfc, ssfc, or none.")
         return
      end if

      ! First, so that it is the reason given: an optimization hands every
      ! step a frozen list as a supplied one, and it asked for derivatives.
      ! `compute_mbe` refuses the same late, as a backstop; this fires before
      ! any fragment has run. `freeze_term_list` cuts a full-basis row to the
      ! level, and `validate_terms` and `check_subset_closure` would reject it,
      ! so a counterpoise optimization could not run if this let it through.
      select case (driver_config%calc_type)
      case (CALC_TYPE_GRADIENT, CALC_TYPE_HESSIAN, CALC_TYPE_OPTIMIZE, CALC_TYPE_DYNAMICS)
         call error%set(ERROR_VALIDATION, &
                        "counterpoise is available for energies only. The gradient, "// &
                        "Hessian and dipole-derivative path collapses the expansion "// &
                        "with uncorrected subset weights, so it would return a wrong "// &
                        "derivative rather than fail. Run driver 'Energy', or drop "// &
                        "counterpoise.")
         return
      case default
         ! An energy, which is what counterpoise corrects.
      end select

      if (driver_config%allow_overlapping_fragments) then
         call error%set(ERROR_VALIDATION, &
                        "counterpoise is not available for GMBE. GMBE builds its "// &
                        "terms by inclusion-exclusion over overlapping primaries "// &
                        "rather than from the subset list counterpoise ghosts, so "// &
                        "the request would be ignored and an uncorrected energy "// &
                        "returned. Use MBE, or drop counterpoise.")
         return
      end if

      if (trim(driver_config%expansion_kind) /= "mbe") then
         call error%set(ERROR_VALIDATION, &
                        "counterpoise is not available for expansion '"// &
                        trim(driver_config%expansion_kind)//"'. An embedded "// &
                        "expansion builds its own term list and would ignore the "// &
                        "request. Use the plain expansion, or drop counterpoise.")
         return
      end if

      select case (driver_config%method_config%method_type)
      case (METHOD_TYPE_GFN1, METHOD_TYPE_GFN2, METHOD_TYPE_EFP2)
         call error%set(ERROR_VALIDATION, &
                        "counterpoise needs a method with a basis set to ghost. "// &
                        "The semi-empirical and EFP paths take every centre as a "// &
                        "real atom, so a ghosted term would be computed as a "// &
                        "different molecule rather than as a basis-set correction. "// &
                        "Use an ab initio method, or drop counterpoise.")
      case default
         ! An ab initio method: the cenzontle path reads `is_ghost` and honours it.
      end select
      if (error%has_error()) return

      if (counterpoise_reaches_cuest(driver_config%method_config)) then
         call error%set(ERROR_VALIDATION, &
                        "counterpoise is not available on the cuEST backend. It cannot "// &
                        "yet place a ghost centre -- basis functions and no nucleus -- "// &
                        "so each monomer in the dimer's basis would be computed with a "// &
                        "nucleus on every ghost. Ask for backend 'libcint' or 'terco', "// &
                        "or drop counterpoise.")
      end if

   end subroutine check_counterpoise_support

   function counterpoise_reaches_cuest(method_config) result(on_gpu)
      !! Whether this method's fragments would be solved by cuEST
      !!
      !! A named `cuest` or `gpu`, or `auto` on a build where `auto` sends
      !! Hartree-Fock and Kohn-Sham to cuEST.
      use mqc_cuest_iface, only: parse_backend_name, method_runs_on_cuest, &
                                 BACKEND_AUTO, BACKEND_CUEST
      use mqc_cuest_bridge, only: cuest_backend_available
      type(method_config_t), intent(in) :: method_config
      logical :: on_gpu

      type(error_t) :: parse_error
      integer :: backend_kind

      call parse_backend_name(method_config%backend, backend_kind, parse_error)
      ! An unknown name is the reader's to refuse, not this check's.
      if (parse_error%has_error()) then
         on_gpu = .false.
         return
      end if
      select case (backend_kind)
      case (BACKEND_CUEST)
         on_gpu = .true.
      case (BACKEND_AUTO)
         on_gpu = cuest_backend_available() .and. &
                  method_runs_on_cuest(method_config%method_type)
      case default
         on_gpu = .false.
      end select
   end function counterpoise_reaches_cuest

   subroutine check_pieda_support(driver_config, error)
      !! Refuse a PIEDA request the chosen expansion or driver cannot honour
      !!
      !! `keywords.fragmentation.pieda` is read only inside `mqc_czt_fmo`'s own
      !! `expansion = "fmo"` path, so a deck that turns it on under plain MBE,
      !! GMBE or EFMO would have it silently ignored -- the same failure mode
      !! `check_counterpoise_support` guards against, and refused the same way,
      !! before any fragment is solved.
      !!
      !! EE-MBE reaches `mqc_czt_fmo` (as `expansion = "mbe"`) and is refused
      !! there too, by name; the check here is the earlier, cheaper one.
      !!
      !! `keywords.fragmentation.pieda_dispersion` piggybacks on the same
      !! call: it needs `pieda` itself to be on -- there is no pair term to
      !! add Edi to otherwise -- checked before the early return below so it
      !! still fires when `pieda` is off, and it needs the library that would
      !! serve it, checked last so a deck that also fails an earlier gate is
      !! told about that first.
      type(driver_config_t), intent(in) :: driver_config
      type(error_t), intent(inout) :: error

      if (trim(driver_config%fmo_pieda_dispersion) /= "none" .and. &
          .not. driver_config%fmo_pieda) then
         call error%set(ERROR_VALIDATION, &
                        "keywords.fragmentation.pieda_dispersion needs "// &
                        "keywords.fragmentation.pieda to be on -- there is no pair "// &
                        "interaction energy to add Edi to otherwise. Turn pieda on, "// &
                        "or drop pieda_dispersion.")
         return
      end if

      if (.not. driver_config%fmo_pieda) return

      if (trim(driver_config%expansion_kind) == "efmo") then
         call error%set(ERROR_VALIDATION, &
                        "keywords.fragmentation.pieda is not yet supported for EFMO.")
         return
      end if

      if (trim(driver_config%expansion_kind) == "ee-mbe") then
         call error%set(ERROR_VALIDATION, &
                        "keywords.fragmentation.pieda needs FMO2's own pair term. "// &
                        "EE-MBE's pair term counts the I-J point-charge interaction "// &
                        "twice, once with each monomer's embedded energy, so it is not "// &
                        "an interaction energy PIEDA can decompose. Set "// &
                        "keywords.fragmentation.method to 'fmo', or drop pieda.")
         return
      end if

      if (trim(driver_config%expansion_kind) /= "fmo") then
         call error%set(ERROR_VALIDATION, &
                        "keywords.fragmentation.pieda needs the FMO expansion. Set "// &
                        "keywords.fragmentation.method to 'fmo', or drop pieda.")
         return
      end if

      ! An interaction energy under FMO2 is the reference's own pair terms,
      ! each the pair PIEDA decomposes; `check_interaction_energy_support`
      ! holds that driver to level two.
      if (driver_config%calc_type /= CALC_TYPE_ENERGY .and. &
          driver_config%calc_type /= CALC_TYPE_INTERACTION_ENERGY) then
         call error%set(ERROR_VALIDATION, &
                        "keywords.fragmentation.pieda decomposes an energy term and "// &
                        "is not available under driver '"// &
                        trim(calc_type_to_string(driver_config%calc_type))// &
                        "'. Set driver to 'Energy' or 'InteractionEnergy', or drop pieda.")
         return
      end if

      if (trim(driver_config%fmo_pieda_dispersion) /= "none") then
         if (.not. dispersion_kind_available(driver_config%fmo_pieda_dispersion)) then
            call error%set(ERROR_VALIDATION, &
                           "keywords.fragmentation.pieda_dispersion asked for '"// &
                           trim(driver_config%fmo_pieda_dispersion)//"', and this build "// &
                           "has no library for it. Configure with -D"// &
                           trim(dispersion_kind_option(driver_config%fmo_pieda_dispersion))// &
                           "=ON.")
         end if
      end if
   end subroutine check_pieda_support

   subroutine check_periodic_support(driver_config, sys_geom, bonds, error)
      !! Refuse a periodic cell the chosen calculation would ignore
      !!
      !! Two routes honour one. A plain many-body expansion builds each term from
      !! the nearest copies of its monomers, with any method; an unfragmented xTB
      !! run hands the cell to tblite, when that is recent enough.
      use mqc_method_types, only: METHOD_TYPE_SAPT0, METHOD_TYPE_SAPT2
      use mqc_method_factory, only: check_periodic_xtb
      type(driver_config_t), intent(in) :: driver_config
      type(system_geometry_t), intent(in) :: sys_geom
      type(bond_t), intent(in), optional :: bonds(:)
      type(error_t), intent(inout) :: error

      character(len=*), parameter :: WHO = "a periodic cell (molecules[0].cell) "
      logical :: xtb, has_cutoff

      if (.not. sys_geom%cell%active) return
      associate (method => driver_config%method_config)
         xtb = method%method_type == METHOD_TYPE_GFN1 .or. method%method_type == METHOD_TYPE_GFN2

         select case (driver_config%calc_type)
         case (CALC_TYPE_ENERGY, CALC_TYPE_GRADIENT, CALC_TYPE_DYNAMICS)
         case default
            call error%set(ERROR_VALIDATION, WHO//"is not available with driver '"// &
                           trim(calc_type_to_string(driver_config%calc_type))//"'. Use Energy, "// &
                           "Gradient or Dynamics.")
            return
         end select

         if (method%method_type == METHOD_TYPE_EFP2 .or. method%method_type == METHOD_TYPE_SAPT0 &
             .or. method%method_type == METHOD_TYPE_SAPT2 .or. method%neo%active) then
            call error%set(ERROR_VALIDATION, WHO//"is not implemented for this method, which "// &
                           "would compute an isolated cluster.")
            return
         end if

         if (method%pcm%enabled .or. (xtb .and. (len_trim(method%xtb%solvent) > 0 .or. &
                                                 method%xtb%dielectric > 0.0_dp))) then
            call error%set(ERROR_VALIDATION, WHO//"cannot be combined with an implicit "// &
                           "solvent: there is no surface for it to start at.")
            return
         end if

         if (driver_config%nlevel <= 0) then
            if (.not. xtb) then
               call error%set(ERROR_VALIDATION, WHO//"is available without fragmentation for "// &
                              "gfn1 and gfn2 only. For any other method give the system as "// &
                              "fragments and use keywords.fragmentation.")
            else
               call check_periodic_xtb(error)
            end if
            return
         end if
      end associate

      if (trim(driver_config%expansion_kind) /= "mbe" .or. &
          driver_config%allow_overlapping_fragments) then
         call error%set(ERROR_VALIDATION, WHO//"needs keywords.fragmentation.method MBE. The "// &
                        "other expansions do not know of periodic copies.")
         return
      end if
      if (len_trim(driver_config%counterpoise) > 0 .and. &
          trim(driver_config%counterpoise) /= "none") then
         call error%set(ERROR_VALIDATION, WHO//"is not implemented with counterpoise.")
         return
      end if
      if (present(bonds)) then
         if (any(bonds%is_broken)) then
            call error%set(ERROR_VALIDATION, WHO//"needs whole molecules as fragments, and this "// &
                           "partition cuts a bond.")
            return
         end if
      end if
      if (driver_config%nlevel >= 2) then
         has_cutoff = allocated(driver_config%fragment_cutoffs)
         if (has_cutoff) has_cutoff = size(driver_config%fragment_cutoffs) >= 2
         if (has_cutoff) has_cutoff = driver_config%fragment_cutoffs(2) > 0.0_dp
         if (.not. has_cutoff) then
            call error%set(ERROR_VALIDATION, WHO//"needs keywords.fragmentation.cutoffs.dimer: "// &
                           "without one every fragment interacts with all the copies of the rest.")
         end if
      end if
   end subroutine check_periodic_support

   subroutine check_property_support(driver_config, error)
      !! Refuse a response property the chosen fragmentation does not assemble
      !!
      !! Silent for an unfragmented run. A many-body expansion assembles
      !! shieldings, over disjoint fragments or overlapping ones; nothing
      !! assembles spin-spin couplings, FMO, EE-MBE and EFMO assemble
      !! neither, and a fragmented Hessian run assembles no shieldings.
      type(driver_config_t), intent(in) :: driver_config
      type(error_t), intent(inout) :: error

      if (driver_config%nlevel <= 0) return
      if (driver_config%method_config%properties%spin_spin_coupling) then
         call error%set(ERROR_VALIDATION, "properties.spin_spin_coupling is not "// &
                        "assembled over fragments: a coupling joins two nuclei that "// &
                        "may sit in different ones. Run it unfragmented.")
         return
      end if
      if (driver_config%method_config%properties%electric_field_gradient) then
         call error%set(ERROR_VALIDATION, "properties.electric_field_gradient is not "// &
                        "assembled over fragments: the gradient at a nucleus is of "// &
                        "the whole molecule's field, and the terms' are computed "// &
                        "and nothing sums them. Run it unfragmented.")
         return
      end if
      if (driver_config%method_config%properties%polarizability) then
         call error%set(ERROR_VALIDATION, "properties.polarizability is not "// &
                        "assembled over fragments: the terms' tensors are computed "// &
                        "and nothing sums them. Run it unfragmented.")
         return
      end if
      if (allocated(driver_config%method_config%properties%nmr_probes)) then
         call error%set(ERROR_VALIDATION, "properties.nmr.probes is not assembled over "// &
                        "fragments: a point in space belongs to no fragment, and a "// &
                        "term that does not reach it would still shield it. Run it "// &
                        "unfragmented.")
         return
      end if
      if (driver_config%method_config%properties%nmr_shielding &
          .and. driver_config%calc_type == CALC_TYPE_HESSIAN) then
         call error%set(ERROR_VALIDATION, "properties.nmr is not assembled by a "// &
                        "fragmented Hessian run: the displaced gradients a term's "// &
                        "Hessian is differenced from carry no shieldings to "// &
                        "assemble, and each would compute them. Ask for the "// &
                        "shieldings on an Energy or Gradient deck.")
         return
      end if
      if (driver_config%method_config%properties%nmr_shielding &
          .and. trim(driver_config%expansion_kind) /= "mbe") then
         call error%set(ERROR_VALIDATION, "properties.nmr is assembled only by a "// &
                        "many-body expansion (keywords.fragmentation.method 'mbe' "// &
                        "or 'gmbe'). FMO, EE-MBE and EFMO solve their fragments in "// &
                        "each other's field, whose potential would need a gauge "// &
                        "term that is not built.")
         return
      end if
   end subroutine check_property_support

   subroutine check_bond_order_support(driver_config, error)
      !! Refuse atom-pair bonding properties where the fragmentation does not assemble them
      !!
      !! Silent for an unfragmented run and for a many-body expansion over
      !! disjoint fragments, which expands `properties.bond_orders` and the
      !! quasi-atomic bond index of `properties.bonding_analysis` as it does
      !! the energy. Overlapping fragments and the embedded schemes compute
      !! each term's and would finish with neither in the output.
      type(driver_config_t), intent(in) :: driver_config
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: asked

      if (driver_config%nlevel <= 0) return
      if (trim(driver_config%expansion_kind) == "mbe" &
          .and. .not. driver_config%allow_overlapping_fragments) return
      if (allocated(driver_config%method_config%properties%bond_order_scheme)) then
         asked = "properties.bond_orders"
      else if (trim(driver_config%method_config%properties%bonding_analysis) /= "none") then
         asked = "properties.bonding_analysis"
      else
         return
      end if
      call error%set(ERROR_VALIDATION, asked//" is assembled only by a many-body "// &
                     "expansion over disjoint fragments (keywords.fragmentation.method "// &
                     "'mbe'). Overlapping fragments and the embedded schemes compute "// &
                     "each term's and do not carry them into the whole system's.")
   end subroutine check_bond_order_support

   subroutine check_adaptation_split_support(driver_config, error)
      !! Refuse `properties.bonding_analysis.adaptation_split` in a fragmented run
      !!
      !! The resolution measures a molecule against its free atoms. A fragment
      !! is not the molecule, a hydrogen cap has no free atom it stands for,
      !! and nothing assembles the terms' tables into the whole system's.
      type(driver_config_t), intent(in) :: driver_config
      type(error_t), intent(inout) :: error

      if (.not. driver_config%method_config%properties%bonding_adaptation_split) return
      if (driver_config%nlevel <= 0) return
      call error%set(ERROR_VALIDATION, "properties.bonding_analysis.adaptation_split "// &
                     "resolves a whole molecule's energy of formation from its free "// &
                     "atoms and is not assembled over fragments. Run it without "// &
                     "keywords.fragmentation.")
   end subroutine check_adaptation_split_support

   subroutine check_bonding_analysis_support(driver_config, error)
      !! Refuse a `properties.bonding_analysis` request the run would drop or get wrong
      !!
      !! Four things no backend is in a position to refuse for itself. An
      !! energy table asked for beside `"type": "none"` reaches no analysis at
      !! all. cuEST never looks at the bonding keywords, so it would converge,
      !! say nothing and write no table. terco converges its own orbitals and
      !! hands them to the CPU analysis, which under `keywords.pcm` would
      !! rebuild the atom energies from gas-phase operators; the CPU bridge
      !! refuses that for its own SCF, before it, and terco has no counterpart.
      !! And a fragmented run on a correlated density with a minimal basis
      !! that carries correlating shells would have every term build its
      !! quasi-atomic correlating orbitals, which nothing assembles or sends
      !! between ranks, and finish with none in the output.
      !!
      !! Here rather than in the two GPU drivers so that the refusals are
      !! compiled and tested on a build without either.
      use mqc_cuest_iface, only: parse_backend_name, BACKEND_AUTO, BACKEND_CUEST, &
                                 BACKEND_TERCO
      use mqc_aambs, only: aambs_correlating_set, aambs_set_name
      use mqc_method_types, only: METHOD_TYPE_MCSCF
      type(driver_config_t), intent(in) :: driver_config
      type(error_t), intent(inout) :: error

      type(error_t) :: parse_error, set_error
      character(len=:), allocatable :: asked, companion
      integer :: backend_kind
      logical :: on_cuest

      associate (method => driver_config%method_config, &
                 properties => driver_config%method_config%properties)
         ! The first of the three energy tables the deck asks for, if any.
         asked = ""
         if (properties%bonding_energy) then
            asked = "energy_decomposition"
         else if (properties%bonding_no_sharing) then
            asked = "no_sharing"
         else if (properties%bonding_adaptation_split) then
            asked = "adaptation_split"
         end if

         if (len_trim(properties%bonding_analysis) == 0 &
             .or. trim(adjustl(properties%bonding_analysis)) == "none") then
            if (len(asked) > 0) then
               call error%set(ERROR_VALIDATION, "properties.bonding_analysis."//asked// &
                              " is true and properties.bonding_analysis.type is "// &
                              "'none', so no analysis runs and the table would be "// &
                              "missing without a word. Set type to 'gms_quao', or "// &
                              "drop "//asked//".")
            end if
            return
         end if

         if (allocated(properties%bonding_atom_charges) .and. driver_config%nlevel > 0) then
            call error%set(ERROR_VALIDATION, "properties.bonding_analysis.atom_charges "// &
                           "in a fragmented run: it lists the charges of one "// &
                           "molecule's atoms, and the terms of an expansion have "// &
                           "atoms of their own. Run it without keywords.fragmentation.")
            return
         end if

         call parse_backend_name(method%backend, backend_kind, parse_error)
         ! An unknown name is the reader's to refuse, not this check's.
         if (parse_error%has_error()) return

         on_cuest = backend_kind == BACKEND_CUEST
         if (backend_kind == BACKEND_AUTO) then
            ! `auto` is cuEST where the build has it and the method runs there,
            ! unless the deck needs what only the CPU backend carries.
            on_cuest = counterpoise_reaches_cuest(method) &
                       .and. trim(method%relativistic) == "none" &
                       .and. .not. method%corr%local%enabled
         end if
         if (on_cuest) then
            call error%set(ERROR_VALIDATION, "properties.bonding_analysis is not "// &
                           "available on the cuEST backend: it does not hand its "// &
                           "orbitals to the quasi-atomic analysis, so the request -- "// &
                           "minimal_basis, energy_decomposition, no_sharing and "// &
                           "adaptation_split with it -- would be dropped and the run "// &
                           "would finish without a table. Ask for backend 'libcint' "// &
                           "or 'terco'.")
            return
         end if

         if (backend_kind == BACKEND_TERCO .and. method%pcm%enabled &
             .and. len(asked) > 0) then
            call error%set(ERROR_VALIDATION, "properties.bonding_analysis."//asked// &
                           " under keywords.pcm on the terco backend: the energy "// &
                           "resolution rebuilds its atom energies from gas-phase "// &
                           "operators and would drop the dielectric term without "// &
                           "saying so. Not wired up on any backend; run it without "// &
                           "keywords.pcm.")
            return
         end if

         ! The two routes that hand the analysis a correlated density. A set
         ! that cannot be read is the backend's to refuse, with the molecule.
         if (driver_config%nlevel > 0 &
             .and. (trim(properties%density) == "relaxed" &
                    .or. method%method_type == METHOD_TYPE_MCSCF)) then
            call aambs_correlating_set(companion, set_error, &
                                       trim(properties%bonding_minimal_basis))
            if (.not. set_error%has_error()) then
               if (len(companion) > 0) then
                  call error%set(ERROR_VALIDATION, "properties.bonding_analysis."// &
                                 "minimal_basis '"// &
                                 aambs_set_name(trim(properties%bonding_minimal_basis))// &
                                 "' carries atomic correlating shells ('"//companion// &
                                 "'), and the quasi-atomic correlating orbitals they "// &
                                 "give a correlated density are not assembled over "// &
                                 "fragments: every term would build its own and the "// &
                                 "output would hold none. Run it without "// &
                                 "keywords.fragmentation, or name a minimal basis "// &
                                 "without correlating shells, such as 'aambs'.")
                  return
               end if
            end if
         end if
      end associate
   end subroutine check_bonding_analysis_support

   subroutine check_local_correlation_support(driver_config, error)
      !! Refuse what DLPNO-MP2 has not been built for, by the name the deck used
      !!
      !! What depends on the molecule or on the backend's own state, an open
      !! shell the electron count implies for one, is refused by the backend.
      type(driver_config_t), intent(in) :: driver_config
      type(error_t), intent(inout) :: error

      if (driver_config%method_config%neo%active) then
         ! The nuclear-electronic path reads neither key, so it would ignore them.
         if (driver_config%method_config%corr%local%enabled) then
            call error%set(ERROR_VALIDATION, "DLPNO-MP2 (keywords.correlation.local) is not "// &
                           "implemented with keywords.neo. Remove one of them.")
         else if (len_trim(driver_config%method_config%corr%aux_basis_set) > 0) then
            call error%set(ERROR_VALIDATION, "keywords.correlation.aux_basis does nothing "// &
                           "with keywords.neo, which fits no correlation. Remove it.")
         end if
         if (error%has_error()) return
      end if
      if (.not. driver_config%method_config%corr%local%enabled) return
      if (driver_config%nlevel > 0) then
         call error%set(ERROR_VALIDATION, "DLPNO-MP2 (keywords.correlation.local) is not "// &
                        "implemented under fragmentation: each fragment would choose its "// &
                        "own domains and pairs, and the errors of those choices do not "// &
                        "cancel between a fragment and the terms it is subtracted from. "// &
                        "Run it unfragmented (keywords.fragmentation.level 0), or use "// &
                        "'ri-mp2' for the fragments.")
      else if (driver_config%calc_type /= CALC_TYPE_ENERGY) then
         call error%set(ERROR_VALIDATION, "DLPNO-MP2 (keywords.correlation.local) has an "// &
                        "energy only: no gradient of it is implemented, so nothing built "// &
                        "from one is either. Set driver to 'Energy', or use 'ri-mp2'.")
      end if
   end subroutine check_local_correlation_support

   subroutine check_raman_support(driver_config, error)
      !! Refuse `properties.raman` where the fragmentation does not assemble it
      !!
      !! Silent for an unfragmented run and for a many-body expansion over
      !! disjoint fragments, which assembles the polarizability derivatives
      !! beside the dipole's. Overlapping fragments and the embedded schemes
      !! assemble neither, and would finish with the column missing.
      type(driver_config_t), intent(in) :: driver_config
      type(error_t), intent(inout) :: error

      if (.not. driver_config%method_config%properties%raman) return
      if (driver_config%nlevel <= 0) return
      if (trim(driver_config%expansion_kind) == "mbe" &
          .and. .not. driver_config%allow_overlapping_fragments) return
      call error%set(ERROR_VALIDATION, "properties.raman is assembled only by a "// &
                     "many-body expansion over disjoint fragments "// &
                     "(keywords.fragmentation.method 'mbe'). Overlapping fragments "// &
                     "and the embedded schemes do not carry the polarizability "// &
                     "derivatives into the whole system's.")
   end subroutine check_raman_support

   subroutine check_interaction_energy_support(driver_config, n_fragments, error)
      !! Refuse an interaction-energy run the reduced expansion cannot honour
      !!
      !! `n_fragments` is how many fragments the system has. The reference is
      !! read from `driver_config%reference_fragment`, 1-based, 0 for none.
      !!
      !! Called by `config_to_driver` for a deck, and by the driver again for
      !! every caller that builds a `driver_config_t` some other way. Silent for
      !! any other driver that names no reference.
      use mqc_method_types, only: METHOD_TYPE_SAPT0, METHOD_TYPE_SAPT2
      type(driver_config_t), intent(in) :: driver_config
      integer, intent(in) :: n_fragments
      type(error_t), intent(inout) :: error

      character(len=*), parameter :: KEY = "keywords.fragmentation.reference_fragment"
      character(len=*), parameter :: DRIVER = 'driver "InteractionEnergy"'
      integer :: ref

      ref = driver_config%reference_fragment

      if (driver_config%calc_type /= CALC_TYPE_INTERACTION_ENERGY) then
         if (ref /= 0) then
            call error%set(ERROR_VALIDATION, KEY//" is only read by "//DRIVER// &
                           ", and this run's driver is '"// &
                           calc_type_to_string(driver_config%calc_type)//"'. It would "// &
                           "be ignored and the full expansion run.")
         end if
         return
      end if

      if (ref == 0) then
         call error%set(ERROR_VALIDATION, DRIVER//" needs "//KEY// &
                        ", the 0-based index of the fragment whose interactions are wanted.")
         return
      end if

      ! Before the level: a system with no fragments has no level either, and
      ! "declare fragments" is the more useful of the two things to be told.
      if (n_fragments < 2) then
         call error%set(ERROR_VALIDATION, DRIVER//" needs a fragmented system of at "// &
                        "least two fragments, and this one has "// &
                        int_to_text(n_fragments)//". An interaction is between "// &
                        "fragments; declare them in the molecule's 'fragments' list.")
         return
      end if

      if (ref < 1 .or. ref > n_fragments) then
         call error%set(ERROR_VALIDATION, KEY//" is out of range: it is 0-based and "// &
                        "this system has "//int_to_text(n_fragments)//" fragments, so "// &
                        "it must lie between 0 and "//int_to_text(n_fragments - 1)//".")
         return
      end if

      if (driver_config%nlevel < 2) then
         call error%set(ERROR_VALIDATION, DRIVER//" needs "// &
                        "keywords.fragmentation.level of 2 or more, and this run asks for "// &
                        int_to_text(driver_config%nlevel)//". A one-body expansion has no "// &
                        "interaction terms: the reference fragment's own energy is all "// &
                        "there would be to report.")
         return
      end if

      ! GMBE's terms are overlapping atom sets carrying inclusion-exclusion
      ! coefficients, not monomer tuples, so "the terms that contain R" has no
      ! definition there: an intersection is part of R and part of something
      ! else at once.
      if (driver_config%allow_overlapping_fragments) then
         call error%set(ERROR_VALIDATION, DRIVER//" is not available with overlapping "// &
                        "fragments (GMBE). Its terms are intersections of primaries "// &
                        "rather than tuples of fragments, so which of them 'contain' "// &
                        "the reference is not defined. Use method MBE.")
         return
      end if

      ! FMO2 keeps every monomer -- each is solved in the field of all the
      ! others, so none can be skipped -- and drops only the pairs without the
      ! reference, which feed back into nothing. Above level two a triple
      ! holding the reference needs the pair of its other two members, and
      ! the field gives no such thing.
      select case (trim(driver_config%expansion_kind))
      case ("mbe")
      case ("fmo")
         if (driver_config%nlevel /= 2) then
            call error%set(ERROR_VALIDATION, DRIVER//" under keywords.fragmentation."// &
                           "method 'fmo' needs level 2 (FMO2), and this run asks for "// &
                           int_to_text(driver_config%nlevel)//". A triple holding the "// &
                           "reference needs the pair of its other two fragments, which the "// &
                           "monomer field does not give, so FMO3 would have to compute "// &
                           "every pair anyway. Set level to 2.")
            return
         end if
      case ("ee-mbe")
         call error%set(ERROR_VALIDATION, DRIVER//" is not available for "// &
                        "keywords.fragmentation.method 'ee-mbe'. Its pair term counts the "// &
                        "point-charge interaction of the two fragments twice, once in each "// &
                        "embedded monomer, so it is a correction and not the pair's "// &
                        "interaction energy. Use method 'fmo' at level 2, or MBE.")
         return
      case ("efmo")
         call error%set(ERROR_VALIDATION, DRIVER//" is not available for "// &
                        "keywords.fragmentation.method 'efmo'. EFMO assembles its own "// &
                        "expansion inside the backend, with the far pairs from effective "// &
                        "fragment potentials, and has no reduced list to run. Use method "// &
                        "'fmo' at level 2, or MBE.")
         return
      case default
         call error%set(ERROR_VALIDATION, DRIVER//" is not available for "// &
                        "keywords.fragmentation.method '"//trim(driver_config%expansion_kind)// &
                        "'. Use method MBE, or 'fmo' at level 2.")
         return
      end select

      ! Each of these takes its own path before the fragment expansion is
      ! reached, and would ignore the driver rather than refuse it.
      select case (driver_config%method_config%method_type)
      case (METHOD_TYPE_EFP2)
         call error%set(ERROR_VALIDATION, DRIVER//" is not available for EFP. "// &
                        "An EFP run sums its own pairwise terms over whole-system "// &
                        "fragments and never reaches the many-body expansion this "// &
                        "driver reduces.")
         return
      case (METHOD_TYPE_SAPT0, METHOD_TYPE_SAPT2)
         call error%set(ERROR_VALIDATION, DRIVER//" is not available for SAPT, which "// &
                        "is already an interaction energy between two monomers and "// &
                        "never reaches the many-body expansion. Run SAPT with driver "// &
                        '"Energy".')
         return
      case default
      end select

      if (driver_config%method_config%neo%active) then
         call error%set(ERROR_VALIDATION, DRIVER//" is not available with keywords.neo. "// &
                        "A quantum proton is solved with every electron of the "// &
                        "system, so a NEO run is never fragmented.")
         return
      end if
   end subroutine check_interaction_energy_support

   subroutine check_composite_support(mqc_config, n_fragments, error)
      !! Refuse, by name, what driver "Composite" would run wrongly or ignore
      type(mqc_config_t), intent(in) :: mqc_config
      integer, intent(in) :: n_fragments
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: why

      if (mqc_config%calc_type /= CALC_TYPE_COMPOSITE) return

      why = ""
      if (mqc_config%method /= METHOD_TYPE_MP2 .or. .not. mqc_config%corr_density_fitting) then
         why = "takes its geometry and frequencies from RI-MP2: set model.method to 'ri-mp2'"
      else if (mqc_config%corr_scs .or. mqc_config%corr_local%enabled) then
         why = "is built on plain RI-MP2, not a spin-scaled or a local one"
      else if (n_fragments > 0) then
         why = "is not implemented for a fragmented system"
      else if (mqc_config%unrestricted .or. mqc_config%restricted_open) then
         why = "is implemented for closed shells only: RI-CCSD(T) has no unrestricted form here"
      else if (.not. mqc_config%corr_freeze_core .or. mqc_config%corr_n_frozen_core >= 0) then
         why = "freezes the ordinary core and adds its correlation as a term of its own "// &
               "(keywords.composite.core_valence): drop keywords.correlation.freeze_core "// &
               "and n_frozen_core"
      else if (mqc_config%cc_triples_set .and. .not. mqc_config%cc_triples) then
         why = "needs the perturbative triples: drop keywords.cc.triples"
      else if (mqc_config%scf_density_fitting .or. mqc_config%scf_cosx) then
         why = "uses an exact Hartree-Fock reference in every basis: drop "// &
               "keywords.scf.density_fitting and keywords.scf.exchange"
      else if (mqc_config%cartesian) then
         why = "uses spherical correlation consistent basis sets: drop model.cartesian"
      else if (allocated(mqc_config%cell)) then
         why = "is not implemented for a periodic cell"
      else if (mqc_config%pcm_enabled) then
         why = "is not implemented with a continuum solvent (keywords.pcm)"
      else if (mqc_config%neo_active) then
         why = "is not implemented with quantum nuclei (keywords.neo)"
      else if (mqc_config%excited_n_states > 0) then
         why = "is a ground state energy: drop keywords.excited_states"
      end if
      if (len(why) == 0 .and. allocated(mqc_config%ecp)) then
         why = "is not implemented with an effective core potential (model.ecp)"
      end if
      if (len(why) == 0 .and. allocated(mqc_config%relativistic)) then
         if (trim(mqc_config%relativistic) /= "none") then
            why = "is not implemented with a relativistic Hamiltonian (model.relativistic)"
         end if
      end if
      if (len(why) > 0) call error%set(ERROR_VALIDATION, 'driver "Composite" '//why)
   end subroutine check_composite_support

   subroutine check_efp_support(driver_config, error)
      !! Refuse a driver the EFP2 run has no answer for
      !!
      !! The EFP path returns before the driver is looked at, so without this a
      !! run asked for a derivative ends successfully with an energy alone.
      !! Called by `config_to_driver` for a deck, and again by the driver and
      !! the session for a configuration built some other way. Silent for every
      !! other method.
      type(driver_config_t), intent(in) :: driver_config
      type(error_t), intent(inout) :: error

      if (driver_config%method_config%method_type /= METHOD_TYPE_EFP2) return
      select case (driver_config%calc_type)
      case (CALC_TYPE_ENERGY, CALC_TYPE_GRADIENT, CALC_TYPE_DYNAMICS, CALC_TYPE_MAKEFP)
         ! MakeFP builds a potential and never asks what the method is.
      case default
         call error%set(ERROR_VALIDATION, "driver '"// &
                        calc_type_to_string(driver_config%calc_type)// &
                        "' is not available for EFP (method 'efp2'), which computes "// &
                        "the interaction energy of rigid fragments and its "// &
                        "gradient. Use driver 'Energy', 'Gradient' or 'Dynamics'.")
      end select
   end subroutine check_efp_support

   subroutine copy_fragment_potentials(mqc_config, driver_config, molecule_index)
      !! The per-fragment potential paths, in fragment order
      !!
      !! Left unallocated when no fragment carries one, so the driver can tell
      !! "not an EFP calculation" from "an EFP calculation whose potentials are
      !! all blank" without a second flag.
      type(mqc_config_t), intent(in) :: mqc_config
      type(driver_config_t), intent(inout) :: driver_config
      integer, intent(in), optional :: molecule_index

      integer :: n, k
      logical :: any_potential

      if (allocated(driver_config%fragment_potentials)) then
         deallocate (driver_config%fragment_potentials)
      end if

      if (present(molecule_index)) then
         if (molecule_index < 1 .or. molecule_index > mqc_config%nmol) return
         n = mqc_config%molecules(molecule_index)%nfrag
         if (n == 0) return
         allocate (driver_config%fragment_potentials(n))
         driver_config%fragment_potentials = ""
         any_potential = .false.
         do k = 1, n
            if (.not. allocated(mqc_config%molecules(molecule_index)%fragments(k)%potential)) cycle
            driver_config%fragment_potentials(k) = &
               mqc_config%molecules(molecule_index)%fragments(k)%potential
            any_potential = .true.
         end do
      else
         n = mqc_config%nfrag
         if (n == 0) return
         allocate (driver_config%fragment_potentials(n))
         driver_config%fragment_potentials = ""
         any_potential = .false.
         do k = 1, n
            if (.not. allocated(mqc_config%fragments(k)%potential)) cycle
            driver_config%fragment_potentials(k) = mqc_config%fragments(k)%potential
            any_potential = .true.
         end do
      end if

      if (.not. any_potential) deallocate (driver_config%fragment_potentials)
   end subroutine copy_fragment_potentials

   pure function fragmentation_allows_overlap(mqc_config) result(yes)
      !! Whether primaries may overlap, derived from `method` alone
      !!
      !! **Two consumers, one derivation.** `config_to_system_geometry` refuses
      !! overlapping fragments on its own path, reading this rather than a deck
      !! flag -- when `method: gmbe` first started deriving the switch, only
      !! the driver got it and a GMBE deck was refused at the door by the
      !! geometry, telling it to set the key the migration had just removed.
      use mqc_fragmentation_method, only: parse_fragmentation_method, &
                                          fragmentation_method_overlapping
      type(mqc_config_t), intent(in) :: mqc_config
      logical :: yes

      integer :: method
      logical :: ok

      yes = .false.
      if (.not. allocated(mqc_config%frag_method)) return
      call parse_fragmentation_method(mqc_config%frag_method, method, ok)
      if (ok) yes = fragmentation_method_overlapping(method)
   end function fragmentation_allows_overlap

   subroutine resolve_fragmentation_method(mqc_config, driver_config, error)
      !! Turn `keywords.fragmentation.method` into the two internal switches
      !!
      !! `expansion_kind` and `allow_overlapping_fragments` are what the driver
      !! and the term builders read; this is the only place either is decided.
      use mqc_fragmentation_method, only: parse_fragmentation_method, &
                                          fragmentation_method_name, &
                                          fragmentation_method_expansion, &
                                          fragmentation_method_overlapping, &
                                          fragmentation_method_implemented, &
                                          fragmentation_method_list
      type(mqc_config_t), intent(in) :: mqc_config
      type(driver_config_t), intent(inout) :: driver_config
      type(error_t), intent(inout), optional :: error
         !! Optional, matching `config_to_driver`. A caller that does not want
         !! to hear about a bad method still gets the derived switches for a
         !! good one, and silently keeps the defaults for a bad one -- which is
         !! what every other refusal in this file does.

      integer :: method
      logical :: ok
      character(len=16) :: derived_kind
      logical :: derived_overlap

      ! Unfragmented runs never name it, and the schema only requires it inside
      ! a `fragmentation` block, so an absent method is not an error here.
      if (.not. allocated(mqc_config%frag_method)) return

      call parse_fragmentation_method(mqc_config%frag_method, method, ok)
      if (.not. ok) then
         if (present(error)) call error%set(ERROR_VALIDATION, &
                                            "Unknown keywords.fragmentation.method: '"// &
                                            trim(mqc_config%frag_method)//"'. Use one of "// &
                                            fragmentation_method_list()//".")
         return
      end if
      if (.not. fragmentation_method_implemented(method)) then
         if (present(error)) call error%set(ERROR_VALIDATION, &
                                            "keywords.fragmentation.method '"// &
                                            fragmentation_method_name(method)//"' is a method this "// &
                                            "program knows the name of and does not implement yet. "// &
                                            "Use one of "//fragmentation_method_list()//".")
         return
      end if

      derived_kind = fragmentation_method_expansion(method)
      derived_overlap = fragmentation_method_overlapping(method)

      driver_config%expansion_kind = derived_kind
      driver_config%allow_overlapping_fragments = derived_overlap
   end subroutine resolve_fragmentation_method

   pure function deck_in_bohr(mqc_config) result(in_bohr)
      !! Whether `schema.units` has the deck's lengths in Bohr; ångström otherwise
      type(mqc_config_t), intent(in) :: mqc_config
      logical :: in_bohr

      in_bohr = .false.
      if (allocated(mqc_config%units)) in_bohr = trim(mqc_config%units) == "bohr"
   end function deck_in_bohr

   subroutine config_to_system_geometry(mqc_config, sys_geom, error, molecule_index)
      !! Convert mqc_config_t geometry to system_geometry_t
      !! For unfragmented calculations (nfrag=0), treats entire system as single unit
      !! For fragmented calculations, currently assumes monomer-based fragmentation
      !! If molecule_index is provided, uses that specific molecule from multi-molecule mode
      type(mqc_config_t), intent(in) :: mqc_config
      type(system_geometry_t), intent(out) :: sys_geom
      type(error_t), intent(out) :: error
      integer, intent(in), optional :: molecule_index  !! Which molecule to use (for multi-molecule mode)

      ! TODO(mqc): `i` is dead here.
      integer :: i
      logical :: use_angstrom

      use_angstrom = .not. deck_in_bohr(mqc_config)

      ! Handle multi-molecule vs single molecule mode
      if (present(molecule_index)) then
         ! Multi-molecule mode: extract specific molecule
         if (molecule_index < 1 .or. molecule_index > mqc_config%nmol) then
            call error%set(ERROR_VALIDATION, "Invalid molecule_index in multi-molecule mode")
            return
         end if
         call molecule_to_system_geometry(mqc_config%molecules(molecule_index), &
                                          sys_geom, use_angstrom, &
                                          fragmentation_allows_overlap(mqc_config), error)
      else
         ! Single molecule mode (backward compatible)
         ! Check if geometry is loaded
         if (mqc_config%geometry%natoms == 0) then
            call error%set(ERROR_VALIDATION, "No geometry loaded in mqc_config")
            return
         end if

         if (mqc_config%nfrag == 0) then
            ! Unfragmented calculation: entire system is one "monomer"
            call geometry_to_system_unfragmented(mqc_config%geometry, sys_geom, use_angstrom)
            sys_geom%charge = mqc_config%charge
            sys_geom%multiplicity = mqc_config%multiplicity
         else
            ! Fragmented calculation with explicit fragments
            call geometry_to_system_fragmented(mqc_config, sys_geom, use_angstrom, error)
            if (error%has_error()) then
               call error%add_context("mqc_config_adapter:config_to_system_geometry")
               return
            end if
         end if
      end if

      ! Set after both branches so it survives either path. A capping convention
      ! belongs to the run rather than to a fragment: every fragment built from
      ! this geometry inherits it, which is what caps a cut bond the same way in
      ! a monomer and in the dimer containing it, so the cap contributions
      ! cancel through the expansion.
      sys_geom%cap_scale = mqc_config%cap_scale

      if (allocated(mqc_config%cell)) then
         call sys_geom%cell%set_from_numbers(mqc_config%cell, &
                                             merge(ANGSTROM_TO_BOHR, 1.0_dp, use_angstrom), error)
      end if

   end subroutine config_to_system_geometry

   subroutine geometry_to_system_unfragmented(geom, sys_geom, use_angstrom)
      !! Convert geometry to system_geometry_t for unfragmented calculation
      !! Treats entire system as a single monomer
      use mqc_geometry, only: geometry_type

      type(geometry_type), intent(in) :: geom
      type(system_geometry_t), intent(out) :: sys_geom
      logical, intent(in) :: use_angstrom

      integer :: i

      ! For unfragmented: n_monomers=1, atoms_per_monomer=natoms
      sys_geom%n_monomers = 1
      sys_geom%atoms_per_monomer = geom%natoms
      sys_geom%total_atoms = geom%natoms

      allocate (sys_geom%element_numbers(sys_geom%total_atoms))
      allocate (sys_geom%coordinates(3, sys_geom%total_atoms))

      ! Convert element symbols to atomic numbers
      do i = 1, sys_geom%total_atoms
         sys_geom%element_numbers(i) = element_symbol_to_number(geom%elements(i))
      end do

      ! Store coordinates (convert to Bohr if needed)
      if (use_angstrom) then
         sys_geom%coordinates = to_bohr(geom%coords)
      else
         sys_geom%coordinates = geom%coords
      end if

   end subroutine geometry_to_system_unfragmented

   subroutine initialize_fragmented_system(nfrag, geom, fragments, charge, multiplicity, &
                                           allow_overlapping, use_angstrom, sys_geom, error)
      !! Shared helper to initialize system_geometry_t for fragmented calculations
      !! Handles fragment allocation, size checking, and overlap validation
      use mqc_geometry, only: geometry_type
      use mqc_config_types, only: input_fragment_t

      integer, intent(in) :: nfrag
      type(geometry_type), intent(in) :: geom
      type(input_fragment_t), intent(in) :: fragments(:)
      integer, intent(in) :: charge, multiplicity
      logical, intent(in) :: allow_overlapping
      logical, intent(in) :: use_angstrom
      type(system_geometry_t), intent(out) :: sys_geom
      type(error_t), intent(out) :: error

      integer :: i, j, atoms_in_first_frag, max_frag_size
      logical :: all_same_size

      ! Set up basic system geometry
      sys_geom%n_monomers = nfrag
      sys_geom%total_atoms = geom%natoms
      sys_geom%charge = charge
      sys_geom%multiplicity = multiplicity

      ! Allocate fragment info arrays
      allocate (sys_geom%fragment_sizes(nfrag))
      allocate (sys_geom%fragment_charges(nfrag))
      allocate (sys_geom%fragment_multiplicities(nfrag))

      ! Get fragment sizes
      max_frag_size = 0
      atoms_in_first_frag = size(fragments(1)%indices)
      all_same_size = .true.

      do i = 1, nfrag
         sys_geom%fragment_sizes(i) = size(fragments(i)%indices)
         sys_geom%fragment_charges(i) = fragments(i)%charge
         sys_geom%fragment_multiplicities(i) = fragments(i)%multiplicity
         max_frag_size = max(max_frag_size, sys_geom%fragment_sizes(i))
         if (sys_geom%fragment_sizes(i) /= atoms_in_first_frag) then
            all_same_size = .false.
         end if
      end do

      ! Allocate fragment_atoms array
      allocate (sys_geom%fragment_atoms(max_frag_size, nfrag))
      sys_geom%fragment_atoms = -1  ! Initialize with invalid index

      ! Store fragment atom indices (0-indexed from input file)
      do i = 1, nfrag
         do j = 1, sys_geom%fragment_sizes(i)
            sys_geom%fragment_atoms(j, i) = fragments(i)%indices(j)
         end do
      end do

      ! Check for overlapping fragments if not allowed
      if (.not. allow_overlapping) then
         call check_fragment_overlap(fragments, nfrag, error)
         if (error%has_error()) then
            call error%add_context("mqc_config_adapter:geometry_to_system_fragmented")
            return
         end if
      end if

      ! Set atoms_per_monomer: use common size if identical, else 0
      if (all_same_size) then
         sys_geom%atoms_per_monomer = atoms_in_first_frag
      else
         sys_geom%atoms_per_monomer = 0  ! Signal variable-sized fragments
      end if

      allocate (sys_geom%element_numbers(sys_geom%total_atoms))
      allocate (sys_geom%coordinates(3, sys_geom%total_atoms))

      ! Convert element symbols to atomic numbers
      do i = 1, sys_geom%total_atoms
         sys_geom%element_numbers(i) = element_symbol_to_number(geom%elements(i))
      end do

      ! Store coordinates (convert to Bohr if needed)
      if (use_angstrom) then
         sys_geom%coordinates = to_bohr(geom%coords)
      else
         sys_geom%coordinates = geom%coords
      end if

   end subroutine initialize_fragmented_system

   subroutine geometry_to_system_fragmented(mqc_config, sys_geom, use_angstrom, error)
      !! Convert geometry to system_geometry_t for fragmented calculation
      !! Supports both identical and variable-sized fragments
      type(mqc_config_t), intent(in) :: mqc_config
      type(system_geometry_t), intent(out) :: sys_geom
      logical, intent(in) :: use_angstrom
      type(error_t), intent(out) :: error

      call initialize_fragmented_system(mqc_config%nfrag, mqc_config%geometry, mqc_config%fragments, &
                                        mqc_config%charge, mqc_config%multiplicity, &
                                        fragmentation_allows_overlap(mqc_config), use_angstrom, &
                                        sys_geom, error)

   end subroutine geometry_to_system_fragmented

   subroutine molecule_to_system_geometry(mol, sys_geom, use_angstrom, allow_overlapping, error)
      !! Convert a molecule_t to system_geometry_t
      !! Handles both unfragmented (nfrag=0) and fragmented molecules
      use mqc_config_types, only: molecule_t

      type(molecule_t), intent(in) :: mol
      type(system_geometry_t), intent(out) :: sys_geom
      logical, intent(in) :: use_angstrom
      type(error_t), intent(out) :: error
      logical, intent(in) :: allow_overlapping

      ! Check if geometry is loaded
      if (mol%geometry%natoms == 0) then
         call error%set(ERROR_VALIDATION, "No geometry loaded in molecule")
         return
      end if

      if (mol%nfrag == 0) then
         ! Unfragmented molecule
         call geometry_to_system_unfragmented(mol%geometry, sys_geom, use_angstrom)
         sys_geom%charge = mol%charge
         sys_geom%multiplicity = mol%multiplicity
      else
         ! Fragmented molecule
         call initialize_fragmented_system(mol%nfrag, mol%geometry, mol%fragments, &
                                           mol%charge, mol%multiplicity, &
                                           allow_overlapping, use_angstrom, &
                                           sys_geom, error)
      end if

   end subroutine molecule_to_system_geometry

   function get_logger_level(level_string) result(level_int)
      !! Convert string log level to integer value
      !! This function uses the pic_logger constants
      use pic_logger, only: debug_level, verbose_level, large_info_level, info_level, &
                            performance_level, warning_level, error_level, knowledge_level
      character(len=*), intent(in) :: level_string
      integer :: level_int

      select case (trim(adjustl(level_string)))
      case ("debug", "Debug", "DEBUG")
         level_int = debug_level
      case ("verbose", "Verbose", "VERBOSE")
         level_int = verbose_level
      case ("large_info", "Large_Info", "LARGE_INFO")
         level_int = large_info_level
      case ("info", "Info", "INFO")
         level_int = info_level
      case ("performance", "Performance", "PERFORMANCE")
         level_int = performance_level
      case ("warning", "Warning", "WARNING")
         level_int = warning_level
      case ("error", "Error", "ERROR")
         level_int = error_level
      case ("knowledge", "Knowledge", "KNOWLEDGE")
         level_int = knowledge_level
      case default
         ! Default to info level if unknown
         call logger%warning("Unknown log level string: "//level_string//". Defaulting to INFO level.")
         level_int = info_level
      end select
   end function get_logger_level

   subroutine check_fragment_overlap(fragments, nfrag, error)
      !! Check if any atoms appear in multiple fragments
      ! TODO(mqc): every pair of fragments against every pair of their atoms,
      ! so `O(nfrag^2 * natoms_per_frag^2)` and not the `O(nfrag *
      ! natoms_per_frag^2)` this used to claim. A single pass marking each atom
      ! with the fragment that owns it is linear in the atom count.
      use mqc_config_types, only: input_fragment_t
      use pic_io, only: to_char

      type(input_fragment_t), intent(in) :: fragments(:)
      integer, intent(in) :: nfrag
      type(error_t), intent(out) :: error

      integer :: i, j, k, l
      integer :: atom_i, atom_j

      ! Compare each pair of fragments
      do i = 1, nfrag - 1
         do j = i + 1, nfrag
            ! Compare atoms in fragment i with atoms in fragment j
            do k = 1, size(fragments(i)%indices)
               atom_i = fragments(i)%indices(k)
               do l = 1, size(fragments(j)%indices)
                  atom_j = fragments(j)%indices(l)
                  if (atom_i == atom_j) then
                     ! Found overlapping atom
                    call error%set(ERROR_VALIDATION, "Overlapping fragments detected: fragments "//to_char(i)//" and "// &
                                    to_char(j)//" both contain atom "//to_char(atom_i)// &
                                    ". Set allow_overlapping_fragments = true to allow this.")
                     return
                  end if
               end do
            end do
         end do
      end do

   end subroutine check_fragment_overlap

end module mqc_config_adapter
