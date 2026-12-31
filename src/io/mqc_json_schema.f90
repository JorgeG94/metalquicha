!! Schema validation for MQC JSON input decks
module mqc_json_schema
   !! Checks a deck against the input schema before anything reads it.
   !!
   !! The reader's `optional_*` accessors leave a component alone when a key is
   !! absent, so a key it does not recognise is indistinguishable from a key
   !! nobody wrote -- `"maxiter"` misspelled as `"max_iter"` would run the
   !! default silently. Rejecting unknown keys is the only way to tell the two
   !! apart, and it needs the `json_core`/`json_value` interface rather than
   !! `json_file`: the latter reaches a value by path and has no way to ask an
   !! object what keys it actually has.
   !!
   !! What is checked:
   !!
   !!   * every key, at every level, is one the schema defines
   !!   * required keys are present
   !!   * the parallel fragment lists have matching lengths
   !!   * fragment charges sum to the molecular charge
   !!   * `properties` is an object, and so is each request in it but `density`,
   !!     which is a string
   !!   * every other block is an object too
   !!   * every list is a list, and its entries are of the type it holds
   !!
   !! What is not: the types of single values, and ranges. The reader reports those
   !! where it reads them, with the value in hand.
   use pic_types, only: dp
   use mqc_error, only: error_t, ERROR_VALIDATION
   use json_module, only: json_file, json_core, json_value, json_object, json_string, &
                          json_logical, json_array, json_integer, json_real, json_null
   use mqc_string_utils, only: int_to_text
   implicit none
   private

   public :: ensure_valid_json  !! Reject a deck the schema does not describe
   public :: json_type_name     !! A JSON type, as a message names it
   public :: json_type_fits     !! Whether a value can stand where a type is wanted

   integer, parameter :: MAX_KEYS = 40
      !! Widest allow-list below, which is `optimization_keys` at 35; raising it
      !! is the only cost of a new key. `allow` checks it rather than trusting
      !! this comment.

   integer, parameter :: MAX_MINIMAL_BASIS_NAME = 64
      !! Longest `properties.bonding_analysis.minimal_basis`, which is a file
      !! stem and is carried in a field of this length.

   type :: key_set_t
      !! The keys one object may contain, and which of them it must
      character(len=32) :: allowed(MAX_KEYS) = ""
      integer :: n_allowed = 0
      character(len=32) :: required(MAX_KEYS) = ""
      integer :: n_required = 0
   end type key_set_t

contains

   subroutine ensure_valid_json(json, error, settings_only)
      !! Validate a loaded deck, setting `error` on the first problem found
      !!
      !! Reports one problem rather than all of them.
      !!
      !! `settings_only` validates a document that describes what to compute
      !! but not what to compute it on -- the form that crosses to the workers
      !! when the system arrives by another route. It relaxes exactly one
      !! thing, the requirement that molecules be present; every other key is
      !! held to the same spelling and the same shape.
      type(json_file), intent(inout) :: json
      type(error_t), intent(inout) :: error
      logical, intent(in), optional :: settings_only

      type(json_core) :: core
      type(json_value), pointer :: root
      logical :: settings

      settings = .false.
      if (present(settings_only)) settings = settings_only

      call json%get_core(core)
      call json%get(root)
      if (.not. associated(root)) then
         call error%set(ERROR_VALIDATION, "Input file contains no JSON document")
         return
      end if

      call check_object(core, root, "", root_keys(settings), error)
      if (error%has_error()) return

      call check_child_object(core, root, "schema", schema_keys(), error)
      if (error%has_error()) return
      call check_child_object(core, root, "model", model_keys(), error)
      if (error%has_error()) return
      call check_child_object(core, root, "system", system_keys(), error)

      call check_properties_is_object(core, root, error)
      if (error%has_error()) return
      call check_child_object(core, root, "properties", properties_keys(), error)
      call check_property_requests(core, root, error)
      if (error%has_error()) return
      call check_grandchild_object(core, root, "properties", "fukui", &
                                   fukui_keys(), error)
      if (error%has_error()) return
      call check_fukui_scf_object(core, root, error)
      if (error%has_error()) return
      call check_fukui_population(core, root, error)
      if (error%has_error()) return
      call check_grandchild_object(core, root, "properties", "charges", &
                                   charges_keys(), error)
      call check_charges_scheme(core, root, error)
      if (error%has_error()) return
      call check_grandchild_object(core, root, "properties", "bond_orders", &
                                   bond_orders_keys(), error)
      call check_grandchild_object(core, root, "properties", "natural_orbitals", &
                                   natural_orbitals_keys(), error)
      call check_grandchild_object(core, root, "properties", "intrinsic_orbitals", &
                                   intrinsic_orbitals_keys(), error)
      call check_bond_orders(core, root, error)
      call check_grandchild_object(core, root, "properties", "raman", raman_keys(), error)
      call check_grandchild_object(core, root, "properties", "nmr", nmr_keys(), error)
      call check_grandchild_object(core, root, "properties", "spin_spin_coupling", &
                                   spin_spin_coupling_keys(), error)
      call check_grandchild_object(core, root, "properties", "polarizability", &
                                   polarizability_keys(), error)
      call check_grandchild_object(core, root, "properties", "electric_field_gradient", &
                                   electric_field_gradient_keys(), error)
      call check_grandchild_object(core, root, "properties", "bonding_analysis", &
                                   bonding_analysis_keys(), error)
      call check_bonding_analysis(core, root, error)
      call check_fragmentation_method(core, root, error)
      if (error%has_error()) return
      call check_fukui_guess(core, root, error)
      call check_ecp_supported(core, root, error)
      if (error%has_error()) return
      call check_relativistic(core, root, error)
      if (error%has_error()) return
      call check_grandchild_object(core, root, "system", "logger", logger_keys(), error)
      if (error%has_error()) return

      call check_child_object(core, root, "keywords", keywords_keys(), error)
      if (error%has_error()) return
      call check_keyword_lists(core, root, error)
      if (error%has_error()) return
      call check_grandchild_object(core, root, "keywords", "scf", scf_keys(), error)
      if (error%has_error()) return
      call check_grandchild_object(core, root, "keywords", "correlation", &
                                   correlation_keys(), error)
      if (error%has_error()) return
      call check_grandchild_object(core, root, "keywords", "efp", efp_keys(), error)
      if (error%has_error()) return
      call check_grandchild_object(core, root, "keywords", "neo", neo_keys(), error)
      if (error%has_error()) return
      call check_grandchild_object(core, root, "keywords", "efmo", efmo_keys(), error)
      if (error%has_error()) return
      call check_grandchild_object(core, root, "keywords", "dft", dft_keys(), error)
      if (error%has_error()) return
      call check_grandchild_object(core, root, "keywords", "pcm", pcm_keys(), error)
      if (error%has_error()) return
      call check_grandchild_object(core, root, "keywords", "guess", guess_keys(), error)
      if (error%has_error()) return
      call validate_guess_group(core, root, error)
      if (error%has_error()) return
      call check_grandchild_object(core, root, "keywords", "cc", cc_keys(), error)
      if (error%has_error()) return
      call check_grandchild_object(core, root, "keywords", "mcscf", mcscf_keys(), error)
      if (error%has_error()) return
      call check_avas_group(core, root, error)
      call check_ormas_group(core, root, error)
      call check_local_correlation(core, root, error)
      call check_valence_choice(core, root, error)
      if (error%has_error()) return
      call check_grandchild_object(core, root, "keywords", "hessian", hessian_keys(), error)
      if (error%has_error()) return
      call check_grandchild_object(core, root, "keywords", "excited_states", &
                                   excited_states_keys(), error)
      if (error%has_error()) return
      call check_grandchild_object(core, root, "keywords", "aimd", aimd_keys(), error)
      if (error%has_error()) return
      call check_grandchild_object(core, root, "keywords", "optimization", &
                                   optimization_keys(), error)
      if (error%has_error()) return
      call check_grandchild_object(core, root, "keywords", "composite", composite_keys(), error)
      if (error%has_error()) return
      call check_grandchild_object(core, root, "keywords", "xtb", xtb_keys(), error)
      if (error%has_error()) return
      call check_grandchild_object(core, root, "keywords", "fragmentation", &
                                   fragmentation_keys(), error)
      if (error%has_error()) return
      call check_cutoffs(core, root, error)
      if (error%has_error()) return

      call check_molecules(core, root, error)
   end subroutine ensure_valid_json

   ! ==========================================================================
   !  The schema -- one function per object
   ! ==========================================================================

   function root_keys(settings_only) result(keys)
      logical, intent(in) :: settings_only
      type(key_set_t) :: keys
      call allow(keys, "schema")
      call allow(keys, "model")
      call allow(keys, "driver")
      call allow(keys, "backend")
      call allow(keys, "molecules")
      call allow(keys, "keywords")
      call allow(keys, "properties")
      call allow(keys, "system")
      call allow(keys, "title")
      call require(keys, "schema")
      call require(keys, "model")
      call require(keys, "driver")
      ! Still *allowed* when settings-only, so a document that carries one gets
      ! the reader's explanation of why it will not be used rather than a bare
      ! "unknown key: molecules", which would read as the opposite problem.
      if (.not. settings_only) call require(keys, "molecules")
   end function root_keys

   function schema_keys() result(keys)
      type(key_set_t) :: keys
      call allow(keys, "name")
      call allow(keys, "version")
      call allow(keys, "index_base")
      call allow(keys, "units")
      call require(keys, "name")
      call require(keys, "version")
   end function schema_keys

   function model_keys() result(keys)
      type(key_set_t) :: keys
      call allow(keys, "method")
      call allow(keys, "basis")
      call allow(keys, "ecp")
      call allow(keys, "relativistic")
      call allow(keys, "aux_basis")
      call allow(keys, "functional")
      call allow(keys, "cartesian")
      ! Here rather than under `keywords.scf`: an unrestricted reference is a
      ! different wavefunction, not a different route to the same one, so it
      ! belongs with `method` and `functional`. `check_object` tells a deck
      ! using the old spelling where it went.
      call allow(keys, "unrestricted")
      call allow(keys, "restricted_open")
      call require(keys, "method")
   end function model_keys

   function system_keys() result(keys)
      type(key_set_t) :: keys
      call allow(keys, "logger")
      call allow(keys, "memory_gb")
      call allow(keys, "gpu")
      call allow(keys, "skip_json_output")
      call allow(keys, "unchecked_input")
      call allow(keys, "checkpoint")
      call allow(keys, "fragment_breakdown")
   end function system_keys

   function logger_keys() result(keys)
      type(key_set_t) :: keys
      call allow(keys, "level")
   end function logger_keys

   function keywords_keys() result(keys)
      type(key_set_t) :: keys
      call allow(keys, "scf")
      call allow(keys, "hessian")
      call allow(keys, "excited_states")
      call allow(keys, "aimd")
      call allow(keys, "optimization")
      call allow(keys, "composite")
      call allow(keys, "fragmentation")
      call allow(keys, "xtb")
      call allow(keys, "correlation")
      call allow(keys, "cc")
      call allow(keys, "efp")
      call allow(keys, "efmo")
      call allow(keys, "neo")
      call allow(keys, "mcscf")
      call allow(keys, "dft")
      call allow(keys, "pcm")
      call allow(keys, "guess")
   end function keywords_keys

   function properties_keys() result(keys)
      !! Things to report once the wave function exists
      !!
      !! Beside `keywords` rather than inside it: `keywords` say how to compute
      !! the wave function and change the number that comes out, `properties`
      !! ask for something further to be done with it and change nothing about
      !! the energy. A bonding analysis is one of the latter, which is why
      !! `driver` stays "energy".
      type(key_set_t) :: keys
      call allow(keys, "bonding_analysis")
      call allow(keys, "fukui")
      call allow(keys, "charges")
      call allow(keys, "bond_orders")
      call allow(keys, "nmr")
      call allow(keys, "natural_orbitals")
      call allow(keys, "intrinsic_orbitals")
      call allow(keys, "density")
      call allow(keys, "raman")
      call allow(keys, "spin_spin_coupling")
      call allow(keys, "polarizability")
      call allow(keys, "electric_field_gradient")
   end function properties_keys

   function nmr_keys() result(keys)
      !! Settings for the nuclear magnetic shieldings
      !!
      !! The object is the request. `probes` lists points with no nucleus at
      !! which to take the shielding too.
      type(key_set_t) :: keys
      call allow(keys, "probes")
   end function nmr_keys

   function spin_spin_coupling_keys() result(keys)
      !! Settings for the spin-spin couplings
      !!
      !! The object is the request. `terms` names which of the four
      !! contributions to compute; without it, all of them.
      type(key_set_t) :: keys
      call allow(keys, "terms")
   end function spin_spin_coupling_keys

   function electric_field_gradient_keys() result(keys)
      !! Settings for the electric field gradients: none, the object is the
      !! request
      type(key_set_t) :: keys
      keys%n_allowed = 0
   end function electric_field_gradient_keys

   function polarizability_keys() result(keys)
      !! Settings for the static polarizability: none, the object is the request
      type(key_set_t) :: keys
      keys%n_allowed = 0
   end function polarizability_keys

   function raman_keys() result(keys)
      !! Settings for the Raman activities
      !!
      !! The object is the request, as `charges` is, and belongs to a Hessian
      !! run, which the reader checks. `method` chooses the route to the
      !! polarizability derivatives.
      type(key_set_t) :: keys
      call allow(keys, "method")
   end function raman_keys

   function fukui_keys() result(keys)
      !! Settings for the Fukui index analysis
      !!
      !! `population` defaults to Hirshfeld, whose weights depend on the
      !! geometry alone and so divide the neutral and both ions by one
      !! partition; CHELPG fits each state separately and its differences can
      !! come out negative, and Mulliken is basis-set dependent to the point of
      !! changing which site ranks first. The scheme is echoed in the report
      !! and the JSON either way.
      type(key_set_t) :: keys
      call allow(keys, "population")
      ! Which starting density each ion gets: "neutral" or "independent". A
      ! sibling of `scf` and not a key inside it, because `scf.guess` is a
      ! different question -- how a density is built when it starts from
      ! nothing.
      call allow(keys, "guess")
      ! The ions are their own SCF problem, configured with the same key
      ! spellings `keywords.scf` uses.
      call allow(keys, "scf")
   end function fukui_keys

   function fukui_scf_keys() result(keys)
      !! `properties.fukui.scf`: how the deltaSCF ions converge
      !!
      !! Every key here is spelled exactly as its `keywords.scf` counterpart,
      !! and each is *seeded* from that counterpart before the deck is read --
      !! so naming none of them leaves the ions converging the way the neutral
      !! did, and naming one changes only that one.
      !!
      !! `inherit_scf` is the exception, and the only key here without a
      !! `keywords.scf` twin: false drops the seed, so unnamed keys fall back
      !! to the type defaults rather than to the neutral's settings.
      !!
      !! No `basis`, `density_fitting` or `unrestricted`: the density
      !! difference is taken over the neutral's own basis functions by
      !! construction, and an ion disagreeing with the neutral about the
      !! Hamiltonian would give a difference between two different calculations
      !! rather than a Fukui index.
      type(key_set_t) :: keys
      call allow(keys, "inherit_scf")
      call allow(keys, "maxiter")
      call allow(keys, "tolerance")
      call allow(keys, "density_tolerance")
      call allow(keys, "gradient_tolerance")
      call allow(keys, "convergence_metric")
      call allow(keys, "linear_dependence_threshold")
      call allow(keys, "level_shift")
      call allow(keys, "diis")
      call allow(keys, "diis_size")
      call allow(keys, "accelerator")
      call allow(keys, "incremental_fock")
      call allow(keys, "allow_crap_scf")
      call allow(keys, "guess")
   end function fukui_scf_keys

   function charges_keys() result(keys)
      !! Settings for the atomic partial charges
      !!
      !! `scheme` defaults to Mulliken, the opposite of the Fukui default: a
      !! charge asked for on its own is usually wanted as the cheap population
      !! number, one trace against an overlap that already exists, where CHELPG
      !! costs an ESP evaluation on a few thousand points.
      type(key_set_t) :: keys
      call allow(keys, "scheme")
   end function charges_keys

   function intrinsic_orbitals_keys() result(keys)
      !! `properties.intrinsic_orbitals`: the object is the request
      type(key_set_t) :: keys
      call allow(keys, "exponent")
   end function intrinsic_orbitals_keys

   function natural_orbitals_keys() result(keys)
      !! `properties.natural_orbitals`: the object is the request and takes no
      !! settings, so anything inside it is a typo
      type(key_set_t) :: keys
   end function natural_orbitals_keys

   function bond_orders_keys() result(keys)
      !! Settings for the bond orders over the converged density
      !!
      !! Shaped like `charges`: the OBJECT is the request and `scheme` only
      !! says which definition. There is one scheme today and the key exists
      !! anyway, because a bond order without the name of its scheme is not a
      !! number anyone can compare against another program.
      type(key_set_t) :: keys
      call allow(keys, "scheme")
   end function bond_orders_keys

   function bonding_analysis_keys() result(keys)
      !! Settings for the quasi-atomic bonding analysis
      !!
      !! An object rather than a bare string, shaped like `keywords.guess`: a
      !! named choice in `type`, with settings beside it.
      type(key_set_t) :: keys
      call allow(keys, "type")
      call allow(keys, "energy_threshold")
      call allow(keys, "energy_decomposition")
      call allow(keys, "no_sharing")
      call allow(keys, "no_sharing_ci")
      call allow(keys, "minimal_basis")
      call allow(keys, "adaptation_split")
      call allow(keys, "free_atom")
      call allow(keys, "atom_charges")
      call allow(keys, "restrict_localization")
      call allow(keys, "orientation_max_sweeps")
      call allow(keys, "cube")
      call allow(keys, "molden")
      call require(keys, "type")
   end function bonding_analysis_keys

   function cube_keys() result(keys)
      !! Gaussian cube output of the quasi-atomic orbitals
      !!
      !! `properties.bonding_analysis.cube`. Every key is optional: an empty
      !! object asks for the occupied orbitals on the default grid.
      type(key_set_t) :: keys
      call allow(keys, "orbitals")
      call allow(keys, "single_file")
      call allow(keys, "spacing")
      call allow(keys, "margin")
      call allow(keys, "prefix")
   end function cube_keys

   function avas_keys() result(keys)
      !! Choosing the active space by atomic orbital character
      !!
      !! `orbitals` is a list of labels like `["N 2s", "N 2p"]`, and required.
      type(key_set_t) :: keys
      call allow(keys, "orbitals")
      call allow(keys, "threshold")
      call require(keys, "orbitals")
   end function avas_keys

   function guess_keys() result(keys)
      type(key_set_t) :: keys
      call allow(keys, "type")
      call allow(keys, "subscf")
   end function guess_keys

   function subscf_keys() result(keys)
      !! Only meaningful under `type: basis_set_projection`, which
      !! `validate_guess_group` enforces -- a `subscf` block beside any other
      !! guess would be read, validated and then silently ignored.
      type(key_set_t) :: keys
      call allow(keys, "steps")
   end function subscf_keys

   function guess_step_keys() result(keys)
      type(key_set_t) :: keys
      call allow(keys, "basis")
      call allow(keys, "maxiter")
      call allow(keys, "tolerance")
      call require(keys, "basis")
   end function guess_step_keys

   function scf_keys() result(keys)
      type(key_set_t) :: keys
      call allow(keys, "maxiter")
      call allow(keys, "tolerance")
      call allow(keys, "density_tolerance")
      call allow(keys, "gradient_tolerance")
      ! Which measure decides the SCF has stopped: "standard" (the default --
      ! energy and commutator together, as before this key existed), "energy",
      ! "commutator" (aliases "diis" and "gradient", all three naming FDS-SDF),
      ! or "density". `tolerance` is read in the units of whichever is chosen.
      call allow(keys, "convergence_metric")
      call allow(keys, "linear_dependence_threshold")
      call allow(keys, "guess")
      call allow(keys, "allow_crap_scf")
      call allow(keys, "density_fitting")
      ! How the exchange matrix is built: "exact" or "cosx".
      call allow(keys, "exchange")
      call allow(keys, "cosx_grid")
      call allow(keys, "cosx_final_grid")
      call allow(keys, "level_shift")
      call allow(keys, "diis")
      call allow(keys, "diis_size")
      call allow(keys, "accelerator")
      call allow(keys, "eri_path")
      call allow(keys, "incremental_fock")
      ! Whether the converged solution is a minimum, and the two knobs on the
      ! eigensolve that decides. Here rather than under `properties` because it
      ! is a statement about the reference itself and not a quantity derived
      ! from it.
      call allow(keys, "stability")
      call allow(keys, "stability_tolerance")
      call allow(keys, "stability_maxiter")
      ! How the SCF itself is converged: by DIIS throughout, or by DIIS until
      ! the commutator falls below `soscf_start` and then by trust-region
      ! Newton on the orbital rotations.
      call allow(keys, "second_order")
      call allow(keys, "soscf_start")
      ! Or by DIIS until the commutator falls below `gdm_start` and then by
      ! geometric direct minimisation.
      call allow(keys, "gdm")
      call allow(keys, "gdm_start")
      call allow(keys, "gdm_max_rotation")
   end function scf_keys

   function efp_keys() result(keys)
      !! MAKEFP settings, deliberately not under "scf"
      !!
      !! Everything here belongs to a stage after the SCF. The SCF a potential
      !! runs already reads `keywords.scf.tolerance` and
      !! `keywords.scf.density_tolerance`; spelling either again here would give
      !! a deck two ways to set one number and this validator no way to object,
      !! since both would be keys it knows.
      type(key_set_t) :: keys
      call allow(keys, "dynamic_tolerance")
      call allow(keys, "dynamic_maxiter")
      call allow(keys, "allow_crap_response")
      call allow(keys, "response_batch")
      call allow(keys, "response")
      call allow(keys, "vdw_scale")
      call allow(keys, "dispersion")
   end function efp_keys

   function efmo_keys() result(keys)
      !! EFMO settings that are not a property of the partition
      !!
      !! `rcut` is deliberately NOT here: it decides which pairs are solved
      !! quantum mechanically, which is a fragmentation decision and sits beside
      !! `resppc` in `keywords.fragmentation`. What belongs here is what EFMO
      !! does with the pairs once split.
      type(key_set_t) :: keys
      call allow(keys, "charge_transfer")
      call allow(keys, "induction_damping")
   end function efmo_keys

   function neo_keys() result(keys)
      !! Quantum nuclei: which, and in what basis
      type(key_set_t) :: keys
      call allow(keys, "quantum_nuclei")
      call allow(keys, "nuclear_basis")
      call allow(keys, "epc")
   end function neo_keys

   function correlation_keys() result(keys)
      !! Post-Hartree-Fock settings, deliberately not under "scf"
      !!
      !! The reference and the correlation treatment are configured apart
      !! because they can disagree: a density-fitted Hartree-Fock followed by a
      !! conventional MP2 is a combination someone will ask for, and one
      !! `density_fitting` shared between them could not express it.
      !!
      !! `aux_basis` is the correlation step's own fitting set, for a run whose
      !! reference is fitted with a different one. Left out, both use
      !! `model.aux_basis`.
      type(key_set_t) :: keys
      call allow(keys, "aux_basis")
      call allow(keys, "local")
      call allow(keys, "freeze_core")
      call allow(keys, "n_frozen_core")
      call allow(keys, "density_fitting")
      call allow(keys, "scs")
      call allow(keys, "scs_ss")
      call allow(keys, "scs_os")
      call allow(keys, "cabs_basis")
      call allow(keys, "f12_exponent")
   end function correlation_keys

   function local_correlation_keys() result(keys)
      !! `keywords.correlation.local`: how a DLPNO-MP2 energy is truncated
      type(key_set_t) :: keys
      call allow(keys, "accuracy")
      call allow(keys, "localization")
      call allow(keys, "pno_threshold")
      call allow(keys, "domain_threshold")
      call allow(keys, "fitting_threshold")
      call allow(keys, "pair_threshold")
      call allow(keys, "pair_overlap_threshold")
      call allow(keys, "fock_threshold")
      call allow(keys, "integral_threshold")
      call allow(keys, "convergence")
      call allow(keys, "max_iter")
   end function local_correlation_keys

   function dft_keys() result(keys)
      !! The integration grid, which is the only thing DFT adds to an SCF
      !!
      !! The functional is `model.functional`, not a keyword: it names the method
      !! as much as the basis does. These are the quadrature it is integrated on.
      type(key_set_t) :: keys
      call allow(keys, "grid_level")
      call allow(keys, "nlc_grid_level")
      call allow(keys, "radial_points")
      call allow(keys, "angular_points")
      call allow(keys, "screening_tolerance")
      call allow(keys, "small_rho_cutoff")
      call allow(keys, "block_size")
      ! Not quadrature, and the exception to the comment above: the empirical
      ! dispersion correction is a term added to the energy, but it is chosen
      ! per calculation rather than named by the method, so it is a keyword and
      ! not part of `model.functional`.
      call allow(keys, "dispersion")
   end function dft_keys

   function pcm_keys() result(keys)
      !! The polarizable continuum: the cavity, the solvent, and the charge solve
      !!
      !! Separate from `xtb`, which configures tblite's own CPCM. Two continuum
      !! implementations with different cavities should not share one keyword.
      type(key_set_t) :: keys
      call allow(keys, "method")
      call allow(keys, "correlation")
      call allow(keys, "dielectric")
      call allow(keys, "angular_points")
      call allow(keys, "radii_scale")
      call allow(keys, "zeta")
      call allow(keys, "tolerance")
      call allow(keys, "max_iter")
   end function pcm_keys

   function cc_keys() result(keys)
      !! Coupled-cluster settings, separate from "correlation"
      !!
      !! `correlation` holds what every post-Hartree-Fock method shares -- the
      !! frozen core, the fitting, the auxiliary basis. These are the ones only
      !! an iterative method has. `triples` is here as an override; ordinarily
      !! the method name settles it, since "ccsd" and "ccsd(t)" are separate
      !! method types rather than one type with a flag.
      type(key_set_t) :: keys
      call allow(keys, "maxiter")
      call allow(keys, "tolerance")
      call allow(keys, "triples")
      call allow(keys, "diis")
      call allow(keys, "diis_size")
      call allow(keys, "spin_adapted")
      call allow(keys, "f12_variant")
   end function cc_keys

   function ormas_keys() result(keys)
      !! Cutting the active space into subspaces with occupation windows
      !!
      !! All three are required and all three are lists of the same length:
      !! where each subspace starts, and the fewest and most electrons it may
      !! hold.
      type(key_set_t) :: keys
      call allow(keys, "subspaces")
      call allow(keys, "min_electrons")
      call allow(keys, "max_electrons")
      call require(keys, "subspaces")
      call require(keys, "min_electrons")
      call require(keys, "max_electrons")
   end function ormas_keys

   function ormas_lone_pair_keys() result(keys)
      !! The partition the molecule's lone pairs make, in place of the lists
      type(key_set_t) :: keys
      call allow(keys, "lone_pair_holes")
      call allow(keys, "lone_pairs")
      call allow(keys, "lone_pair_partition")
      call allow(keys, "coupled_steps")
      call require(keys, "lone_pair_holes")
   end function ormas_lone_pair_keys

   function mcscf_keys() result(keys)
      !! The active space, and how hard to work at it
      !!
      !! **Only what the backend actually acts on is listed.** `pt2` takes
      !! "nevpt2"; the reader refuses CASPT2 and the other NEVPT2 variants by
      !! name, and the shift keys `mcscf_config_t` carries for CASPT2 stay off
      !! the list. `n_states`/`weights`
      !! select a state-averaged CASSCF (see `run_czt_mcscf` for what it is
      !! refused with). `gradient_roots` names which of those states a
      !! Gradient driver's fused multi-root gradient builds; default is
      !! every state. `nac_pairs` names explicit state pairs a Gradient
      !! driver's nonadiabatic coupling builds; no default -- opt-in only.
      !!
      !! `max_micro_iter` and a CI threshold are absent because neither routine
      !! underneath takes them: the macro loop pins its CASCI at 1e-11, so the
      !! orbital gradient it differentiates is not contaminated by a loose CI.
      type(key_set_t) :: keys
      call allow(keys, "avas")
      call allow(keys, "ormas")
      call allow(keys, "full_valence")
      call allow(keys, "n_active_electrons")
      call allow(keys, "n_active_orbitals")
      call allow(keys, "n_inactive_orbitals")
      call allow(keys, "optimize_orbitals")
      call allow(keys, "freeze_core")
      call allow(keys, "n_frozen_core")
      call allow(keys, "checkpoint")
      call allow(keys, "max_macro_iter")
      call allow(keys, "orbital_convergence")
      call allow(keys, "n_states")
      call allow(keys, "weights")
      call allow(keys, "gradient_roots")
      call allow(keys, "nac_pairs")
      call allow(keys, "pt2")
   end function mcscf_keys

   function hessian_keys() result(keys)
      type(key_set_t) :: keys
      ! Both spellings of the displacement are accepted.
      call allow(keys, "finite_difference_displacement")
      call allow(keys, "displacement")
      call allow(keys, "temperature")
      call allow(keys, "pressure")
      call allow(keys, "response_tolerance")
      call allow(keys, "response_max_iter")
      call allow(keys, "response_batch")
      call allow(keys, "method")
   end function hessian_keys

   function excited_states_keys() result(keys)
      !! `keywords.excited_states`: how many roots, of what kind, how the
      !! eigensolver stops, and whether they are coupled by spin-orbit. No
      !! synonyms -- the block is new, so there is no older spelling to keep
      !! working.
      type(key_set_t) :: keys
      call allow(keys, "n_states")
      call allow(keys, "method")
      call allow(keys, "spin")
      call allow(keys, "tolerance")
      call allow(keys, "max_iter")
      call allow(keys, "max_subspace")
      call allow(keys, "batch")
      call allow(keys, "spin_orbit")
   end function excited_states_keys

   function aimd_keys() result(keys)
      type(key_set_t) :: keys
      call allow(keys, "dt")
      call allow(keys, "timestep")
      call allow(keys, "nsteps")
      call allow(keys, "steps")
      call allow(keys, "initial_temperature")
      call allow(keys, "temperature")
      call allow(keys, "output_frequency")
      call allow(keys, "output_freq")
      call allow(keys, "thermostat")
      call allow(keys, "thermostat_temperature")
      call allow(keys, "relaxation_time")
      call allow(keys, "seed")
      call allow(keys, "restart")
      call allow(keys, "restart_frequency")
      call allow(keys, "freeze_terms")
      call allow(keys, "refresh_terms")
      call allow(keys, "thermostat_final_temperature")
      call allow(keys, "chain_length")
      call allow(keys, "barostat")
      call allow(keys, "pressure")
      call allow(keys, "barostat_time")
      call allow(keys, "compressibility")
      call allow(keys, "confinement_radius")
      call allow(keys, "confinement_force_constant")
   end function aimd_keys

   function optimization_keys() result(keys)
      type(key_set_t) :: keys
      call allow(keys, "max_steps")
      call allow(keys, "steps")
      call allow(keys, "gradient_tolerance")
      call allow(keys, "tolerance")
      call allow(keys, "energy_tolerance")
      call allow(keys, "max_step")
      call allow(keys, "coordinates")
      call allow(keys, "coordinate_system")
      call allow(keys, "algorithm")
      call allow(keys, "optimizer")
      call allow(keys, "lbfgs_memory")
      call allow(keys, "print_level")
      call allow(keys, "trajectory")
      call allow(keys, "freeze_terms")
      call allow(keys, "hess_end")
      call allow(keys, "hessian_update")
      call allow(keys, "target")
      call allow(keys, "states")
      call allow(keys, "conical_method")
      call allow(keys, "penalty_strength")
      call allow(keys, "penalty_width")
      call allow(keys, "gap_tolerance")
      call allow(keys, "endpoint")
      call allow(keys, "neb_endpoints")
      call allow(keys, "images")
      call allow(keys, "neb_spring")
      call allow(keys, "saddle_method")
      call allow(keys, "dimer_separation")
      call allow(keys, "dimer_max_rotations")
      call allow(keys, "dimer_rotation_tolerance")
      call allow(keys, "zero_modes")
      call allow(keys, "soft_mode_threshold")
      call allow(keys, "connect")
      call allow(keys, "connect_distort")
      call allow(keys, "frozen_atoms")
      call allow(keys, "constraints")
      call allow(keys, "timestep")
      call allow(keys, "friction")
      call allow(keys, "friction_factor")
      call allow(keys, "friction_rising")
   end function optimization_keys

   function composite_keys() result(keys)
      !! `keywords.composite`: the recipe of driver "Composite"
      type(key_set_t) :: keys
      call allow(keys, "optimize")
      call allow(keys, "frequencies")
      call allow(keys, "frequency_scale")
      call allow(keys, "symmetry_number")
      call allow(keys, "cbs_basis")
      call allow(keys, "cc_basis")
      call allow(keys, "core_valence")
      call allow(keys, "core_valence_basis")
   end function composite_keys

   function xtb_keys() result(keys)
      type(key_set_t) :: keys
      call allow(keys, "solvent")
      call allow(keys, "solvation_model")
      call allow(keys, "dielectric")
      call allow(keys, "cpcm_nang")
      call allow(keys, "cpcm_rscale")
      call allow(keys, "use_cds")
      call allow(keys, "use_shift")
   end function xtb_keys

   function fragmentation_keys() result(keys)
      type(key_set_t) :: keys
      call allow(keys, "method")
      call allow(keys, "level")
      call allow(keys, "max_intersection_level")
      call allow(keys, "counterpoise")
      call allow(keys, "reference_fragment")
      call allow(keys, "far_field")
      call allow(keys, "resppc")
      call allow(keys, "resdim")
      call allow(keys, "pieda")
      call allow(keys, "pieda_hl")
      call allow(keys, "pieda_dispersion")
      call allow(keys, "rcut")
      call allow(keys, "max_outer")
      call allow(keys, "outer_tolerance")
      call allow(keys, "scf_max_iter")
      call allow(keys, "scf_energy_tolerance")
      call allow(keys, "scf_density_tolerance")
      call allow(keys, "bond_breaking")
      call allow(keys, "afo_localization")
      call allow(keys, "detached_atoms")
      call allow(keys, "cap_scale")
      call allow(keys, "embedding")
      call allow(keys, "cutoff_method")
      call allow(keys, "distance_metric")
      call allow(keys, "cutoffs")
      call allow(keys, "global_groups")
      call allow(keys, "nodes_per_group")
      call require(keys, "method")
   end function fragmentation_keys

   function molecule_keys() result(keys)
      type(key_set_t) :: keys
      call allow(keys, "symbols")
      call allow(keys, "geometry")
      call allow(keys, "xyz")
      call allow(keys, "molecular_charge")
      call allow(keys, "molecular_multiplicity")
      call allow(keys, "connectivity")
      call allow(keys, "fragments")
      call allow(keys, "fragment_charges")
      call allow(keys, "fragment_multiplicities")
      ! One effective fragment potential per fragment, or a single one standing
      ! for all of them when `uniform_system` says every fragment is the same
      ! species. A fragment with no potential named for it stays quantum, so
      ! this is also how a mixed calculation is spelled.
      call allow(keys, "fragment_potentials")
      call allow(keys, "uniform_system")
      call allow(keys, "cell")
      call require(keys, "molecular_charge")
      call require(keys, "molecular_multiplicity")
   end function molecule_keys

   ! ==========================================================================
   !  Walking
   ! ==========================================================================

   subroutine check_object(core, object, path, keys, error)
      !! `object` is one, every key of it is in `keys`, and every required one is there
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: object
      character(len=*), intent(in) :: path  !! For the message; "" at the root
      type(key_set_t), intent(in) :: keys
      type(error_t), intent(inout) :: error

      type(json_value), pointer :: child
      character(len=:), allocatable :: name
      integer :: n_children, ichild, ikey, kind
      logical :: found

      if (error%has_error()) return
      call core%info(object, n_children=n_children, var_type=kind)
      if (kind /= json_object) then
         ! Without keys there is no unknown one, and every setting would be left
         ! at its default without a word.
         if (len(path) == 0) then
            call error%set(ERROR_VALIDATION, "The input has to be one JSON object, and it is "// &
                           json_type_name(kind)//".")
         else
            call error%set(ERROR_VALIDATION, path//" must be an object, and the deck gives it "// &
                           json_type_name(kind)//".")
         end if
         return
      end if

      do ichild = 1, n_children
         call core%get_child(object, ichild, child, found)
         if (.not. found) cycle
         call core%info(child, name=name)
         if (.not. allocated(name)) cycle
         if (.not. is_allowed(keys, name)) then
            ! A key that moved gets told where it went: the generic message
            ! lists what is allowed *here*, which is the one list guaranteed
            ! not to contain a relocated key.
            if (path == "keywords.scf" .and. name == "unrestricted") then
               call error%set(ERROR_VALIDATION, "keywords.scf.unrestricted has moved "// &
                              "to model.unrestricted. It selects which wavefunction is "// &
                              "computed, not how the SCF reaches it, so it belongs with "// &
                              "model.method and model.functional.")
               return
            end if
            call error%set(ERROR_VALIDATION, "Unknown key "//quoted(path, name)// &
                           ". Allowed here: "//allowed_list(keys))
            return
         end if
      end do

      do ikey = 1, keys%n_required
         call core%get(object, trim(keys%required(ikey)), child, found)
         if (.not. found .or. .not. associated(child)) then
            call error%set(ERROR_VALIDATION, "Missing required key "// &
                           quoted(path, trim(keys%required(ikey))))
            return
         end if
      end do
   end subroutine check_object

   subroutine check_child_object(core, parent, name, keys, error)
      !! Validate `parent.name` if it is there; absent is fine
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: parent
      character(len=*), intent(in) :: name
      type(key_set_t), intent(in) :: keys
      type(error_t), intent(inout) :: error

      type(json_value), pointer :: child
      logical :: found

      call core%get(parent, name, child, found)
      if (.not. found .or. .not. associated(child)) return
      call check_object(core, child, name, keys, error)
   end subroutine check_child_object

   subroutine check_grandchild_object(core, root, parent_name, name, keys, error)
      !! Validate `parent_name.name` if both levels are there
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: root
      character(len=*), intent(in) :: parent_name, name
      type(key_set_t), intent(in) :: keys
      type(error_t), intent(inout) :: error

      type(json_value), pointer :: parent, child
      logical :: found

      call core%get(root, parent_name, parent, found)
      if (.not. found .or. .not. associated(parent)) return
      call core%get(parent, name, child, found)
      if (.not. found .or. .not. associated(child)) return
      call check_object(core, child, parent_name//"."//name, keys, error)
   end subroutine check_grandchild_object

   subroutine check_keyword_lists(core, root, error)
      !! The lists under `keywords`, and what each holds
      !!
      !! Those under `properties.bonding_analysis` are the reader's.
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: root
      type(error_t), intent(inout) :: error

      type(json_value), pointer :: list, first
      integer :: i, kind
      logical :: found

      integer, parameter :: N_LISTS = 7
      character(len=40), parameter :: INTEGER_LISTS(N_LISTS) = [character(len=40) :: &
                                                                "keywords.mcscf.ormas.subspaces", &
                                                                "keywords.mcscf.ormas.min_electrons", &
                                                                "keywords.mcscf.ormas.max_electrons", &
                                                                "keywords.mcscf.ormas.lone_pairs", &
                                                                "keywords.fragmentation.detached_atoms", &
                                                                "keywords.optimization.states", &
                                                                "keywords.optimization.frozen_atoms"]

      do i = 1, N_LISTS
         call check_list(core, root, "", trim(INTEGER_LISTS(i)), json_integer, error)
      end do
      call check_list(core, root, "", "keywords.mcscf.weights", json_real, error)
      call check_list(core, root, "", "keywords.mcscf.avas.orbitals", json_string, error)
      call check_list(core, root, "", "keywords.guess.subscf.steps", json_object, error)
      call check_list_of_lists(core, root, "", "keywords.mcscf.nac_pairs", json_integer, error)
      if (error%has_error()) return

      ! "all" may stand for the list.
      call core%get(root, "keywords.mcscf.gradient_roots", list, found)
      if (found .and. associated(list)) then
         call core%info(list, var_type=kind)
         if (kind /= json_string) then
            call check_elements(core, list, "keywords.mcscf.gradient_roots", json_integer, error)
         end if
      end if

      ! Indices or symbols, and the first entry says which.
      call core%get(root, "keywords.neo.quantum_nuclei", list, found)
      if (found .and. associated(list)) then
         call core%info(list, var_type=kind)
         if (kind /= json_array) then
            call error%set(ERROR_VALIDATION, "keywords.neo.quantum_nuclei must be a list of "// &
                           "0-based atom indices or of element symbols, and the deck gives it "// &
                           json_type_name(kind)//".")
            return
         end if
         call core%get_child(list, first)
         kind = json_integer
         if (associated(first)) call core%info(first, var_type=kind)
         if (kind /= json_string) kind = json_integer
         call check_elements(core, list, "keywords.neo.quantum_nuclei", kind, error)
      end if

      call check_list(core, root, "", "keywords.optimization.constraints", json_object, error)
      if (error%has_error()) return
      call core%get(root, "keywords.optimization.constraints", list, found)
      if (.not. found .or. .not. associated(list)) return
      call core%get_child(list, first)
      i = 0
      do while (associated(first))
         call check_list(core, first, "keywords.optimization.constraints["//int_to_text(i)//"]", &
                         "atoms", json_integer, error)
         i = i + 1
         call step_on(core, first)
      end do
   end subroutine check_keyword_lists

   subroutine check_list(core, parent, path, name, wanted, error)
      !! `parent.name`, if it is there, is a list of values of one type
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: parent
      character(len=*), intent(in) :: path  !! Of `parent`, for the message; "" at the root
      character(len=*), intent(in) :: name  !! May go down more than one level, `a.b`
      integer, intent(in) :: wanted         !! `json_integer`, `json_real`, ...
      type(error_t), intent(inout) :: error

      type(json_value), pointer :: list
      logical :: found

      if (error%has_error()) return
      call core%get(parent, name, list, found)
      if (.not. found .or. .not. associated(list)) return
      call check_elements(core, list, joined(path, name), wanted, error)
   end subroutine check_list

   subroutine check_list_of_lists(core, parent, path, name, wanted, error)
      !! `parent.name`, if it is there, is a list of lists of values of one type
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: parent
      character(len=*), intent(in) :: path  !! Of `parent`, for the message; "" at the root
      character(len=*), intent(in) :: name
      integer, intent(in) :: wanted         !! What the inner lists hold
      type(error_t), intent(inout) :: error

      type(json_value), pointer :: outer, inner
      integer :: i
      logical :: found

      call check_list(core, parent, path, name, json_array, error)
      if (error%has_error()) return
      call core%get(parent, name, outer, found)
      if (.not. found .or. .not. associated(outer)) return
      call core%get_child(outer, inner)
      i = 0
      do while (associated(inner))
         call check_elements(core, inner, joined(path, name)//"["//int_to_text(i)//"]", wanted, error)
         if (error%has_error()) return
         i = i + 1
         call step_on(core, inner)
      end do
   end subroutine check_list_of_lists

   subroutine check_elements(core, list, path, wanted, error)
      !! `list` is a list, and every entry can stand where `wanted` is wanted
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: list
      character(len=*), intent(in) :: path
      integer, intent(in) :: wanted
      type(error_t), intent(inout) :: error

      type(json_value), pointer :: entry
      real(dp) :: number
      integer :: kind, i

      if (error%has_error()) return
      call core%info(list, var_type=kind)
      if (kind /= json_array) then
         call error%set(ERROR_VALIDATION, path//" must be a list of "//plural_name(wanted)// &
                        ", and the deck gives it "//json_type_name(kind)//".")
         return
      end if
      ! From one entry to the next: by index each would be found from the first,
      ! and a geometry has three for every atom.
      call core%get_child(list, entry)
      i = 0
      do while (associated(entry))
         call core%info(entry, var_type=kind)
         number = 0.0_dp
         if (kind == json_real) call core%get(entry, number)
         if (.not. json_type_fits(kind, wanted, number)) then
            call error%set(ERROR_VALIDATION, path//"["//int_to_text(i)//"] must be "// &
                           json_type_name(wanted)//", and the deck gives it "// &
                           json_type_name(kind)//".")
            return
         end if
         i = i + 1
         call step_on(core, entry)
      end do
   end subroutine check_elements

   subroutine step_on(core, entry)
      !! From one entry of a list to the next, or to none
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(inout) :: entry

      type(json_value), pointer :: next

      call core%get_next(entry, next)
      entry => next
   end subroutine step_on

   pure function json_type_fits(kind, wanted, number) result(fits)
      !! Whether a value can stand where a type is wanted
      !!
      !! An integer does for a real, and 2.0 for 2, which some writers put that way.
      integer, intent(in) :: kind      !! What the value is: `json_integer`, `json_real`, ...
      integer, intent(in) :: wanted
      real(dp), intent(in) :: number   !! The value, where it is a real
      logical :: fits

      fits = kind == wanted
      if (kind == json_integer .and. wanted == json_real) fits = .true.
      if (kind == json_real .and. wanted == json_integer) then
         fits = abs(number) < real(huge(1), dp) .and. abs(number - anint(number)) <= 0.0_dp
      end if
   end function json_type_fits

   pure function json_type_name(kind) result(name)
      !! A JSON type, as a message names it
      integer, intent(in) :: kind
      character(len=:), allocatable :: name

      select case (kind)
      case (json_integer)
         name = "an integer"
      case (json_real)
         name = "a number"
      case (json_logical)
         name = "true or false"
      case (json_string)
         name = "a string"
      case (json_object)
         name = "an object"
      case (json_array)
         name = "a list"
      case (json_null)
         name = "null"
      case default
         name = "something else"
      end select
   end function json_type_name

   pure function plural_name(kind) result(name)
      !! What a list holds, as a message names it
      integer, intent(in) :: kind
      character(len=:), allocatable :: name

      select case (kind)
      case (json_integer)
         name = "integers"
      case (json_real)
         name = "numbers"
      case (json_string)
         name = "strings"
      case (json_object)
         name = "objects"
      case (json_array)
         name = "lists"
      case default
         name = "values"
      end select
   end function plural_name

   subroutine check_avas_group(core, root, error)
      !! `keywords.mcscf.avas`, and that it does not fight the explicit space
      !!
      !! An active space can be named directly, by counts, or chosen by AVAS
      !! from orbital labels. Giving both is refused rather than resolved by
      !! precedence, which would silently discard the counts the deck wrote.
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: root
      type(error_t), intent(inout) :: error

      type(json_value), pointer :: keywords, mcscf, avas, entry
      logical :: found, has_counts

      if (error%has_error()) return
      call core%get(root, "keywords", keywords, found)
      if (.not. found .or. .not. associated(keywords)) return
      call core%get(keywords, "mcscf", mcscf, found)
      if (.not. found .or. .not. associated(mcscf)) return
      call core%get(mcscf, "avas", avas, found)
      if (.not. found .or. .not. associated(avas)) return

      call check_object(core, avas, "keywords.mcscf.avas", avas_keys(), error)
      if (error%has_error()) return

      has_counts = .false.
      call core%get(mcscf, "n_active_electrons", entry, found)
      if (found .and. associated(entry)) has_counts = .true.
      call core%get(mcscf, "n_active_orbitals", entry, found)
      if (found .and. associated(entry)) has_counts = .true.
      if (has_counts) then
         call error%set(ERROR_VALIDATION, "keywords.mcscf gives both an AVAS block "// &
                        "and an explicit active space. AVAS chooses the space from "// &
                        "the orbital labels, so the counts would be discarded. Give "// &
                        "one or the other.")
         return
      end if

      call core%get(mcscf, "full_valence", entry, found)
      if (found .and. associated(entry)) then
         call error%set(ERROR_VALIDATION, "keywords.mcscf gives both an AVAS block "// &
                        "and full_valence. Each picks the whole active space, so one "// &
                        "of them would be thrown away. Give one or the other.")
         return
      end if

      if (child_count(core, avas, "orbitals") <= 0) then
         call error%set(ERROR_VALIDATION, "keywords.mcscf.avas.orbitals is empty. It "// &
                        "lists the atomic orbitals the active space should be built "// &
                        'from, like ["N 2s", "N 2p"].')
      end if
   end subroutine check_avas_group

   subroutine check_valence_choice(core, root, error)
      !! `keywords.mcscf.full_valence`, and that it is the only space named
      !!
      !! The valence shell is a complete description of an active space, so
      !! counts written beside it would be silently discarded. Refused, as in
      !! the AVAS check.
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: root
      type(error_t), intent(inout) :: error

      type(json_value), pointer :: keywords, mcscf, entry
      logical :: found, has_counts

      if (error%has_error()) return
      call core%get(root, "keywords", keywords, found)
      if (.not. found .or. .not. associated(keywords)) return
      call core%get(keywords, "mcscf", mcscf, found)
      if (.not. found .or. .not. associated(mcscf)) return
      call core%get(mcscf, "full_valence", entry, found)
      if (.not. found .or. .not. associated(entry)) return

      has_counts = .false.
      call core%get(mcscf, "n_active_electrons", entry, found)
      if (found .and. associated(entry)) has_counts = .true.
      call core%get(mcscf, "n_active_orbitals", entry, found)
      if (found .and. associated(entry)) has_counts = .true.
      if (has_counts) then
         call error%set(ERROR_VALIDATION, "keywords.mcscf gives both full_valence "// &
                        "and an explicit active space. The valence shell already "// &
                        "says how many orbitals and electrons there are, so the "// &
                        "counts would be discarded. Give one or the other.")
      end if
   end subroutine check_valence_choice

   subroutine check_local_correlation(core, root, error)
      !! The keys of `keywords.correlation.local`, an object three levels down
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: root
      type(error_t), intent(inout) :: error

      type(json_value), pointer :: keywords, correlation, local
      logical :: found

      if (error%has_error()) return
      call core%get(root, "keywords", keywords, found)
      if (.not. found .or. .not. associated(keywords)) return
      call core%get(keywords, "correlation", correlation, found)
      if (.not. found .or. .not. associated(correlation)) return
      call core%get(correlation, "local", local, found)
      if (.not. found .or. .not. associated(local)) return
      call check_object(core, local, "keywords.correlation.local", local_correlation_keys(), error)
   end subroutine check_local_correlation

   subroutine check_ormas_group(core, root, error)
      !! `keywords.mcscf.ormas`, and that it describes a partition
      !!
      !! The three list lengths are checked here rather than left to the
      !! builder, so a typo is reported with the key names rather than as an
      !! error about class enumeration four layers down.
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: root
      type(error_t), intent(inout) :: error

      type(json_value), pointer :: keywords, mcscf, ormas, entry
      logical :: found
      integer :: n_spaces, n_min, n_max

      if (error%has_error()) return
      call core%get(root, "keywords", keywords, found)
      if (.not. found .or. .not. associated(keywords)) return
      call core%get(keywords, "mcscf", mcscf, found)
      if (.not. found .or. .not. associated(mcscf)) return
      call core%get(mcscf, "ormas", ormas, found)
      if (.not. found .or. .not. associated(ormas)) return

      call core%get(ormas, "lone_pair_holes", entry, found)
      if (found .and. associated(entry)) then
         call core%get(ormas, "subspaces", entry, found)
         if (found .and. associated(entry)) then
            call error%set(ERROR_VALIDATION, "keywords.mcscf.ormas gives both "// &
                           "lone_pair_holes and subspaces. The first finds the "// &
                           "lone pairs and makes the partition from them, so the "// &
                           "lists would be discarded. Give one or the other.")
            return
         end if
         call check_object(core, ormas, "keywords.mcscf.ormas", ormas_lone_pair_keys(), &
                           error)
         if (error%has_error()) return
         call core%get(mcscf, "full_valence", entry, found)
         if (.not. (found .and. associated(entry))) then
            call error%set(ERROR_VALIDATION, "keywords.mcscf.ormas.lone_pair_holes "// &
                           "cuts the full valence space in two, and needs "// &
                           "keywords.mcscf.full_valence to be true.")
         end if
         return
      end if

      call core%get(ormas, "lone_pair_partition", entry, found)
      if (found .and. associated(entry)) then
         call error%set(ERROR_VALIDATION, "keywords.mcscf.ormas.lone_pair_partition says "// &
                        "how the lone pairs that lone_pair_holes sets apart are chosen, and "// &
                        "this ormas block has no lone_pair_holes. Subspaces given as lists "// &
                        "do not say which orbitals are lone pairs, nor on which atoms, and "// &
                        "are always chosen by the energy.")
         return
      end if

      call check_object(core, ormas, "keywords.mcscf.ormas", ormas_keys(), error)
      if (error%has_error()) return

      n_spaces = child_count(core, ormas, "subspaces")
      n_min = child_count(core, ormas, "min_electrons")
      n_max = child_count(core, ormas, "max_electrons")

      if (n_spaces <= 0) then
         call error%set(ERROR_VALIDATION, "keywords.mcscf.ormas.subspaces is empty. "// &
                        "It lists the active orbital each subspace starts at, so the "// &
                        "first entry is 1.")
         return
      end if
      if (n_min /= n_spaces .or. n_max /= n_spaces) then
         call error%set(ERROR_VALIDATION, "keywords.mcscf.ormas names "// &
                        int_to_text(n_spaces)//" subspaces but gives "// &
                        int_to_text(n_min)//" minima and "//int_to_text(n_max)// &
                        " maxima. All three lists describe the same subspaces and "// &
                        "have to be the same length.")
         return
      end if
   end subroutine check_ormas_group

   pure function lowered(text) result(out)
      !! ASCII lowercase, so a method name matches however a deck spells it
      character(len=*), intent(in) :: text
      character(len=len(text)) :: out
      integer :: i, c

      out = text
      do i = 1, len(text)
         c = iachar(text(i:i))
         if (c >= iachar("A") .and. c <= iachar("Z")) then
            out(i:i) = achar(c + 32)
         end if
      end do
   end function lowered

   function is_semiempirical(method) result(yes)
      !! Whether `model.method` names an xTB method, in any spelling the method
      !! parser accepts ("gfn2", "GFN2-xTB", "xtb-gfn2", ...)
      use mqc_method_types, only: parse_method_string, method_type_from_string, &
                                  METHOD_TYPE_GFN1, METHOD_TYPE_GFN2
      character(len=*), intent(in) :: method
      logical :: yes

      select case (lowered(trim(adjustl(method))))
      case ("gfn0", "xtb")
         ! Names the parser does not resolve to a method, but that mean xTB.
         yes = .true.
      case default
         ! Both, because each misses a spelling the other takes: the parser
         ! reads "gfn1-xtb" as "xtb", and the table has no "xtb-gfn1".
         yes = any(parse_method_string(method) == [METHOD_TYPE_GFN1, METHOD_TYPE_GFN2]) .or. &
               any(method_type_from_string(method) == [METHOD_TYPE_GFN1, METHOD_TYPE_GFN2])
      end select
   end function is_semiempirical

   subroutine check_properties_is_object(core, root, error)
      !! Refuse `properties` if it is there and is not a JSON object
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: root
      type(error_t), intent(inout) :: error

      type(json_value), pointer :: properties
      integer :: kind
      logical :: found

      if (error%has_error()) return
      call core%get(root, "properties", properties, found)
      if (.not. found .or. .not. associated(properties)) return
      call core%info(properties, var_type=kind)
      if (kind == json_object) return
      ! A bare value has no children, so the key check finds nothing wrong with
      ! it and the run would compute no property without saying so.
      call error%set(ERROR_VALIDATION, "properties must be an object, as in "// &
                     '"properties": {"charges": {"scheme": "mbis"}}. Leave the key '// &
                     "out to ask for none.")
   end subroutine check_properties_is_object

   subroutine check_property_requests(core, root, error)
      !! Every `properties` request made by an object's presence is an object
      !!
      !! `density` is the one key under `properties` that takes a bare value,
      !! and that value is a string.
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: root
      type(error_t), intent(inout) :: error

      ! The reader takes presence as the request and reads settings by path, so
      ! `"charges": "mbis"` would run the default scheme and `"nmr": false`
      ! would compute the shieldings.
      call check_property_is_object(core, root, "charges", '{"scheme": "mbis"}', error)
      call check_property_is_object(core, root, "fukui", '{"population": "hirshfeld"}', error)
      call check_property_is_object(core, root, "bond_orders", '{"scheme": "mayer"}', error)
      call check_property_is_object(core, root, "natural_orbitals", "{}", error)
      call check_property_is_object(core, root, "intrinsic_orbitals", '{"exponent": 4}', error)
      call check_property_is_object(core, root, "bonding_analysis", '{"type": "gms_quao"}', error)
      call check_property_is_object(core, root, "raman", "{}", error)
      call check_property_is_object(core, root, "nmr", "{}", error)
      call check_property_is_object(core, root, "spin_spin_coupling", "{}", error)
      call check_property_is_object(core, root, "polarizability", "{}", error)
      call check_property_is_object(core, root, "electric_field_gradient", "{}", error)
      call check_density_is_string(core, root, error)
   end subroutine check_property_requests

   subroutine check_density_is_string(core, root, error)
      !! Refuse `properties.density` if it is there and is not a string
      !!
      !! Which strings it takes is the reader's to say.
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: root
      type(error_t), intent(inout) :: error

      type(json_value), pointer :: density
      integer :: kind
      logical :: found

      if (error%has_error()) return
      call core%get(root, "properties.density", density, found)
      if (.not. found .or. .not. associated(density)) return
      call core%info(density, var_type=kind)
      if (kind == json_string) return
      call error%set(ERROR_VALIDATION, "properties.density is a string: 'scf', the "// &
                     "default, or 'relaxed'.")
   end subroutine check_density_is_string

   subroutine check_property_is_object(core, root, name, example, error)
      !! Refuse `properties.name` if it is there and is not a JSON object
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: root
      character(len=*), intent(in) :: name
      character(len=*), intent(in) :: example  !! A valid value, for the message
      type(error_t), intent(inout) :: error

      type(json_value), pointer :: request
      integer :: kind
      logical :: found

      if (error%has_error()) return
      call core%get(root, "properties."//name, request, found)
      if (.not. found .or. .not. associated(request)) return
      call core%info(request, var_type=kind)
      if (kind == json_object) return
      call error%set(ERROR_VALIDATION, "properties."//name//" must be an object, as in "// &
                     '"properties": {"'//name//'": '//example//"}. Leave the key out to "// &
                     "not ask for it.")
   end subroutine check_property_is_object

   subroutine check_charges_scheme(core, root, error)
      !! `properties.charges.scheme` names a partition this code has
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: root
      type(error_t), intent(inout) :: error

      type(json_value), pointer :: entry
      character(len=:), allocatable :: name
      logical :: found

      if (error%has_error()) return
      call core%get(root, "properties.charges.scheme", entry, found)
      if (.not. found .or. .not. associated(entry)) return
      call core%get(entry, name)
      if (core%failed()) then
         call core%clear_exceptions()
         call error%set(ERROR_VALIDATION, "properties.charges.scheme is a string: "// &
                        "'mulliken', 'lowdin', 'chelpg', 'hirshfeld' or 'mbis'.")
         return
      end if

      select case (lowered(trim(adjustl(name))))
      case ("mulliken", "lowdin", "chelpg", "hirshfeld", "mbis")
      case default
         call error%set(ERROR_VALIDATION, "unknown properties.charges.scheme '"// &
                        trim(name)//"'. It is 'mulliken', the default, 'lowdin', "// &
                        "'chelpg', 'hirshfeld' or 'mbis'.")
      end select
   end subroutine check_charges_scheme

   subroutine check_fukui_population(core, root, error)
      !! `properties.fukui.population` names charges the indices can use
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: root
      type(error_t), intent(inout) :: error

      type(json_value), pointer :: entry
      character(len=:), allocatable :: name
      logical :: found

      if (error%has_error()) return
      call core%get(root, "properties.fukui.population", entry, found)
      if (.not. found .or. .not. associated(entry)) return
      call core%get(entry, name)
      if (core%failed()) then
         call core%clear_exceptions()
         call error%set(ERROR_VALIDATION, "properties.fukui.population is a string: "// &
                        "'hirshfeld', 'chelpg' or 'mulliken'.")
         return
      end if

      select case (lowered(trim(adjustl(name))))
      case ("hirshfeld", "chelpg", "mulliken")
      case ("mbis")
         call error%set(ERROR_VALIDATION, "properties.fukui.population 'mbis' is not "// &
                        "offered: its weights are refitted to each state's density, so "// &
                        "the three states would not share a partition. Use 'hirshfeld'.")
      case default
         call error%set(ERROR_VALIDATION, "unknown properties.fukui.population '"// &
                        trim(name)//"'. It is 'hirshfeld', the default, 'chelpg' or "// &
                        "'mulliken'.")
      end select
   end subroutine check_fukui_population

   subroutine check_fukui_scf_object(core, root, error)
      !! Validate `properties.fukui.scf`, one level deeper than the helpers go
      !!
      !! `check_grandchild_object` walks two levels and this key is three down,
      !! so the walk is spelled out. An unrecognised key here is a convergence
      !! setting the ions silently did not get, with the run still printing
      !! Fukui indices.
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: root
      type(error_t), intent(inout) :: error

      type(json_value), pointer :: properties, fukui, scf
      logical :: found

      call core%get(root, "properties", properties, found)
      if (.not. found .or. .not. associated(properties)) return
      call core%get(properties, "fukui", fukui, found)
      if (.not. found .or. .not. associated(fukui)) return
      call core%get(fukui, "scf", scf, found)
      if (.not. found .or. .not. associated(scf)) return
      call check_object(core, scf, "properties.fukui.scf", fukui_scf_keys(), error)
   end subroutine check_fukui_scf_object

   subroutine check_fragmentation_method(core, root, error)
      !! `keywords.fragmentation.method` names an expansion this code has
      !!
      !! **Here rather than in the adapter, and that is the point.** The
      !! adapter's resolver takes `error` optionally, because
      !! `config_to_driver` does -- and three production paths call it without
      !! one: the multi-molecule driver twice and the session once. On those,
      !! the resolver returned before assigning anything and the run continued
      !! as a plain MBE, which is precisely the silently-wrong-method behaviour
      !! this was meant to remove. Measured: a multi-molecule deck asking for
      !! `method: "wibble"` produced no refusal at all.
      !!
      !! The validator runs before any of them and takes a mandatory `error`,
      !! so checking the spelling here covers every entry path that exists and
      !! every one added later. The adapter still derives the switches; it no
      !! longer has to be the thing that refuses.
      use mqc_fragmentation_method, only: parse_fragmentation_method, &
                                          fragmentation_method_implemented, &
                                          fragmentation_method_name, &
                                          fragmentation_method_list
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: root
      type(error_t), intent(inout) :: error

      type(json_value), pointer :: keywords, frag, entry
      character(len=:), allocatable :: name
      logical :: found, ok
      integer :: method

      if (error%has_error()) return
      call core%get(root, "keywords", keywords, found)
      if (.not. found .or. .not. associated(keywords)) return
      call core%get(keywords, "fragmentation", frag, found)
      if (.not. found .or. .not. associated(frag)) return
      call core%get(frag, "method", entry, found)
      if (.not. found .or. .not. associated(entry)) return
      call core%get(frag, "method", name)
      if (.not. allocated(name)) return

      call parse_fragmentation_method(name, method, ok)
      if (.not. ok) then
         call error%set(ERROR_VALIDATION, &
                        "Unknown keywords.fragmentation.method: '"//trim(name)// &
                        "'. Use one of "//fragmentation_method_list()//".")
         return
      end if
      if (.not. fragmentation_method_implemented(method)) then
         call error%set(ERROR_VALIDATION, &
                        "keywords.fragmentation.method '"// &
                        fragmentation_method_name(method)//"' is a method this "// &
                        "program knows the name of and does not implement yet. "// &
                        "Use one of "//fragmentation_method_list()//".")
         return
      end if
   end subroutine check_fragmentation_method

   subroutine check_fukui_guess(core, root, error)
      !! `properties.fukui.guess` names a mode this code has
      !!
      !! The reader compares against "independent" and treats everything else
      !! as the default, so a misspelling would silently seed from the neutral
      !! -- the setting the deck was trying to turn off.
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: root
      type(error_t), intent(inout) :: error

      type(json_value), pointer :: properties, fukui, entry
      character(len=:), allocatable :: mode
      logical :: found

      if (error%has_error()) return
      call core%get(root, "properties", properties, found)
      if (.not. found .or. .not. associated(properties)) return
      call core%get(properties, "fukui", fukui, found)
      if (.not. found .or. .not. associated(fukui)) return
      call core%get(fukui, "guess", entry, found)
      if (.not. found .or. .not. associated(entry)) return
      call core%get(fukui, "guess", mode)

      select case (lowered(trim(adjustl(mode))))
      case ("neutral", "independent")
         return
      case default
         call error%set(ERROR_VALIDATION, "properties.fukui.guess is '"//trim(mode)// &
                        "'. It is 'neutral' -- seed each ion from the converged "// &
                        "neutral's orbitals, the default -- or 'independent', which "// &
                        "gives each ion the ordinary SCF guess instead.")
      end select
   end subroutine check_fukui_guess

   subroutine check_ecp_supported(core, root, error)
      !! `model.ecp` only reaches the methods that were wired for it
      !!
      !! `ecp_set` is threaded into the Hartree-Fock and DFT builders and
      !! nowhere else, so a CASSCF or xTB deck naming a potential would run
      !! all-electron and report a number with nothing to say it ignored half
      !! the request. The same holds for the paths that build their own
      !! molecules: SAPT, EFP, the `MakeFP` driver, and the FMO and EFMO
      !! fragmentations. A many-body expansion is not among them, since its
      !! fragments go through the ordinary builder.
      !!
      !! Correlated methods built on Hartree-Fock -- MP2, RI-MP2, coupled
      !! cluster, the double hybrids -- are not listed: they take their
      !! integrals from the SCF, which does carry the potential. Their nuclear
      !! derivatives refuse separately, in the backend.
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: root
      type(error_t), intent(inout) :: error

      type(json_value), pointer :: model, entry
      character(len=:), allocatable :: ecp, method, driver, frag_method
      logical :: found

      if (error%has_error()) return
      call core%get(root, "model", model, found)
      if (.not. found .or. .not. associated(model)) return
      call core%get(model, "ecp", entry, found)
      if (.not. found .or. .not. associated(entry)) return
      call core%get(model, "ecp", ecp)
      if (len_trim(ecp) == 0) return

      call core%get(model, "method", entry, found)
      if (.not. found .or. .not. associated(entry)) return
      call core%get(model, "method", method)

      if (is_semiempirical(method)) then
         call error%set(ERROR_VALIDATION, "model.ecp is set, but '"//trim(method)// &
                        "' is a semiempirical method with its own parameterised "// &
                        "core -- there is no all-electron basis for a potential to "// &
                        "replace. Remove model.ecp, or choose an ab initio method.")
         return
      end if
      select case (lowered(trim(adjustl(method))))
      case ("mcscf", "casscf", "casci", "ormas", "ormas-scf", "ormasscf")
         call error%set(ERROR_VALIDATION, "model.ecp is set, but the MCSCF path does "// &
                        "not carry an effective core potential yet: it would be "// &
                        "ignored and the calculation would run all-electron without "// &
                        "saying so. Refused rather than silently dropped. Hartree-Fock "// &
                        "and DFT, and the correlated methods built on them, do carry it.")
      case ("sapt0", "sapt", "sapt2")
         call error%set(ERROR_VALIDATION, "model.ecp is set, but SAPT does not carry "// &
                        "an effective core potential: it builds its monomers itself, "// &
                        "and they would run all-electron without saying so. Refused "// &
                        "rather than silently dropped.")
      case ("efp", "efp2")
         call error%set(ERROR_VALIDATION, "model.ecp is set, but an EFP calculation "// &
                        "has no electrons of its own for a potential to act on: the "// &
                        "fragments are the potentials read from file. Remove model.ecp.")
      case default
         ! Everything else carries the potential, or is refused nearer the
         ! calculation: the GPU backend refuses it in its own driver, since
         ! which backend runs is not a `model` key and cannot be seen here.
      end select
      if (error%has_error()) return

      ! Two requests that are not method names and build their own molecules.
      call core%get(root, "driver", entry, found)
      if (found .and. associated(entry)) then
         call core%get(root, "driver", driver)
         select case (lowered(trim(adjustl(driver))))
         case ("makefp", "makeefp")
            call error%set(ERROR_VALIDATION, "model.ecp is set, but the MakeFP driver "// &
                           "does not carry an effective core potential: the fragment "// &
                           "potential would be made from an all-electron calculation "// &
                           "without saying so. Refused rather than silently dropped.")
            return
         case default
            ! Every other driver runs the method named, which was judged above.
         end select
      end if

      call core%get(root, "keywords.fragmentation.method", entry, found)
      if (found .and. associated(entry)) then
         call core%get(root, "keywords.fragmentation.method", frag_method)
         select case (lowered(trim(adjustl(frag_method))))
         case ("fmo", "efmo")
            call error%set(ERROR_VALIDATION, "model.ecp is set, but fragmentation "// &
                           "method '"//trim(frag_method)//"' does not carry an "// &
                           "effective core potential: its fragments would run "// &
                           "all-electron without saying so. Refused rather than "// &
                           "silently dropped. A many-body expansion (MBE, GMBE) does "// &
                           "carry it.")
         case default
            ! A many-body expansion's fragments go through the ordinary builder.
         end select
      end if
   end subroutine check_ecp_supported

   subroutine check_relativistic(core, root, error)
      !! `model.relativistic` names a Hamiltonian we have, on a path that uses it
      !!
      !! "sfx2c1e" replaces the core Hamiltonian of the molecule the Hartree-Fock
      !! and DFT builder makes, so it reaches that SCF and every correlated
      !! method built on it, and a many-body expansion, whose fragments go
      !! through the same builder. The paths that build their own molecules --
      !! MCSCF, SAPT, EFP, MakeFP, NEO, and the FMO, EFMO and EE-MBE fragment
      !! solvers -- would run non-relativistic without saying so, and are
      !! refused here, as are the semiempirical methods, which have no core
      !! Hamiltonian of this kind. What the
      !! cenzontle backend refuses nearer the calculation (derivatives, response
      !! properties) and the GPU backends refuse in their own drivers.
      use mqc_fragmentation_method, only: parse_fragmentation_method, FRAG_METHOD_MBE, &
                                          FRAG_METHOD_GMBE
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: root
      type(error_t), intent(inout) :: error

      type(json_value), pointer :: model, entry
      character(len=:), allocatable :: text, name, method, driver, frag_method, ecp
      logical :: found, known
      integer :: frag_kind

      if (error%has_error()) return
      call core%get(root, "model", model, found)
      if (.not. found .or. .not. associated(model)) return
      call core%get(model, "relativistic", entry, found)
      if (.not. found .or. .not. associated(entry)) return
      call core%get(model, "relativistic", text)
      if (core%failed()) then
         call core%clear_exceptions()
         call error%set(ERROR_VALIDATION, "model.relativistic is a string: 'none' or "// &
                        "'sfx2c1e'.")
         return
      end if
      name = lowered(trim(adjustl(text)))

      select case (name)
      case ("none")
         return
      case ("sfx2c1e")
         ! The one implemented, and the reader passes this spelling through.
      case ("x2c", "x2c1e", "x2c-1e")
         call error%set(ERROR_VALIDATION, "model.relativistic '"//trim(text)//"' is "// &
                        "the two-component X2C with spin-orbit coupling, which is not "// &
                        "implemented. 'sfx2c1e' is its spin-free part.")
         return
      case ("dkh", "dkh2", "dkh3", "douglas-kroll", "douglas-kroll-hess")
         call error%set(ERROR_VALIDATION, "model.relativistic '"//trim(text)//"': the "// &
                        "Douglas-Kroll-Hess Hamiltonian is not implemented. 'sfx2c1e' "// &
                        "is the scalar-relativistic Hamiltonian that is.")
         return
      case ("zora", "sr-zora")
         call error%set(ERROR_VALIDATION, "model.relativistic '"//trim(text)//"': ZORA "// &
                        "is not implemented. 'sfx2c1e' is the scalar-relativistic "// &
                        "Hamiltonian that is.")
         return
      case default
         call error%set(ERROR_VALIDATION, "unknown model.relativistic '"//trim(text)// &
                        "'. It is 'none', the default, or 'sfx2c1e', the spin-free "// &
                        "one-electron exact two-component Hamiltonian.")
         return
      end select

      call core%get(model, "ecp", entry, found)
      if (found .and. associated(entry)) then
         call core%get(model, "ecp", ecp)
         if (len_trim(ecp) > 0) then
            call error%set(ERROR_VALIDATION, "model.relativistic 'sfx2c1e' with "// &
                           "model.ecp: an effective core potential already stands in "// &
                           "for a relativistic core, and X2C on top of it would count "// &
                           "that core's relativity twice. Use an all-electron basis, or "// &
                           "drop one of the two.")
            return
         end if
      end if

      call core%get(model, "method", entry, found)
      if (found .and. associated(entry)) then
         call core%get(model, "method", method)
         if (is_semiempirical(method)) then
            call error%set(ERROR_VALIDATION, "model.relativistic is set, but '"// &
                           trim(method)//"' is a semiempirical method with no "// &
                           "all-electron core Hamiltonian to make relativistic. Remove "// &
                           "model.relativistic, or choose an ab initio method.")
            return
         end if
         select case (lowered(trim(adjustl(method))))
         case ("mcscf", "casscf", "casci", "ormas", "ormas-scf", "ormasscf", &
               "sapt0", "sapt", "sapt2", "efp", "efp2")
            call error%set(ERROR_VALIDATION, "model.relativistic is set, but '"// &
                           trim(method)//"' builds its own molecules and does not "// &
                           "carry the relativistic core Hamiltonian yet: it would run "// &
                           "non-relativistic without saying so. Hartree-Fock and DFT, "// &
                           "and the correlated methods built on them, do carry it.")
         case ("mp2-f12", "ri-mp2-f12", "df-mp2-f12", "ccsd-f12", "ri-ccsd-f12", &
               "df-ccsd-f12", "ccsd(t)-f12", "ri-ccsd(t)-f12", "df-ccsd(t)-f12")
            ! The F12 intermediates are built from the non-relativistic kinetic
            ! operator, so they would mix the two Hamiltonians.
            call error%set(ERROR_VALIDATION, "model.relativistic is set, but the "// &
                           "explicitly correlated method '"//trim(method)//"' builds "// &
                           "its intermediates from the non-relativistic kinetic "// &
                           "operator. Refused rather than mixed; the conventional "// &
                           "method without -F12 carries the relativistic Hamiltonian.")
         case default
         end select
         if (error%has_error()) return
      end if

      call core%get(root, "driver", entry, found)
      if (found .and. associated(entry)) then
         call core%get(root, "driver", driver)
         select case (lowered(trim(adjustl(driver))))
         case ("makefp", "makeefp")
            call error%set(ERROR_VALIDATION, "model.relativistic is set, but the MakeFP "// &
                           "driver does not carry the relativistic core Hamiltonian: "// &
                           "the fragment potential would be made non-relativistic "// &
                           "without saying so.")
            return
         case default
         end select
      end if

      call core%get(root, "keywords.neo", entry, found)
      if (found .and. associated(entry)) then
         call error%set(ERROR_VALIDATION, "model.relativistic is set, but keywords.neo "// &
                        "builds its own electronic and nuclear molecule and does not "// &
                        "carry the relativistic core Hamiltonian: it would run "// &
                        "non-relativistic without saying so. Remove one of the two.")
         return
      end if

      call core%get(root, "keywords.fragmentation.method", entry, found)
      if (found .and. associated(entry)) then
         call core%get(root, "keywords.fragmentation.method", frag_method)
         ! Decided on the parsed method, not the spelling, so every name the
         ! fragmentation reader accepts is covered. Only MBE and GMBE send their
         ! fragments through the builder that applies X2C; FMO, EFMO and EE-MBE
         ! solve them in `mqc_czt_fmo`. An unknown name is refused elsewhere.
         call parse_fragmentation_method(frag_method, frag_kind, known)
         if (known .and. frag_kind /= FRAG_METHOD_MBE .and. frag_kind /= FRAG_METHOD_GMBE) then
            call error%set(ERROR_VALIDATION, "model.relativistic is set, but "// &
                           "fragmentation method '"//trim(frag_method)//"' does not "// &
                           "carry the relativistic core Hamiltonian: its fragments "// &
                           "would run non-relativistic without saying so. A many-body "// &
                           "expansion (MBE, GMBE) does carry it.")
         end if
      end if
   end subroutine check_relativistic

   subroutine check_bond_orders(core, root, error)
      !! `properties.bond_orders.scheme` names a definition we have
      !!
      !! The refusal is long on purpose. Three different quantities in this
      !! code are called bond orders, and a deck asking for the wrong one by a
      !! plausible name -- "wiberg", "quao" -- is asking a different question
      !! rather than making a typo, so the message says where each of the
      !! others lives.
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: root
      type(error_t), intent(inout) :: error

      type(json_value), pointer :: properties, request, entry
      character(len=:), allocatable :: name
      logical :: found

      if (error%has_error()) return
      call core%get(root, "properties", properties, found)
      if (.not. found .or. .not. associated(properties)) return
      call core%get(properties, "bond_orders", request, found)
      if (.not. found .or. .not. associated(request)) return
      call core%get(request, "scheme", entry, found)
      if (.not. found .or. .not. associated(entry)) return

      call core%get(request, "scheme", name)
      select case (lowered(trim(adjustl(name))))
      case ("mayer", "wiberg_lowdin")
      case ("wiberg")
         ! Refused by name and not aliased. A Wiberg index is quoted from at
         ! least three bases -- natural atomic orbitals, Lowdin's, a
         ! semi-empirical minimal one -- and they are different numbers, so
         ! the scheme's name says which and the bare word is left unclaimed.
         call error%set(ERROR_VALIDATION, "properties.bond_orders.scheme is "// &
                        "'wiberg', which names more than one quantity. The one "// &
                        "computed here is in Lowdin's orthonormal basis: ask for "// &
                        "'wiberg_lowdin'. It is not the natural-atomic-orbital "// &
                        "Wiberg index an NBO analysis prints, which is not "// &
                        "implemented.")
      case default
         call error%set(ERROR_VALIDATION, "properties.bond_orders.scheme is '"// &
                        trim(name)//"'. The schemes here are 'mayer', over the "// &
                        "converged density and the AO overlap, and 'wiberg_lowdin', "// &
                        "the sum of squared density elements in Lowdin's orthonormal "// &
                        "basis. The quasi-atomic bonding picture is "// &
                        "properties.bonding_analysis.type = 'gms_quao', and the "// &
                        "semi-empirical Wiberg-Mayer orders come from an xTB single "// &
                        "point through the Python interface.")
      end select
   end subroutine check_bond_orders

   subroutine check_bonding_analysis(core, root, error)
      !! The value of `properties.bonding_analysis` names an analysis we have
      !!
      !! A deck asking for an analysis nobody implements would otherwise run a
      !! perfectly good energy and report nothing, which looks like the analysis
      !! found nothing to say.
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: root
      type(error_t), intent(inout) :: error

      type(json_value), pointer :: properties, analysis, entry, flag
      character(len=:), allocatable :: name
      integer :: kind
      logical :: found, split

      if (error%has_error()) return
      call core%get(root, "properties", properties, found)
      if (.not. found .or. .not. associated(properties)) return
      call core%get(properties, "bonding_analysis", analysis, found)
      if (.not. found .or. .not. associated(analysis)) return
      call core%get(analysis, "type", entry, found)
      if (.not. found .or. .not. associated(entry)) return

      call core%get(analysis, "type", name)
      select case (lowered(trim(adjustl(name))))
      case ("none", "gms_quao", "quao")
      case default
         call error%set(ERROR_VALIDATION, "properties.bonding_analysis.type is '"// &
                        trim(name)//"'. Known analyses: none, gms_quao (the "// &
                        "Ruedenberg quasi-atomic bonding picture, spelled as "// &
                        "GAMESS implements it; 'quao' is accepted for it too).")
         return
      end select

      call core%get(analysis, "cube", entry, found)
      if (found .and. associated(entry)) then
         call check_object(core, entry, "properties.bonding_analysis.cube", &
                           cube_keys(), error)
         if (error%has_error()) return
      end if

      call core%get(analysis, "minimal_basis", entry, found)
      if (found .and. associated(entry)) then
         ! A number or a null would be read as the names "5" and "null".
         call core%info(entry, var_type=kind)
         if (kind /= json_string) then
            call error%set(ERROR_VALIDATION, "properties.bonding_analysis.minimal_basis "// &
                           "is a string: the stem of a file under basis_sets/aambs/, "// &
                           "such as 'aambs' (the default), 'aambs-nr', 'aambs-x2c' or "// &
                           "'caambs'.")
            return
         end if
         call core%get(analysis, "minimal_basis", name)
         name = lowered(trim(adjustl(name)))
         if (len(name) == 0 .or. len(name) > MAX_MINIMAL_BASIS_NAME .or. &
             verify(name, "abcdefghijklmnopqrstuvwxyz0123456789-_.") /= 0 .or. &
             index(name, "..") > 0 .or. index(name, ".") == 1) then
            call error%set(ERROR_VALIDATION, "properties.bonding_analysis.minimal_basis "// &
                           "is '"//name//"'. It names the free-atom minimal basis the "// &
                           "analysis projects on by the stem of a file under "// &
                           "basis_sets/aambs/ -- 'aambs' (the default, transcribed "// &
                           "from GAMESS), or a set generated by "// &
                           "tools/aambs/generate_aambs.py such as 'aambs-nr', "// &
                           "'aambs-x2c' or 'caambs' -- so it may hold letters, "// &
                           "digits, '-', '_' and '.' only.")
            return
         end if
      end if

      call core%get(analysis, "free_atom", entry, found)
      if (found .and. associated(entry)) then
         call core%info(entry, var_type=kind)
         name = ""
         if (kind == json_string) call core%get(analysis, "free_atom", name)
         select case (lowered(trim(adjustl(name))))
         case ("uhf", "mcscf", "mcscf_cartesian")
         case default
            call error%set(ERROR_VALIDATION, "properties.bonding_analysis.free_atom "// &
                           "is '"//trim(name)//"'. It names the free atom that "// &
                           "adaptation_split measures each atom against: 'uhf' (the "// &
                           "default, unrestricted Hartree-Fock), 'mcscf' (full valence "// &
                           "MCSCF averaged over the ground term) or 'mcscf_cartesian' "// &
                           "(the same with Cartesian d and f functions).")
            return
         end select
         split = .false.
         call core%get(analysis, "adaptation_split", entry, found)
         if (found .and. associated(entry)) then
            call core%info(entry, var_type=kind)
            if (kind == json_logical) call core%get(analysis, "adaptation_split", split)
         end if
         if (.not. split) then
            call error%set(ERROR_VALIDATION, "properties.bonding_analysis.free_atom "// &
                           "chooses the atoms adaptation_split measures against, and "// &
                           "adaptation_split is not on, so nothing would read it. The "// &
                           "energy of formation of energy_decomposition has free "// &
                           "atoms of its own.")
            return
         end if
      end if

      call core%get(analysis, "atom_charges", entry, found)
      if (found .and. associated(entry)) then
         split = .false.
         call core%get(analysis, "adaptation_split", flag, found)
         if (found .and. associated(flag)) then
            call core%info(flag, var_type=kind)
            if (kind == json_logical) call core%get(analysis, "adaptation_split", split)
         end if
         if (.not. split) then
            call core%get(analysis, "no_sharing", flag, found)
            if (found .and. associated(flag)) then
               call core%info(flag, var_type=kind)
               if (kind == json_logical) call core%get(analysis, "no_sharing", split)
            end if
         end if
         if (.not. split) then
            call core%get(analysis, "energy_decomposition", flag, found)
            if (found .and. associated(flag)) then
               call core%info(flag, var_type=kind)
               if (kind == json_logical) call core%get(analysis, "energy_decomposition", split)
            end if
         end if
         if (.not. split) then
            call error%set(ERROR_VALIDATION, "properties.bonding_analysis.atom_charges "// &
                           "says which free atoms a molecule is measured from and how "// &
                           "many electrons each keeps in the no-sharing wave function, "// &
                           "and none of energy_decomposition, no_sharing and "// &
                           "adaptation_split is on, so nothing would read it.")
            return
         end if
      end if

      call core%get(analysis, "no_sharing_ci", entry, found)
      if (.not. found .or. .not. associated(entry)) return
      call core%get(analysis, "no_sharing_ci", name)
      select case (lowered(trim(adjustl(name))))
      case ("transform", "resolve")
      case default
         call error%set(ERROR_VALIDATION, "properties.bonding_analysis.no_sharing_ci "// &
                        "is '"//trim(name)//"'. It chooses how the CI expansion over "// &
                        "quasi-atomic orbitals is obtained: 'transform' solves in the "// &
                        "molecular orbital basis and carries the vector across with "// &
                        "the orbital transformation, 'resolve' runs a second Davidson "// &
                        "in the quasi-atomic basis. Both describe the same wave "// &
                        "function.")
      end select
   end subroutine check_bonding_analysis

   subroutine validate_guess_group(core, root, error)
      !! The three rules that make `keywords.guess` unambiguous
      !!
      !!   1. `keywords.scf.guess` and `keywords.guess.type` must not both be
      !!      set. The second supersedes the first, and naming both is refused
      !!      rather than resolved by precedence.
      !!   2. `subscf` is only meaningful under `basis_set_projection`. Beside
      !!      any other guess it would be read, validated and then ignored.
      !!   3. `basis_set_projection` needs at least one step.
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: root
      type(error_t), intent(inout) :: error

      type(json_value), pointer :: keywords, guess, scf, subscf, steps, step
      character(len=:), allocatable :: gtype
      logical :: found, has_scf_guess, is_projection
      integer :: n_steps, i

      call core%get(root, "keywords", keywords, found)
      if (.not. found .or. .not. associated(keywords)) return
      call core%get(keywords, "guess", guess, found)
      if (.not. found .or. .not. associated(guess)) return

      has_scf_guess = .false.
      call core%get(keywords, "scf", scf, found)
      if (found .and. associated(scf)) then
         call core%get(scf, "guess", steps, has_scf_guess)
      end if

      call core%get(guess, "type", steps, found)
      if (found .and. associated(steps)) then
         call core%get(guess, "type", gtype)
      end if

      if (has_scf_guess .and. allocated(gtype)) then
         call error%set(ERROR_VALIDATION, "keywords.scf.guess and keywords.guess.type "// &
                        "both set the initial guess. Use keywords.guess.type; "// &
                        "keywords.scf.guess is the older spelling and is superseded.")
         return
      end if

      is_projection = .false.
      if (allocated(gtype)) is_projection = trim(adjustl(gtype)) == "basis_set_projection"

      call core%get(guess, "subscf", subscf, found)
      if (found .and. associated(subscf)) then
         if (.not. is_projection) then
            call error%set(ERROR_VALIDATION, "keywords.guess.subscf only means something "// &
                           "for type 'basis_set_projection'; beside any other guess it "// &
                           "would be read and then ignored")
            return
         end if
         call check_object(core, subscf, "keywords.guess.subscf", subscf_keys(), error)
         if (error%has_error()) return
         call core%get(subscf, "steps", steps, found)
         if (found .and. associated(steps)) then
            call core%info(steps, n_children=n_steps)
            do i = 1, n_steps
               call core%get_child(steps, i, step, found)
               if (.not. found .or. .not. associated(step)) cycle
               call check_object(core, step, &
                                 "keywords.guess.subscf.steps["//int_to_text(i - 1)//"]", &
                                 guess_step_keys(), error)
               if (error%has_error()) return
            end do
         end if
      end if

      if (is_projection) then
         n_steps = 0
         call core%get(guess, "subscf.steps", steps, found)
         if (found .and. associated(steps)) call core%info(steps, n_children=n_steps)
         if (n_steps < 1) then
            call error%set(ERROR_VALIDATION, "guess type 'basis_set_projection' needs "// &
                           "keywords.guess.subscf.steps with at least one basis to "// &
                           "converge before the target one")
            return
         end if
      end if
   end subroutine validate_guess_group

   subroutine check_cutoffs(core, root, error)
      !! Cutoff keys are n-mer names or decimal levels, so they get their own rule
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: root
      type(error_t), intent(inout) :: error

      type(json_value), pointer :: keywords, fragmentation, cutoffs, child
      character(len=:), allocatable :: name
      integer :: n_children, ichild, kind
      logical :: found

      call core%get(root, "keywords", keywords, found)
      if (.not. found .or. .not. associated(keywords)) return
      call core%get(keywords, "fragmentation", fragmentation, found)
      if (.not. found .or. .not. associated(fragmentation)) return
      call core%get(fragmentation, "cutoffs", cutoffs, found)
      if (.not. found .or. .not. associated(cutoffs)) return

      call core%info(cutoffs, n_children=n_children, var_type=kind)
      if (kind /= json_object) then
         call error%set(ERROR_VALIDATION, "keywords.fragmentation.cutoffs must be an object, and "// &
                        "the deck gives it "//json_type_name(kind)//".")
         return
      end if
      do ichild = 1, n_children
         call core%get_child(cutoffs, ichild, child, found)
         if (.not. found) cycle
         call core%info(child, name=name)
         if (.not. allocated(name)) cycle
         if (nmer_level(name) <= 0) then
            call error%set(ERROR_VALIDATION, "Unknown key "// &
                           quoted("keywords.fragmentation.cutoffs", name)// &
                           ". Use an n-mer name (dimer, trimer, tetramer, "// &
                           "pentamer, hexamer, heptamer, octamer) or a level "// &
                           "number of 2 or more")
            return
         end if
      end do
   end subroutine check_cutoffs

   subroutine check_molecules(core, root, error)
      !! Every molecule's keys, plus the cross-checks between its lists
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: root
      type(error_t), intent(inout) :: error

      type(json_value), pointer :: molecules, molecule
      integer :: n_molecules, imol
      logical :: found

      call core%get(root, "molecules", molecules, found)
      if (.not. found .or. .not. associated(molecules)) return

      call check_elements(core, molecules, "molecules", json_object, error)
      if (error%has_error()) return
      call core%info(molecules, n_children=n_molecules)
      if (n_molecules <= 0) then
         call error%set(ERROR_VALIDATION, "'molecules' must contain at least one entry")
         return
      end if

      do imol = 1, n_molecules
         call core%get_child(molecules, imol, molecule, found)
         if (.not. found) cycle
         call check_object(core, molecule, molecule_path(imol), molecule_keys(), error)
         if (error%has_error()) return
         call check_molecule_geometry(core, molecule, imol, error)
         if (error%has_error()) return
         call check_molecule_lists(core, molecule, molecule_path(imol), error)
         if (error%has_error()) return
         call check_molecule_fragments(core, molecule, imol, error)
         if (error%has_error()) return
      end do
   end subroutine check_molecules

   subroutine check_molecule_geometry(core, molecule, imol, error)
      !! Exactly one of `xyz` or `symbols` + `geometry`
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: molecule
      integer, intent(in) :: imol
      type(error_t), intent(inout) :: error

      logical :: has_xyz, has_symbols, has_geometry

      has_xyz = has_key(core, molecule, "xyz")
      has_symbols = has_key(core, molecule, "symbols")
      has_geometry = has_key(core, molecule, "geometry")

      if (has_xyz .and. (has_symbols .or. has_geometry)) then
         call error%set(ERROR_VALIDATION, molecule_path(imol)// &
                        ": give either 'xyz' or 'symbols' with 'geometry', not both")
         return
      end if
      if (.not. has_xyz) then
         if (.not. (has_symbols .and. has_geometry)) then
            call error%set(ERROR_VALIDATION, molecule_path(imol)// &
                           ": must give either 'xyz' or 'symbols' with 'geometry'")
            return
         end if
      end if
   end subroutine check_molecule_geometry

   subroutine check_molecule_lists(core, molecule, path, error)
      !! The lists of one molecule, and what each holds
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: molecule
      character(len=*), intent(in) :: path
      type(error_t), intent(inout) :: error

      type(json_value), pointer :: potentials
      integer :: kind
      logical :: found

      call check_list(core, molecule, path, "symbols", json_string, error)
      call check_list(core, molecule, path, "geometry", json_real, error)
      call check_list(core, molecule, path, "cell", json_real, error)
      call check_list_of_lists(core, molecule, path, "fragments", json_integer, error)
      call check_list(core, molecule, path, "fragment_charges", json_integer, error)
      call check_list(core, molecule, path, "fragment_multiplicities", json_integer, error)
      call check_list_of_lists(core, molecule, path, "connectivity", json_integer, error)
      if (error%has_error()) return

      ! One string may stand for the list.
      call core%get(molecule, "fragment_potentials", potentials, found)
      if (.not. found .or. .not. associated(potentials)) return
      call core%info(potentials, var_type=kind)
      if (kind == json_string) return
      call check_elements(core, potentials, path//".fragment_potentials", json_string, error)
   end subroutine check_molecule_lists

   subroutine check_molecule_fragments(core, molecule, imol, error)
      !! Parallel list lengths, and charges that add up
      !!
      !! Fragment charges summing to something other than the molecular charge
      !! is the one of these that produces a plausible wrong answer rather than
      !! a crash, which is why it is worth catching here.
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: molecule
      integer, intent(in) :: imol
      type(error_t), intent(inout) :: error

      type(json_value), pointer :: fragments, charges
      integer :: n_fragments, n_charges, n_mults, total, molecular_charge
      logical :: found

      call core%get(molecule, "fragments", fragments, found)
      if (.not. found .or. .not. associated(fragments)) return
      call core%info(fragments, n_children=n_fragments)
      if (n_fragments <= 0) then
         call error%set(ERROR_VALIDATION, molecule_path(imol)// &
                        ": 'fragments' must not be empty if it is given")
         return
      end if

      n_charges = child_count(core, molecule, "fragment_charges")
      if (n_charges > 0 .and. n_charges /= n_fragments) then
         call error%set(ERROR_VALIDATION, molecule_path(imol)// &
                        ": 'fragment_charges' has "//int_to_text(n_charges)// &
                        " entries for "//int_to_text(n_fragments)//" fragments")
         return
      end if

      n_mults = child_count(core, molecule, "fragment_multiplicities")
      if (n_mults > 0 .and. n_mults /= n_fragments) then
         call error%set(ERROR_VALIDATION, molecule_path(imol)// &
                        ": 'fragment_multiplicities' has "//int_to_text(n_mults)// &
                        " entries for "//int_to_text(n_fragments)//" fragments")
         return
      end if

      if (n_charges <= 0) return
      call core%get(molecule, "fragment_charges", charges, found)
      if (.not. found) return
      total = sum_integer_array(core, charges, n_charges)

      call core%get(molecule, "molecular_charge", molecular_charge, found)
      if (.not. found) return
      if (total /= molecular_charge) then
         call error%set(ERROR_VALIDATION, molecule_path(imol)// &
                        ": fragment charges sum to "//int_to_text(total)// &
                        " but the molecular charge is "//int_to_text(molecular_charge)// &
                        "; these must agree")
      end if
   end subroutine check_molecule_fragments

   ! ==========================================================================
   !  Helpers
   ! ==========================================================================

   pure subroutine allow(keys, name)
      !! Record a key an object may contain
      !!
      !! Stops rather than overflowing, naming the key that did it. These sets
      !! are built from literals at startup, so going over `MAX_KEYS` is a
      !! programming error and never something a deck can provoke.
      type(key_set_t), intent(inout) :: keys
      character(len=*), intent(in) :: name

      if (keys%n_allowed >= MAX_KEYS) then
         error stop "mqc_json_schema: allow-list is full; raise MAX_KEYS"
      end if
      keys%n_allowed = keys%n_allowed + 1
      keys%allowed(keys%n_allowed) = name
   end subroutine allow

   pure subroutine require(keys, name)
      !! Record a key an object must contain
      !!
      !! Required keys are also allowed ones, so every call here is paired with
      !! an `allow` above rather than implying it: the allow-list is what the
      !! error message offers the user.
      type(key_set_t), intent(inout) :: keys
      character(len=*), intent(in) :: name

      if (keys%n_required >= MAX_KEYS) then
         error stop "mqc_json_schema: required-list is full; raise MAX_KEYS"
      end if
      keys%n_required = keys%n_required + 1
      keys%required(keys%n_required) = name
   end subroutine require

   pure function is_allowed(keys, name) result(ok)
      type(key_set_t), intent(in) :: keys
      character(len=*), intent(in) :: name
      logical :: ok
      integer :: i

      ok = .false.
      do i = 1, keys%n_allowed
         if (trim(keys%allowed(i)) == trim(name)) then
            ok = .true.
            return
         end if
      end do
   end function is_allowed

   pure function allowed_list(keys) result(text)
      !! The allowed keys, for an error message that says what to write instead
      type(key_set_t), intent(in) :: keys
      character(len=:), allocatable :: text
      integer :: i

      text = ""
      do i = 1, keys%n_allowed
         if (i > 1) text = text//", "
         text = text//trim(keys%allowed(i))
      end do
   end function allowed_list

   pure function joined(path, name) result(text)
      !! `path.name`, or `name` at the root
      character(len=*), intent(in) :: path, name
      character(len=:), allocatable :: text

      if (len(path) == 0) then
         text = name
      else
         text = path//"."//name
      end if
   end function joined

   pure function quoted(path, name) result(text)
      !! A key named as the user would write it, with its parent path
      character(len=*), intent(in) :: path, name
      character(len=:), allocatable :: text

      if (len_trim(path) == 0) then
         text = "'"//trim(name)//"'"
      else
         text = "'"//trim(path)//"."//trim(name)//"'"
      end if
   end function quoted

   pure function molecule_path(imol) result(text)
      character(len=*), parameter :: PREFIX = "molecules["
      integer, intent(in) :: imol
      character(len=:), allocatable :: text

      ! Written 0-based to match how a user counts entries in the array.
      text = PREFIX//int_to_text(imol - 1)//"]"
   end function molecule_path

   function has_key(core, object, name) result(present_key)
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: object
      character(len=*), intent(in) :: name
      logical :: present_key

      type(json_value), pointer :: child

      call core%get(object, name, child, present_key)
      present_key = present_key .and. associated(child)
   end function has_key

   function child_count(core, object, name) result(n)
      !! Entries in `object.name`, or 0 when it is absent
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: object
      character(len=*), intent(in) :: name
      integer :: n

      type(json_value), pointer :: child
      logical :: found

      n = 0
      call core%get(object, name, child, found)
      if (.not. found .or. .not. associated(child)) return
      call core%info(child, n_children=n)
   end function child_count

   function sum_integer_array(core, array, n) result(total)
      type(json_core), intent(inout) :: core
      type(json_value), pointer, intent(in) :: array
      integer, intent(in) :: n
      integer :: total

      type(json_value), pointer :: element
      integer :: i, value
      logical :: found

      total = 0
      do i = 1, n
         call core%get_child(array, i, element, found)
         if (.not. found) cycle
         call core%get(element, value)
         total = total + value
      end do
   end function sum_integer_array

   pure function nmer_level(name) result(level)
      !! The n-mer level a cutoff key names, or 0 if it names none
      character(len=*), intent(in) :: name
      integer :: level

      integer :: status

      select case (trim(name))
      case ("dimer")
         level = 2
      case ("trimer")
         level = 3
      case ("tetramer")
         level = 4
      case ("pentamer")
         level = 5
      case ("hexamer")
         level = 6
      case ("heptamer")
         level = 7
      case ("octamer")
         level = 8
      case default
         read (name, *, iostat=status) level
         if (status /= 0 .or. level < 2) level = 0
      end select
   end function nmer_level

end module mqc_json_schema
