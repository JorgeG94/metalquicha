!! Reader for MQC JSON input files
module mqc_json_config_reader
   !! The only input reader. Parses a JSON deck into `mqc_config_t`.
   !!
   !! Three behaviours are not obvious from the schema alone:
   !!
   !!   * **A molecule gives either `xyz` or `symbols` + `geometry`, never
   !!     both.** The `xyz` path is resolved relative to the directory holding
   !!     the JSON file, not the working directory, so an input deck and its
   !!     geometries move together.
   !!   * **`is_broken` is derived, not declared.** A bond is broken when the
   !!     set of fragments containing atom i differs from the set containing
   !!     atom j. Nothing in the JSON says so; it falls out of the fragment
   !!     definitions. Comparing *sets* rather than asking whether both atoms
   !!     share some fragment is what makes it right when fragments overlap.
   !!   * **Absent keys leave defaults alone.** The `optional_*` accessors
   !!     write only when the key is present, so `mqc_config_types` holds the
   !!     defaults and nothing here restates them. Route two keys through one
   !!     local and the first one's value survives into the second.
   !!
   !! Atom indices are 0-based throughout, in the JSON and in the config, and
   !! are stored as read.
   !!
   !! Unknown keys, missing required ones, and the cross-checks between a
   !! molecule's parallel lists are `mqc_json_schema`'s job, run over the
   !! document before any of this. By the time the accessors below run, the
   !! deck is known to contain only keys this module knows about.
   use pic_io, only: to_char
   use pic_types, only: dp
   use mqc_program_limits, only: MAX_ELEMENT_SYMBOL_LEN, MAX_MBE_LEVEL, &
                                 MAX_ORBITAL_LABEL_LEN
   use mqc_geometry, only: geometry_type
   use mqc_error, only: error_t, ERROR_IO, ERROR_PARSE, ERROR_VALIDATION
   use pic_ascii, only: to_lower
   use mqc_calc_types, only: calc_type_from_string, calc_type_to_string, &
                             CALC_TYPE_UNKNOWN, CALC_TYPE_ENERGY, &
                             CALC_TYPE_INTERACTION_ENERGY, CALC_TYPE_HESSIAN, &
                             CALC_TYPE_GRADIENT, CALC_TYPE_COMPOSITE
   use mqc_basis_utils, only: normalize_basis_name
   use mqc_composite_types, only: fitting_set
   use mqc_calculation_defaults, only: N_COUPLING_TERMS, COUPLING_FC, COUPLING_SD, COUPLING_PSO, &
                                       COUPLING_DSO, &
                                       EFP_RESPONSE_AUTO, EFP_RESPONSE_DENSE, &
                                       EFP_RESPONSE_MATRIX_FREE, MIN_EXCITED_TOL, &
                                       HESSIAN_METHOD_ANALYTIC, HESSIAN_METHOD_SEMI_NUMERICAL, &
                                       HESSIAN_METHOD_NUMERICAL, RAMAN_METHOD_ANALYTIC, &
                                       RAMAN_METHOD_FIELD, RAMAN_METHOD_DISPLACEMENTS
   use mqc_method_types, only: parse_method_string, method_spin_scaling, &
                               method_wants_density_fitting, method_is_local, method_type_to_string, &
                               method_is_casci, METHOD_TYPE_UNKNOWN, &
                               METHOD_TYPE_MP2_F12, METHOD_TYPE_CCSD_F12, &
                               METHOD_TYPE_HF, METHOD_TYPE_DFT, METHOD_TYPE_MP2, &
                               METHOD_TYPE_CCSD_T_F12
   use mqc_cuest_iface, only: parse_backend_name, method_runs_on_cuest, BACKEND_CUEST, &
                              BACKEND_TERCO
   use mqc_terco_bridge, only: terco_backend_available
   use mqc_cuest_bridge, only: cuest_backend_available
   use mqc_config_types, only: mqc_config_t, input_fragment_t, bond_t
   use mqc_cube_config, only: CUBE_NONE, CUBE_OCCUPIED, CUBE_ALL, CUBE_LISTED
   use mqc_xyz_reader, only: read_xyz_file
   use mqc_json_schema, only: ensure_valid_json, json_type_name, json_type_fits
   use mqc_dispersion_names, only: dispersion_kind_is_known, DISPERSION_KINDS
   use mqc_dispersion_apply, only: dispersion_kind_available, dispersion_kind_option
   ! `json_integer` and `json_string` are imported here and not inside
   ! `read_neo`, where they are used: a routine-level `use json_module` in a
   ! module that already imports it makes ifx (2026.0, and 2025.3 before it)
   ! drop the default initialisation of every `json_file` local in the module
   ! -- the parser's procedure-pointer component comes up null and the first
   ! `load` jumps to address zero. gfortran is unaffected.
   use json_module, only: json_file, json_integer, json_string, json_object, &
                          json_array, json_logical, json_real
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   private

   public :: read_json_config_file  !! Parse a JSON input file into mqc_config_t
   public :: read_json_config_text  !! Parse settings from a JSON string, no molecules

   type, extends(json_file) :: deck_file_t
      !! A deck, and what was wrong with the first value of the wrong type
      character(len=:), allocatable :: wrong_type
         !! The whole message; unallocated while every value read had its type
   contains
      procedure :: destroy => deck_file_destroy
   end type deck_file_t

contains

   subroutine deck_file_destroy(me, destroy_core)
      !! Give back the document and what was found wrong with it
      class(deck_file_t), intent(inout) :: me
      logical, intent(in), optional :: destroy_core   !! As `json_file%destroy` takes it

      if (allocated(me%wrong_type)) deallocate (me%wrong_type)
      call me%json_file%destroy(destroy_core)
   end subroutine deck_file_destroy

   subroutine read_json_config_file(filename, config, error)
      !! Read and parse a JSON format input file
      character(len=*), intent(in) :: filename
      type(mqc_config_t), intent(out) :: config
      type(error_t), intent(out) :: error

      type(deck_file_t) :: json
      logical :: file_exists

      inquire (file=filename, exist=file_exists)
      if (.not. file_exists) then
         call error%set(ERROR_IO, "Input file not found: "//trim(filename))
         return
      end if

      call json%initialize()
      call json%load(filename=filename)
      if (json%failed()) then
         call error%set(ERROR_PARSE, "Could not parse JSON input file: "//trim(filename))
         call json%destroy()
         return
      end if

      ! Validate before reading, so a misspelled key is reported as itself
      ! rather than silently taking the default of the key it was meant to be.
      call ensure_valid_json(json%json_file, error)
      if (.not. error%has_error()) then
         call populate_config(json, directory_of(filename), config, error)
      end if
      ! Before any other error: that one may be of the default left in place.
      if (allocated(json%wrong_type)) call error%set(ERROR_VALIDATION, json%wrong_type)
      call json%destroy()

      if (error%has_error()) call error%add_context("mqc_json_config_reader:"//trim(filename))
   end subroutine read_json_config_file

   subroutine read_json_config_text(text, config, error)
      !! Parse settings -- method, driver, keywords -- from a JSON string
      !!
      !! The same document a deck uses, less the molecules: this is how a
      !! caller that already holds a system says what to *do* with it, and it is
      !! what crosses to the workers, so they go through the validator rather
      !! than around it.
      !!
      !! A molecules block is refused rather than ignored. It would otherwise
      !! be the geometry a caller believed they were running, silently losing
      !! to the one on the handle.
      character(len=*), intent(in) :: text
      type(mqc_config_t), intent(out) :: config
      type(error_t), intent(out) :: error

      type(deck_file_t) :: json

      call json%initialize()
      call json%deserialize(text)
      if (json%failed()) then
         call error%set(ERROR_PARSE, "Could not parse JSON settings")
         call json%destroy()
         return
      end if

      call ensure_valid_json(json%json_file, error, settings_only=.true.)
      if (.not. error%has_error()) then
         ! No base directory: an xyz path is only ever reached through a
         ! molecules block, which this mode does not have.
         call populate_config(json, "", config, error, settings_only=.true.)
      end if
      if (allocated(json%wrong_type)) call error%set(ERROR_VALIDATION, json%wrong_type)
      call json%destroy()

      if (error%has_error()) call error%add_context("mqc_json_config_reader:settings")
   end subroutine read_json_config_text

   subroutine populate_config(json, base_dir, config, error, settings_only)
      !! Fill every section of the config from an already-loaded document
      type(deck_file_t), intent(inout) :: json
      character(len=*), intent(in) :: base_dir  !! Directory holding the JSON, for xyz paths
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(out) :: error
      logical, intent(in), optional :: settings_only  !! Stop before molecules

      character(len=:), allocatable :: text
      character(len=:), allocatable :: method_name   !! `model.method`, as written
      integer :: n_mol, imol
      logical :: found, settings, found_fukui, found_charges, found_bond_orders
      logical :: backend_named

      ! The two defaults that are not declared on the type itself.
      config%log_level = "info"
      config%fragment_breakdown = "csv"

      ! ---- schema ----------------------------------------------------------
      call require_label(json, "schema.name", config%schema_name, error)
      if (error%has_error()) return
      call require_label(json, "schema.version", config%schema_version, error)
      if (error%has_error()) return
      call optional_int(json, "schema.index_base", config%index_base)
      call optional_string(json, "schema.units", config%units)
      if (.not. allocated(config%units)) config%units = "angstrom"

      ! ---- model -----------------------------------------------------------
      call require_string(json, "model.method", text, error)
      if (error%has_error()) return
      method_name = text
      config%method = parse_method_string(text)
      ! Refused here rather than by the factory, which can only `ERROR STOP` --
      ! survivable for a deck, and not for a driven run, where it takes the
      ! caller's interpreter down with it. The spelling still exists here, so
      ! this is also the only place that can quote it back.
      call check_method_supported(text, config%method, error)
      if (error%has_error()) return
      ! "scs-mp2" and "sos-mp2" parse to the same method type as "mp2", so the
      ! spin scaling has to be picked up here, while the spelling still exists.
      ! Left to the type alone they would run plain MP2 and report it as SCS.
      call method_spin_scaling(text, config%corr_scs, config%corr_scs_ss, config%corr_scs_os)
      ! Likewise "ri-mp2" and "df-mp2", which the method type cannot distinguish
      ! from "mp2". A later keyword can still turn it off.
      config%corr_density_fitting = method_wants_density_fitting(text)
      config%corr_local%enabled = method_is_local(text)
      ! And likewise "casci", which the method type cannot distinguish from
      ! "casscf" -- both are METHOD_TYPE_MCSCF, differing only in whether the
      ! orbitals are allowed to move. `keywords.mcscf.optimize_orbitals` below
      ! can still override it.
      config%mcscf_optimize_orbitals = .not. method_is_casci(text)
      call optional_string(json, "model.basis", config%basis)
      call optional_string(json, "model.ecp", config%ecp)
      call optional_string(json, "model.relativistic", config%relativistic)
      if (allocated(config%relativistic)) config%relativistic = to_lower(trim(adjustl(config%relativistic)))
      call optional_string(json, "model.aux_basis", config%aux_basis)
      call optional_logical(json, "model.cartesian", config%cartesian)
      call optional_string(json, "model.functional", config%functional)
      call optional_logical(json, "model.unrestricted", config%unrestricted)
      call optional_logical(json, "model.restricted_open", config%restricted_open)
      if (config%restricted_open .and. config%unrestricted) then
         call error%set(ERROR_VALIDATION, "model.restricted_open and "// &
                        "model.unrestricted are both set. They are two different "// &
                        "wavefunctions for the same open shell; choose one.")
         return
      end if

      ! ---- properties ------------------------------------------------------
      ! The `fukui` OBJECT is what asks for the analysis; `population` only
      ! says which charges. Defaulted here so the scheme the run used is a value
      ! in the config -- and so in the report and the JSON.
      call json%info("properties.fukui", found=found_fukui)
      if (found_fukui) then
         config%fukui_population = "hirshfeld"
         call optional_string(json, "properties.fukui.population", &
                              config%fukui_population)
         config%fukui_population = to_lower(trim(adjustl(config%fukui_population)))
         config%fukui_guess = "neutral"
         call optional_string(json, "properties.fukui.guess", config%fukui_guess)
         config%fukui_guess = to_lower(trim(adjustl(config%fukui_guess)))
         ! `properties.fukui.scf` is NOT read here. It is seeded from the
         ! resolved `keywords.scf`, which this routine has not reached yet, so
         ! it is read by `read_fukui_scf` below once those values exist.
      end if
      ! Same shape as `fukui`: the OBJECT is the request, `scheme` only says
      ! how, and it is defaulted here for the same reason.
      call json%info("properties.charges", found=found_charges)
      if (found_charges) then
         config%charges_scheme = "mulliken"
         call optional_string(json, "properties.charges.scheme", &
                              config%charges_scheme)
         config%charges_scheme = to_lower(trim(adjustl(config%charges_scheme)))
      end if
      ! And again: the object is the request, `scheme` only says which
      ! definition, defaulted here so the scheme the run used is a value in the
      ! config and travels into the report and the JSON beside the numbers.
      ! The object is the request, as for `charges`; it has no settings yet.
      call json%info("properties.natural_orbitals", found=config%natural_orbitals)
      call json%info("properties.intrinsic_orbitals", found=config%intrinsic_orbitals)
      call optional_int(json, "properties.intrinsic_orbitals.exponent", &
                        config%intrinsic_exponent)
      if (config%intrinsic_exponent /= 2 .and. config%intrinsic_exponent /= 4) then
         call error%set(ERROR_VALIDATION, "properties.intrinsic_orbitals.exponent must "// &
                        "be 2 (Pipek-Mezey) or 4 (the default)")
         return
      end if
      block
         character(len=:), allocatable :: density_text
         logical :: density_named
         call get_string(json, "properties.density", density_text, density_named)
         if (density_named .and. allocated(density_text)) then
            density_text = to_lower(trim(density_text))
            select case (density_text)
            case ("scf", "relaxed")
               config%properties_density = density_text
            case default
               call error%set(ERROR_VALIDATION, "properties.density '"//density_text// &
                              "' is not 'scf' or 'relaxed'")
               return
            end select
         end if
      end block
      call json%info("properties.bond_orders", found=found_bond_orders)
      if (found_bond_orders) then
         config%bond_order_scheme = "mayer"
         call optional_string(json, "properties.bond_orders.scheme", &
                              config%bond_order_scheme)
         config%bond_order_scheme = to_lower(trim(adjustl(config%bond_order_scheme)))
      end if
      ! The object is the request; `method` is its one setting.
      call json%info("properties.raman", found=config%raman)
      call read_raman_method(json, config, error)
      if (error%has_error()) return
      call json%info("properties.nmr", found=config%nmr_shielding)
      call read_nmr_probes(json, config, error)
      if (error%has_error()) return
      call json%info("properties.spin_spin_coupling", found=config%spin_spin_coupling)
      call read_coupling_terms(json, config, error)
      if (error%has_error()) return
      call json%info("properties.polarizability", found=config%polarizability)
      call json%info("properties.electric_field_gradient", &
                     found=config%electric_field_gradient)
      call optional_string(json, "properties.bonding_analysis.type", &
                           config%bonding_analysis)
      if (allocated(config%bonding_analysis)) then
         config%bonding_analysis = to_lower(trim(adjustl(config%bonding_analysis)))
      end if
      call optional_real(json, "properties.bonding_analysis.energy_threshold", &
                         config%bonding_threshold)
      call optional_logical(json, "properties.bonding_analysis.energy_decomposition", &
                            config%bonding_energy)
      call optional_logical(json, "properties.bonding_analysis.no_sharing", &
                            config%bonding_no_sharing)
      call optional_string(json, "properties.bonding_analysis.no_sharing_ci", &
                           config%bonding_no_sharing_ci)
      if (allocated(config%bonding_no_sharing_ci)) then
         config%bonding_no_sharing_ci = to_lower(trim(adjustl(config%bonding_no_sharing_ci)))
      end if
      call optional_string(json, "properties.bonding_analysis.minimal_basis", &
                           config%bonding_minimal_basis)
      if (allocated(config%bonding_minimal_basis)) then
         config%bonding_minimal_basis = to_lower(trim(adjustl(config%bonding_minimal_basis)))
      end if
      call optional_logical(json, "properties.bonding_analysis.adaptation_split", &
                            config%bonding_adaptation_split)
      call optional_string(json, "properties.bonding_analysis.free_atom", &
                           config%bonding_free_atom)
      if (allocated(config%bonding_free_atom)) then
         config%bonding_free_atom = to_lower(trim(adjustl(config%bonding_free_atom)))
      end if
      call read_atom_charges(json, config%bonding_atom_charges, error)
      if (error%has_error()) return
      call optional_logical(json, "properties.bonding_analysis.restrict_localization", &
                            config%bonding_restrict_localization)
      call optional_int(json, "properties.bonding_analysis.orientation_max_sweeps", &
                        config%bonding_max_sweeps)
      if (config%bonding_max_sweeps < 1) then
         call error%set(ERROR_VALIDATION, "properties.bonding_analysis.orientation_max_sweeps "// &
                        "must be at least 1, not "//to_char(config%bonding_max_sweeps)//".")
         return
      end if
      call read_bonding_cube(json, config, error)
      if (error%has_error()) return
      call read_bonding_molden(json, config, error)
      if (error%has_error()) return

      ! ---- driver ----------------------------------------------------------
      call require_string(json, "driver", text, error)
      if (error%has_error()) return
      config%calc_type = calc_type_from_string(text)
      if (config%calc_type == CALC_TYPE_UNKNOWN) then
         call error%set(ERROR_VALIDATION, "unknown driver '"//trim(text)// &
                        "'. Accepted: energy, gradient, hessian, optimize, "// &
                        "dynamics, makefp, conformers, interactionenergy, composite")
         return
      end if
      ! The points are fixed in space. A driver that moves the atoms would
      ! leave a ring's centre where the ring was.
      if (allocated(config%nmr_probes) .and. config%calc_type /= CALC_TYPE_ENERGY &
          .and. config%calc_type /= CALC_TYPE_GRADIENT &
          .and. config%calc_type /= CALC_TYPE_HESSIAN) then
         call error%set(ERROR_VALIDATION, "properties.nmr.probes needs driver 'Energy', "// &
                        "'Gradient' or 'Hessian': the points are fixed in space and "// &
                        "this driver moves the atoms.")
         return
      end if
      ! The field gradient is of one geometry, and only the Energy and
      ! Gradient drivers carry it to the output: a Hessian differenced from
      ! gradients computes it at every displaced geometry and writes none.
      if (config%electric_field_gradient .and. config%calc_type /= CALC_TYPE_ENERGY &
          .and. config%calc_type /= CALC_TYPE_GRADIENT) then
         call error%set(ERROR_VALIDATION, "properties.electric_field_gradient needs "// &
                        "driver 'Energy' or 'Gradient': it is the gradient at one "// &
                        "geometry, and no other driver writes it.")
         return
      end if
      ! An expectation value of a self-consistent density. A method with no
      ! such density on this path would finish and say nothing of it.
      if (config%electric_field_gradient .and. config%method /= METHOD_TYPE_HF &
          .and. config%method /= METHOD_TYPE_DFT) then
         call error%set(ERROR_VALIDATION, "properties.electric_field_gradient is "// &
                        "implemented for Hartree-Fock and Kohn-Sham, not for method '"// &
                        trim(method_type_to_string(config%method))//"'.")
         return
      end if
      ! Raman activities are a column beside the frequencies: without a
      ! Hessian there are no modes to project the polarizability onto.
      if (config%raman .and. config%calc_type /= CALC_TYPE_HESSIAN) then
         call error%set(ERROR_VALIDATION, "properties.raman needs driver 'Hessian': "// &
                        "the activities are computed per normal mode.")
         return
      end if
      ! Nothing else has a polarizability derivative, and a semi-empirical
      ! Hessian would otherwise finish with the column missing.
      if (config%raman .and. config%method /= METHOD_TYPE_HF &
          .and. config%method /= METHOD_TYPE_DFT) then
         call error%set(ERROR_VALIDATION, "properties.raman is implemented for "// &
                        "Hartree-Fock and Kohn-Sham (model.method 'hf' or 'dft').")
         return
      end if

      ! ---- system ----------------------------------------------------------
      ! Written straight into the config fields, which already hold the defaults
      ! set above. A shared local would carry the previous key's value forward
      ! whenever one is absent, since `optional_string` leaves its target alone
      ! rather than clearing it.
      call optional_string(json, "system.logger.level", config%log_level)
      call read_memory_budget(json, config, error)
      if (error%has_error()) return
      call optional_logical_seen(json, "system.gpu", config%gpu, config%gpu_set)
      call optional_logical(json, "system.skip_json_output", config%skip_json_output)
      call optional_logical(json, "system.unchecked_input", config%unchecked_input)
      call optional_string(json, "system.checkpoint", config%checkpoint_file)
      call optional_string(json, "system.fragment_breakdown", config%fragment_breakdown)

      ! ---- keywords --------------------------------------------------------
      call optional_int(json, "keywords.scf.maxiter", config%scf_maxiter)
      call named(json, "keywords.scf.maxiter", config%scf_maxiter_set)
      call optional_real(json, "keywords.scf.tolerance", config%scf_tolerance)
      call named(json, "keywords.scf.tolerance", config%scf_tolerance_set)
      call optional_real(json, "keywords.scf.density_tolerance", config%scf_density_tolerance)
      call optional_real(json, "keywords.scf.gradient_tolerance", config%scf_gradient_tolerance)
      call optional_real(json, "keywords.scf.level_shift", config%scf_level_shift)
      call optional_logical(json, "keywords.scf.diis", config%scf_use_diis)
      call optional_int(json, "keywords.scf.diis_size", config%scf_diis_size)
      call optional_real(json, "keywords.scf.linear_dependence_threshold", &
                         config%scf_linear_dependence)
      call named(json, "keywords.scf.density_tolerance", config%scf_density_tolerance_set)
      call optional_string(json, "keywords.scf.guess", config%scf_guess)
      call optional_string(json, "keywords.scf.accelerator", config%scf_accelerator)
      call read_scf_eri_path(json, config, error)
      if (error%has_error()) return
      call optional_string(json, "keywords.scf.convergence_metric", &
                           config%scf_convergence_metric)
      call optional_logical(json, "keywords.scf.incremental_fock", config%scf_incremental_fock)
      call optional_logical(json, "keywords.scf.stability", config%scf_stability)
      call optional_real(json, "keywords.scf.stability_tolerance", &
                         config%scf_stability_tolerance)
      call optional_int(json, "keywords.scf.stability_maxiter", &
                        config%scf_stability_maxiter)
      call optional_logical(json, "keywords.scf.second_order", config%scf_second_order)
      call optional_real(json, "keywords.scf.soscf_start", config%scf_soscf_start)
      call optional_logical(json, "keywords.scf.gdm", config%scf_gdm)
      call optional_real(json, "keywords.scf.gdm_start", config%scf_gdm_start)
      call optional_real(json, "keywords.scf.gdm_max_rotation", &
                         config%scf_gdm_max_rotation)
      call optional_string(json, "keywords.guess.type", config%guess_type)
      call read_guess_steps(json, config, error)
      if (error%has_error()) return
      call optional_logical(json, "keywords.scf.allow_crap_scf", config%allow_crap_scf)

      ! After `keywords.scf`: the ion settings are *seeded* from the neutral's
      ! before the deck is consulted, so "the deck did not say" needs no
      ! sentinel -- the field still holds what it inherited.
      call read_fukui_scf(json, config)
      call optional_logical(json, "keywords.scf.density_fitting", &
                            config%scf_density_fitting)
      call read_scf_exchange(json, config, error)
      if (error%has_error()) return
      ! MAKEFP's own group: the response solve and the screening fit. Nothing
      ! here is an SCF setting -- that is `keywords.scf`, which it reads.
      call optional_real(json, "keywords.efp.dynamic_tolerance", &
                         config%efp_dynamic_tolerance)
      call optional_int(json, "keywords.efp.dynamic_maxiter", config%efp_dynamic_maxiter)
      call optional_logical(json, "keywords.efp.allow_crap_response", &
                            config%efp_allow_crap_response)
      call optional_int(json, "keywords.efp.response_batch", config%efp_response_batch)
      call optional_real(json, "keywords.efp.vdw_scale", config%efp_vdw_scale)
      call read_efp_response(json, config, error)
      if (error%has_error()) return
      call read_efp_dispersion(json, config, error)
      if (error%has_error()) return
      call read_neo(json, config, error)
      if (error%has_error()) return
      call optional_logical(json, "keywords.correlation.freeze_core", &
                            config%corr_freeze_core)
      call optional_int(json, "keywords.correlation.n_frozen_core", &
                        config%corr_n_frozen_core)
      ! After the method name, so an explicit keyword wins over the spelling.
      call optional_logical(json, "keywords.correlation.density_fitting", &
                            config%corr_density_fitting)

      ! A fitted SCF needs a basis to fit against, and must name its own rather
      ! than inherit a JK set that is wrong for some of what asks for fitting.
      ! `aux_basis` is unallocated exactly when `model.aux_basis` was absent.
      if (config%scf_density_fitting .and. .not. allocated(config%aux_basis)) then
         call error%set(ERROR_VALIDATION, "keywords.scf.density_fitting is on but no "// &
                        "auxiliary basis was given; set model.aux_basis")
         return
      end if

      call read_spin_scaling(json, config)
      call read_correlation_basis(json, config, error)
      if (error%has_error()) return
      call read_local_correlation(json, config, error)
      if (error%has_error()) return
      call read_f12(json, method_name, config, error)
      if (error%has_error()) return
      call read_f12_variant(json, method_name, config, error)
      if (error%has_error()) return
      call optional_int(json, "keywords.cc.maxiter", config%cc_maxiter)
      call optional_real(json, "keywords.cc.tolerance", config%cc_tolerance)
      call optional_logical(json, "keywords.cc.diis", config%cc_diis)
      call optional_int(json, "keywords.cc.diis_size", config%cc_diis_size)
      call optional_logical(json, "keywords.cc.spin_adapted", config%cc_spin_adapted)
      ! Recorded as "was it named" as well as "what was it": the method name is
      ! the usual source of this and only an explicit keyword may override it,
      ! which `optional_logical` alone cannot tell from an absent key.
      call optional_logical_seen(json, "keywords.cc.triples", config%cc_triples, &
                                 config%cc_triples_set)
      call read_avas_orbitals(json, config, error)
      call read_ormas_partition(json, config, error)
      if (error%has_error()) return
      call optional_real(json, "keywords.mcscf.avas.threshold", &
                         config%mcscf_avas_threshold)
      call optional_logical(json, "keywords.mcscf.full_valence", config%mcscf_full_valence)
      call optional_int(json, "keywords.mcscf.n_active_electrons", &
                        config%mcscf_n_active_electrons)
      call optional_int(json, "keywords.mcscf.n_active_orbitals", &
                        config%mcscf_n_active_orbitals)
      call optional_int(json, "keywords.mcscf.n_inactive_orbitals", &
                        config%mcscf_n_inactive_orbitals)
      call optional_int(json, "keywords.mcscf.max_macro_iter", config%mcscf_max_macro_iter)
      call optional_real_seen(json, "keywords.mcscf.orbital_convergence", &
                              config%mcscf_orbital_convergence, &
                              config%mcscf_orbital_convergence_set)
      ! Plain `optional_logical` rather than the `_seen` variant the triples
      ! use: the field already holds what the method spelling implied, so
      ! "present wins over the name, absent loses to it" falls out without a
      ! second flag. The triples need `_seen` because their default is settled
      ! in the adapter, one hop after the spelling has been discarded.
      call optional_logical(json, "keywords.mcscf.optimize_orbitals", &
                            config%mcscf_optimize_orbitals)
      call optional_logical(json, "keywords.mcscf.freeze_core", config%mcscf_freeze_core)
      call optional_int(json, "keywords.mcscf.n_frozen_core", config%mcscf_n_frozen_core)
      call optional_string(json, "keywords.mcscf.checkpoint", config%mcscf_checkpoint)
      call read_mcscf_state_averaging(json, config, error)
      if (error%has_error()) return
      call read_mcscf_pt2(json, config, error)
      if (error%has_error()) return
      call optional_int(json, "keywords.dft.grid_level", config%dft_grid_level)
      call optional_int(json, "keywords.dft.nlc_grid_level", &
                        config%dft_nlc_grid_level)
      call optional_real(json, "keywords.dft.screening_tolerance", &
                         config%dft_screening_tolerance)
      call optional_real(json, "keywords.dft.small_rho_cutoff", &
                         config%dft_small_rho_cutoff)
      call optional_int(json, "keywords.dft.block_size", config%dft_block_size)
      call read_dft_dispersion(json, config, error)
      if (error%has_error()) return
      block
         ! Read into a deferred-length local, since the config field is fixed
         ! width and `optional_string` takes an allocatable.
         character(len=:), allocatable :: backend_text
         call get_string(json, "backend", backend_text, backend_named)
         if (backend_named .and. allocated(backend_text)) config%backend = backend_text
      end block
      ! The continuum is switched on by the presence of the block rather than by
      ! a flag inside it: a deck that names a dielectric wants solvent, and a
      ! separate "enabled" would let the two disagree.
      call json%info("keywords.pcm", found=found)
      config%pcm_enabled = found
      block
         ! Read into a deferred-length local, since the config field is fixed
         ! width and `optional_string` takes an allocatable.
         character(len=:), allocatable :: pcm_method_text
         logical :: pcm_method_named
         call get_string(json, "keywords.pcm.method", pcm_method_text, pcm_method_named)
         if (pcm_method_named .and. allocated(pcm_method_text)) then
            config%pcm_method = pcm_method_text
         end if
      end block
      block
         character(len=:), allocatable :: scheme_text
         logical :: scheme_named
         call get_string(json, "keywords.pcm.correlation", scheme_text, scheme_named)
         if (scheme_named .and. allocated(scheme_text)) then
            scheme_text = to_lower(trim(scheme_text))
            select case (scheme_text)
            case ("none", "pte", "ptd")
               config%pcm_correlation = scheme_text
            case default
               call error%set(ERROR_VALIDATION, "keywords.pcm.correlation '"// &
                              scheme_text//"' is not one of 'none', 'pte' or 'ptd'")
               return
            end select
         end if
      end block
      call optional_real(json, "keywords.pcm.dielectric", config%pcm_dielectric)
      call optional_int(json, "keywords.pcm.angular_points", config%pcm_angular_points)
      call optional_real(json, "keywords.pcm.radii_scale", config%pcm_radii_scale)
      call optional_real(json, "keywords.pcm.zeta", config%pcm_zeta)
      call optional_real(json, "keywords.pcm.tolerance", config%pcm_tolerance)
      call optional_int(json, "keywords.pcm.max_iter", config%pcm_max_iter)
      ! Both spellings are now in hand, so the GPU request can be settled and
      ! checked against what this build and this method can actually do. After
      ! `keywords.pcm`, which decides whether a backend can take the deck at all.
      call resolve_gpu_request(config, backend_named, error)
      if (error%has_error()) return
      call optional_int(json, "keywords.dft.radial_points", config%dft_radial_points)
      call optional_int(json, "keywords.dft.angular_points", config%dft_angular_points)

      ! Both spellings of the displacement key are accepted.
      call optional_real(json, "keywords.hessian.finite_difference_displacement", &
                         config%hessian_displacement)
      call optional_real(json, "keywords.hessian.displacement", config%hessian_displacement)
      call optional_real(json, "keywords.hessian.temperature", config%hessian_temperature)
      call optional_real(json, "keywords.hessian.pressure", config%hessian_pressure)
      call optional_real(json, "keywords.hessian.response_tolerance", &
                         config%hessian_response_tol)
      call optional_int(json, "keywords.hessian.response_max_iter", &
                        config%hessian_response_max_iter)
      call optional_int(json, "keywords.hessian.response_batch", config%hessian_response_batch)
      call read_hessian_method(json, config, error)
      if (error%has_error()) return

      call read_composite(json, config, error)
      if (error%has_error()) return

      call read_excited_states(json, config, error)
      if (error%has_error()) return

      call optional_real(json, "keywords.aimd.dt", config%aimd_dt)
      call optional_real(json, "keywords.aimd.timestep", config%aimd_dt)
      call optional_int(json, "keywords.aimd.nsteps", config%aimd_nsteps)
      call optional_int(json, "keywords.aimd.steps", config%aimd_nsteps)
      call optional_real(json, "keywords.aimd.initial_temperature", config%aimd_initial_temperature)
      call optional_real(json, "keywords.aimd.temperature", config%aimd_initial_temperature)
      call optional_int(json, "keywords.aimd.output_frequency", config%aimd_output_frequency)
      call optional_int(json, "keywords.aimd.output_freq", config%aimd_output_frequency)
      call optional_string(json, "keywords.aimd.thermostat", config%aimd_thermostat)
      call optional_real_or_absent(json, "keywords.aimd.thermostat_temperature", &
                                   config%aimd_thermostat_temperature)
      call optional_real_or_absent(json, "keywords.aimd.relaxation_time", &
                                   config%aimd_relaxation_time)
      call optional_int(json, "keywords.aimd.seed", config%aimd_seed)
      call optional_string(json, "keywords.aimd.restart", config%aimd_restart)
      call optional_int(json, "keywords.aimd.restart_frequency", config%aimd_restart_frequency)
      call optional_logical(json, "keywords.aimd.freeze_terms", config%aimd_freeze_terms)
      call optional_int(json, "keywords.aimd.refresh_terms", config%aimd_refresh_terms)
      call optional_real_or_absent(json, "keywords.aimd.thermostat_final_temperature", &
                                   config%aimd_final_temperature)
      call optional_int_or_absent(json, "keywords.aimd.chain_length", config%aimd_chain_length)
      call optional_string(json, "keywords.aimd.barostat", config%aimd_barostat)
      call optional_real_or_absent(json, "keywords.aimd.pressure", config%aimd_pressure)
      call optional_real_or_absent(json, "keywords.aimd.barostat_time", config%aimd_barostat_time)
      call optional_real_or_absent(json, "keywords.aimd.compressibility", &
                                   config%aimd_compressibility)
      call optional_real_or_absent(json, "keywords.aimd.confinement_radius", &
                                   config%aimd_confinement_radius)
      call optional_real_or_absent(json, "keywords.aimd.confinement_force_constant", &
                                   config%aimd_confinement_force_constant)

      ! Geometry optimization. Both spellings of the two that have an obvious
      ! synonym, the way the hessian and aimd blocks above accept theirs.
      call optional_int(json, "keywords.optimization.max_steps", config%opt_max_steps)
      call optional_int(json, "keywords.optimization.steps", config%opt_max_steps)
      call optional_real(json, "keywords.optimization.gradient_tolerance", &
                         config%opt_gradient_tolerance)
      call optional_real(json, "keywords.optimization.tolerance", config%opt_gradient_tolerance)
      call optional_real(json, "keywords.optimization.energy_tolerance", &
                         config%opt_energy_tolerance)
      call optional_real(json, "keywords.optimization.max_step", config%opt_max_step)
      call optional_string(json, "keywords.optimization.coordinates", config%opt_coordinates)
      call optional_string(json, "keywords.optimization.coordinate_system", config%opt_coordinates)
      call optional_string(json, "keywords.optimization.algorithm", config%opt_algorithm)
      call optional_string(json, "keywords.optimization.optimizer", config%opt_algorithm)
      call optional_int(json, "keywords.optimization.lbfgs_memory", config%opt_lbfgs_memory)
      call optional_int(json, "keywords.optimization.print_level", config%opt_print_level)
      call optional_logical(json, "keywords.optimization.trajectory", config%opt_trajectory)
      call optional_logical(json, "keywords.optimization.freeze_terms", config%opt_freeze_terms)
      call optional_logical(json, "keywords.optimization.hess_end", config%opt_hess_end)
      call optional_string(json, "keywords.optimization.hessian_update", &
                           config%opt_hessian_update)
      call optional_string(json, "keywords.optimization.target", config%opt_target)
      call optional_string(json, "keywords.optimization.endpoint", config%opt_endpoint)
      call optional_string(json, "keywords.optimization.neb_endpoints", config%opt_neb_ends)
      call optional_int(json, "keywords.optimization.images", config%opt_n_images)
      call optional_real(json, "keywords.optimization.neb_spring", config%opt_neb_spring)
      call optional_string(json, "keywords.optimization.saddle_method", &
                           config%opt_saddle_method)
      call optional_real(json, "keywords.optimization.dimer_separation", &
                         config%opt_dimer_separation)
      call optional_int(json, "keywords.optimization.dimer_max_rotations", &
                        config%opt_dimer_max_rotations)
      call optional_real(json, "keywords.optimization.dimer_rotation_tolerance", &
                         config%opt_dimer_rot_tol)
      call optional_int(json, "keywords.optimization.zero_modes", config%opt_zero_modes)
      call optional_real(json, "keywords.optimization.soft_mode_threshold", &
                         config%opt_soft_modes)
      call optional_logical(json, "keywords.optimization.connect", config%opt_connect)
      call optional_real(json, "keywords.optimization.connect_distort", &
                         config%opt_connect_distort)
      call optional_real(json, "keywords.optimization.timestep", config%opt_timestep)
      call optional_real(json, "keywords.optimization.friction", config%opt_friction)
      call optional_real(json, "keywords.optimization.friction_factor", &
                         config%opt_friction_factor)
      call optional_real(json, "keywords.optimization.friction_rising", &
                         config%opt_friction_rising)
      call read_conical_intersection(json, config, error)
      if (error%has_error()) return
      call read_frozen_atoms(json, config, error)
      if (error%has_error()) return
      call read_constraints(json, config, error)
      if (error%has_error()) return

      call optional_string(json, "keywords.xtb.solvent", config%solvent)
      call optional_string(json, "keywords.xtb.solvation_model", config%solvation_model)
      call optional_logical(json, "keywords.xtb.use_cds", config%use_cds)
      call optional_logical(json, "keywords.xtb.use_shift", config%use_shift)
      call optional_real(json, "keywords.xtb.dielectric", config%dielectric)
      call optional_int(json, "keywords.xtb.cpcm_nang", config%cpcm_nang)
      call optional_real(json, "keywords.xtb.cpcm_rscale", config%cpcm_rscale)

      call read_fragmentation(json, config, error)
      if (error%has_error()) return
      call read_efmo(json, config, error)
      if (error%has_error()) return

      ! ---- molecules -------------------------------------------------------
      settings = .false.
      if (present(settings_only)) settings = settings_only

      call json%info("molecules", found=found, n_children=n_mol)
      if (settings) then
         if (found) then
            call error%set(ERROR_VALIDATION, "settings must not define 'molecules': the "// &
                           "system comes from the handle, so a geometry given here would "// &
                           "be read, validated, and then quietly discarded")
            return
         end if
         call check_excited_states_run(config, error)
         if (error%has_error()) return
         call check_interaction_energy_run(config, error)
         if (error%has_error()) return
         call check_bonding_files_run(config, error)
         return
      end if
      if (.not. found .or. n_mol <= 0) then
         call error%set(ERROR_VALIDATION, "Missing or empty required key: molecules")
         return
      end if

      if (n_mol == 1) then
         ! Single-molecule mode: the fields live at the top of the config and
         ! nmol stays 0, which is what every consumer keys off.
         config%nmol = 0
         call read_molecule(json, "molecules(1)", base_dir, config%charge, &
                            config%multiplicity, config%geometry, config%nfrag, &
                            config%fragments, config%uniform_system, config%nbonds, &
                            config%nbroken, config%bonds, error)
         if (error%has_error()) return
         call read_cell(json, config, error)
         if (error%has_error()) return
      else
         config%nmol = n_mol
         allocate (config%molecules(n_mol))
         do imol = 1, n_mol
            call json%info("molecules("//int_to_key(imol)//").cell", found=found)
            if (found) then
               call error%set(ERROR_VALIDATION, "a periodic cell needs a deck with one molecule")
               return
            end if
            call read_molecule(json, "molecules("//int_to_key(imol)//")", base_dir, &
                               config%molecules(imol)%charge, &
                               config%molecules(imol)%multiplicity, &
                               config%molecules(imol)%geometry, &
                               config%molecules(imol)%nfrag, &
                               config%molecules(imol)%fragments, &
                               config%molecules(imol)%uniform_system, &
                               config%molecules(imol)%nbonds, &
                               config%molecules(imol)%nbroken, &
                               config%molecules(imol)%bonds, error)
            if (error%has_error()) return
         end do
      end if

      ! Last, because these are the only checks that need the driver, the
      ! fragmentation block and the molecules together.
      call check_excited_states_run(config, error)
      if (error%has_error()) return
      call check_cosx_run(config, error)
      if (error%has_error()) return
      call check_state_averaged_run(config, error)
      if (error%has_error()) return
      call check_atomic_partition_run(config, error)
      if (error%has_error()) return
      call check_orbital_checkpoint(config, error)
      if (error%has_error()) return
      call check_frozen_core_run(config, error)
      if (error%has_error()) return
      call check_interaction_energy_run(config, error)
      if (error%has_error()) return
      call check_bonding_files_run(config, error)
   end subroutine populate_config

   subroutine read_cell(json, config, error)
      !! `molecules[0].cell`, kept as the numbers the deck gives
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      logical :: found

      call json%info("molecules(1).cell", found=found)
      if (.not. found) return
      call json%get("molecules(1).cell", config%cell, found)
      if (.not. found .or. .not. allocated(config%cell)) then
         call error%set(ERROR_VALIDATION, "molecules[0].cell has to be a flat list of 3, 6 or 9 "// &
                        "numbers")
      end if
   end subroutine read_cell

   subroutine read_reference_fragment(json, config, error)
      !! `keywords.fragmentation.reference_fragment`, a 0-based fragment index
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      character(len=*), parameter :: PATH = "keywords.fragmentation.reference_fragment"
      logical :: found

      call json%info(PATH, found=found)
      if (.not. found) return
      config%reference_fragment_set = .true.
      call require_int(json, PATH, config%reference_fragment, error)
      if (error%has_error()) return
      if (config%reference_fragment < 0) then
         call error%set(ERROR_VALIDATION, PATH//" is "// &
                        int_to_key(config%reference_fragment)//", and it is 0-based -- "// &
                        "the first fragment in 'fragments' is 0 -- so it cannot be negative.")
      end if
   end subroutine read_reference_fragment

   subroutine check_interaction_energy_run(config, error)
      !! The driver and the keyword that together ask for an interaction energy
      !!
      !! `driver: "InteractionEnergy"` says what is computed and
      !! `keywords.fragmentation.reference_fragment` says which fragment it is
      !! computed for. Each is meaningless without the other, and each is
      !! refused alone rather than ignored.
      !!
      !! What depends on the partition and the expansion -- the level, the
      !! index's upper bound, the method -- is `check_interaction_energy_support`
      !! in the adapter, which the driver calls again for callers that never
      !! come through a deck.
      type(mqc_config_t), intent(in) :: config
      type(error_t), intent(inout) :: error

      logical :: wants_interaction

      wants_interaction = config%calc_type == CALC_TYPE_INTERACTION_ENERGY

      if (wants_interaction .and. .not. config%reference_fragment_set) then
         call error%set(ERROR_VALIDATION, 'driver "InteractionEnergy" needs '// &
                        "keywords.fragmentation.reference_fragment: the 0-based index "// &
                        "of the fragment whose interactions are wanted. Every many-body "// &
                        "term that contains that fragment is computed and reported; "// &
                        "without one there is nothing to select them by.")
         return
      end if

      ! An Energy deck carrying a reference fragment would otherwise run the
      ! full expansion and look as though it had honoured it.
      if (config%reference_fragment_set .and. .not. wants_interaction) then
         call error%set(ERROR_VALIDATION, "keywords.fragmentation.reference_fragment "// &
                        'is only read by driver "InteractionEnergy", and this deck asks '// &
                        "for driver '"//calc_type_to_string(config%calc_type)//"'. It "// &
                        "would be ignored and the full expansion run. Set the driver to "// &
                        '"InteractionEnergy", or remove reference_fragment.')
         return
      end if

      if (wants_interaction .and. config%nmol > 0) then
         call error%set(ERROR_VALIDATION, 'driver "InteractionEnergy" takes one molecule, '// &
                        "and this deck has "//int_to_key(config%nmol)//". A reference "// &
                        "fragment is a position in one molecule's 'fragments' list, so "// &
                        "it would name a different fragment -- or none -- in each of the "// &
                        "others. Give each molecule its own deck.")
         return
      end if
   end subroutine check_interaction_energy_run

   subroutine check_excited_states_run(config, error)
      !! Refuse `keywords.excited_states` where the spectrum would be discarded
      !!
      !! The solve happens on the converged orbitals of an SCF, and every
      !! driver reaches the same SCF. A finite-difference Hessian would pay a
      !! full Davidson per displacement, a geometry optimization one per step,
      !! and a fragmented run one per fragment -- and none of those roots is
      !! ever read: only the unfragmented workflow copies a spectrum out of
      !! the result. So the combination is refused by name here, at the first
      !! place that knows both the driver and the partition, rather than
      !! computed and dropped further down.
      !!
      !! Excited-state derivatives are Layer 8 of the TDDFT plan -- a Z-vector
      !! solve and a relaxed density, not this solve run more times.
      type(mqc_config_t), intent(in) :: config
      type(error_t), intent(inout) :: error

      if (config%excited_n_states <= 0) return

      if (config%calc_type /= CALC_TYPE_ENERGY) then
         call error%set(ERROR_VALIDATION, "driver '"// &
                        calc_type_to_string(config%calc_type)//"' cannot be combined "// &
                        "with keywords.excited_states. The excitation solve runs on "// &
                        "the converged orbitals of each SCF this driver takes, so a "// &
                        "finite-difference Hessian would pay a full Davidson per "// &
                        "displacement and an optimization one per step, and nothing "// &
                        "reads the roots back -- only an energy run writes a "// &
                        "spectrum. Excited-state gradients are Layer 8 of the TDDFT "// &
                        "plan (a Z-vector solve for the relaxed density), not this "// &
                        "solve repeated. Use driver 'energy', or drop the block.")
         return
      end if

      ! Fragments with no expansion over them is the unfragmented path, and
      ! reads the spectrum like any other.
      if (is_fragmented(config)) then
         call error%set(ERROR_VALIDATION, "keywords.excited_states cannot be combined "// &
                        "with a fragmented calculation. Every fragment would converge "// &
                        "its own spectrum and every one of them would be thrown away: "// &
                        "the many-body expansion sums energies, and there is no "// &
                        "expansion of an excitation energy here to sum them into. Run "// &
                        "the whole system unfragmented, or drop the block.")
         return
      end if
   end subroutine check_excited_states_run

   subroutine read_scf_exchange(json, config, error)
      !! `keywords.scf.exchange`: "exact" (the default) or "cosx"
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: text
      logical :: found, grid_named, final_named

      call get_string(json, "keywords.scf.exchange", text, found)
      if (found .and. allocated(text)) then
         select case (to_lower(trim(adjustl(text))))
         case ("exact")
            config%scf_cosx = .false.
         case ("cosx")
            config%scf_cosx = .true.
         case default
            call error%set(ERROR_VALIDATION, "keywords.scf.exchange is '"//trim(text)// &
                           "'. Accepted: 'exact' or 'cosx'.")
            return
         end select
      end if

      call optional_int(json, "keywords.scf.cosx_grid", config%scf_cosx_grid, &
                        was_named=grid_named)
      call optional_logical_seen(json, "keywords.scf.cosx_final_grid", &
                                 config%scf_cosx_final_grid, final_named)
      ! Either one without the exchange it configures would be read, carried
      ! and never used.
      if ((grid_named .or. final_named) .and. .not. config%scf_cosx) then
         call error%set(ERROR_VALIDATION, "keywords.scf.cosx_grid and "// &
                        "cosx_final_grid configure chain-of-spheres exchange and do "// &
                        "nothing without it. Set keywords.scf.exchange to 'cosx', or "// &
                        "drop them.")
         return
      end if
      if (config%scf_cosx_grid < 1 .or. config%scf_cosx_grid > 3) then
         call error%set(ERROR_VALIDATION, "keywords.scf.cosx_grid is "// &
                        to_char(config%scf_cosx_grid)//" and must be 1, 2 or 3.")
         return
      end if
   end subroutine read_scf_exchange

   subroutine check_cosx_run(config, error)
      !! Refuse `keywords.scf.exchange: "cosx"` where nothing implements it
      !!
      !! Chain-of-spheres exchange exists for a restricted Hartree-Fock or
      !! global-hybrid energy on the CPU backend, beside a fitted Coulomb
      !! matrix. Everything else is named here, where the deck's own spellings
      !! are still in hand; the backend refuses the cases only it can see.
      type(mqc_config_t), intent(in) :: config
      type(error_t), intent(inout) :: error

      character(len=*), parameter :: KEY = "keywords.scf.exchange 'cosx'"
      integer :: backend_kind

      if (.not. config%scf_cosx) return

      if (.not. config%scf_density_fitting) then
         call error%set(ERROR_VALIDATION, KEY//" is the exchange half of RIJCOSX and "// &
                        "needs the fitted Coulomb matrix beside it. Set "// &
                        "keywords.scf.density_fitting to true and name model.aux_basis.")
         return
      end if
      if (config%method == METHOD_TYPE_MP2) then
         ! Fitted MP2 takes the reference's orbitals and energies and nothing
         ! else, so any converged reference will do.
         if (.not. config%corr_density_fitting) then
            call error%set(ERROR_VALIDATION, KEY//" with conventional MP2 is not wired "// &
                           "up. Use 'ri-mp2' or 'dlpno-mp2'.")
            return
         end if
      else if (config%method /= METHOD_TYPE_HF .and. config%method /= METHOD_TYPE_DFT) then
         call error%set(ERROR_VALIDATION, KEY//" is implemented for Hartree-Fock, DFT "// &
                        "and fitted MP2 only, and the method is '"// &
                        trim(method_type_to_string(config%method))//"'.")
         return
      end if
      if (config%calc_type /= CALC_TYPE_ENERGY) then
         call error%set(ERROR_VALIDATION, KEY//" gives an energy only: driver '"// &
                        calc_type_to_string(config%calc_type)//"' needs the derivative "// &
                        "of the quadrature, which is not implemented. Use driver "// &
                        "'energy', or keywords.scf.exchange 'exact'.")
         return
      end if
      if (config%unrestricted) then
         call error%set(ERROR_VALIDATION, KEY//" is implemented for a restricted "// &
                        "reference only.")
         return
      end if
      if (config%excited_n_states > 0) then
         call error%set(ERROR_VALIDATION, KEY//" cannot be combined with "// &
                        "keywords.excited_states: the response kernel is built from "// &
                        "the exact exchange, not the one the reference was converged "// &
                        "with.")
         return
      end if
      if (config%scf_stability) then
         call error%set(ERROR_VALIDATION, KEY//" cannot be combined with "// &
                        "keywords.scf.stability: the orbital Hessian is built from "// &
                        "the exact exchange, not the one the reference was converged "// &
                        "with.")
         return
      end if
      if (config%scf_second_order) then
         call error%set(ERROR_VALIDATION, KEY//" cannot be combined with "// &
                        "keywords.scf.second_order: the Newton step's Hessian is "// &
                        "built from the exact exchange.")
         return
      end if
      if (allocated(config%neo_quantum_indices) .or. allocated(config%neo_quantum_symbols)) then
         call error%set(ERROR_VALIDATION, KEY//" cannot be combined with keywords.neo: "// &
                        "the nuclear-electronic SCF builds its own exchange and would "// &
                        "ignore the request.")
         return
      end if
      if (allocated(config%frag_method)) then
         select case (to_lower(trim(adjustl(config%frag_method))))
         case ("fmo", "efmo", "ee-mbe")
            call error%set(ERROR_VALIDATION, KEY//" is not implemented for "// &
                           "fragmentation method '"//trim(config%frag_method)// &
                           "', whose fragment SCF builds its own Fock matrix.")
            return
         case default
            ! The many-body expansions run each fragment through the ordinary
            ! SCF, which is where chain-of-spheres exchange lives.
            continue
         end select
      end if
      call parse_backend_name(config%backend, backend_kind, error)
      if (error%has_error()) return
      if (backend_kind == BACKEND_CUEST .or. backend_kind == BACKEND_TERCO) then
         call error%set(ERROR_VALIDATION, KEY//" is implemented on the CPU backend "// &
                        "only, and backend '"//trim(config%backend)//"' was asked for.")
         return
      end if
   end subroutine check_cosx_run

   subroutine read_bonding_cube(json, config, error)
      !! `properties.bonding_analysis.cube`, which orbitals to write as cube
      !! files and on what grid
      !!
      !! The object being present is the request: `{}` asks for the occupied
      !! orbitals on the default grid. `orbitals` is `"occupied"`, `"all"`, or
      !! a list of orbital numbers as the printed report gives them (1-based,
      !! core orbitals counted).
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      character(len=*), parameter :: ROOT = "properties.bonding_analysis.cube"
      character(len=:), allocatable :: text
      integer, allocatable :: indices(:)
      integer :: kind, n, i, ichar
      logical :: found

      call json%info(ROOT, found=found, var_type=kind)
      if (.not. found) return
      if (kind /= json_object) then
         call error%set(ERROR_VALIDATION, ROOT//" must be an object, for example "// &
                        '{"orbitals": "occupied", "spacing": 0.2}')
         return
      end if
      config%bonding_cube%selection = CUBE_OCCUPIED

      call json%info(ROOT//".orbitals", found=found, var_type=kind, n_children=n)
      if (found) then
         select case (kind)
         case (json_string)
            call json%get(ROOT//".orbitals", text, found)
            select case (trim(adjustl(text)))
            case ("occupied")
               config%bonding_cube%selection = CUBE_OCCUPIED
            case ("all")
               config%bonding_cube%selection = CUBE_ALL
            case default
               call error%set(ERROR_VALIDATION, ROOT//".orbitals is '"//trim(text)// &
                              "'. Accepted: 'occupied', 'all', or a list of orbital "// &
                              "numbers as the report prints them.")
               return
            end select
         case (json_array)
            if (n < 1) then
               call error%set(ERROR_VALIDATION, ROOT//".orbitals is an empty list")
               return
            end if
            allocate (indices(n))
            do i = 1, n
               call require_int(json, ROOT//".orbitals("//int_to_key(i)//")", indices(i), error)
               if (error%has_error()) return
            end do
            if (any(indices < 1)) then
               call error%set(ERROR_VALIDATION, ROOT//".orbitals: orbital numbers are "// &
                              "those of the printed report, which count from 1")
               return
            end if
            config%bonding_cube%selection = CUBE_LISTED
            config%bonding_cube%indices = indices
         case default
            call error%set(ERROR_VALIDATION, ROOT//".orbitals must be 'occupied', "// &
                           "'all', or a list of orbital numbers")
            return
         end select
      end if

      call json%info(ROOT//".single_file", found=found, var_type=kind)
      if (found .and. kind /= json_logical) then
         call error%set(ERROR_VALIDATION, ROOT//".single_file must be true or false")
         return
      end if
      call optional_logical(json, ROOT//".single_file", config%bonding_cube%single_file)
      call optional_real(json, ROOT//".spacing", config%bonding_cube%spacing)
      if (.not. (config%bonding_cube%spacing > 0.0_dp)) then
         call error%set(ERROR_VALIDATION, ROOT//".spacing is the distance between "// &
                        "grid points in Bohr and must be positive, not "// &
                        to_char(config%bonding_cube%spacing))
         return
      end if
      call optional_real(json, ROOT//".margin", config%bonding_cube%margin)
      if (.not. (config%bonding_cube%margin >= 0.0_dp)) then
         call error%set(ERROR_VALIDATION, ROOT//".margin is the grid beyond the "// &
                        "outermost nucleus in Bohr and cannot be negative, not "// &
                        to_char(config%bonding_cube%margin))
         return
      end if

      ! `text` still holds the selection, and `optional_string` leaves it alone
      ! when the key is absent.
      if (allocated(text)) deallocate (text)
      call optional_string(json, ROOT//".prefix", text)
      if (allocated(text)) then
         if (len_trim(text) == 0 .or. len_trim(text) > len(config%bonding_cube%prefix)) then
            call error%set(ERROR_VALIDATION, ROOT//".prefix must be between 1 and "// &
                           int_to_key(len(config%bonding_cube%prefix))//" characters")
            return
         end if
         do ichar = 1, len_trim(text)
            select case (text(ichar:ichar))
            case ("a":"z", "A":"Z", "0":"9", "_", "-")
            case default
               call error%set(ERROR_VALIDATION, ROOT//".prefix '"//trim(text)// &
                              "' is put into file names, so it may hold only letters, "// &
                              "digits, '_' and '-'")
               return
            end select
         end do
         config%bonding_cube%prefix = trim(text)
      end if
   end subroutine read_bonding_cube

   subroutine read_bonding_molden(json, config, error)
      !! `properties.bonding_analysis.molden`, whether to write a Molden file
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      character(len=*), parameter :: KEY = "properties.bonding_analysis.molden"
      integer :: kind
      logical :: found

      call json%info(KEY, found=found, var_type=kind)
      if (.not. found) return
      if (kind /= json_logical) then
         call error%set(ERROR_VALIDATION, KEY//" must be true or false")
         return
      end if
      call optional_logical(json, KEY, config%bonding_molden)
   end subroutine read_bonding_molden

   subroutine check_bonding_files_run(config, error)
      !! Refuse cube and Molden output where it would be wrong or meaningless
      type(mqc_config_t), intent(in) :: config
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: key, word

      if (config%bonding_cube%selection /= CUBE_NONE) then
         key = "properties.bonding_analysis.cube"
         word = "cube"
      else if (config%bonding_molden) then
         key = "properties.bonding_analysis.molden"
         word = "molden"
      else
         return
      end if

      ! A grid of an orbital only means something with the orbitals to hand.
      if (.not. allocated(config%bonding_analysis)) then
         call error%set(ERROR_VALIDATION, key//" needs a "// &
                        "bonding analysis to take the orbitals from; set "// &
                        "properties.bonding_analysis.type to 'gms_quao'")
         return
      end if
      select case (trim(adjustl(config%bonding_analysis)))
      case ("gms_quao", "quao")
      case default
         call error%set(ERROR_VALIDATION, key//" needs "// &
                        "properties.bonding_analysis.type 'gms_quao', which is where "// &
                        "the quasi-atomic orbitals come from, not '"// &
                        trim(adjustl(config%bonding_analysis))//"'")
         return
      end select

      ! A fragment's quasi-atomic orbitals are those of the fragment, in the
      ! fragment's own basis, with the neighbours replaced by caps or a field.
      ! None of that is a picture of the whole molecule, and the expansion has
      ! no way to combine orbitals, so writing them would be writing something
      ! nobody asked for.
      if (is_fragmented(config)) then
         call error%set(ERROR_VALIDATION, key//" cannot be "// &
                        "combined with a fragmented calculation. Every fragment would "// &
                        "write the orbitals of the fragment, in the fragment's own "// &
                        "basis and under its own numbering, and the many-body "// &
                        "expansion has no orbital to sum them into. Run the whole "// &
                        "system unfragmented, or drop the "//word//" key.")
         return
      end if

      ! The analysis runs at every geometry of these, and each would overwrite
      ! the last one's files.
      if (config%calc_type /= CALC_TYPE_ENERGY .and. config%calc_type /= CALC_TYPE_GRADIENT) then
         call error%set(ERROR_VALIDATION, key//" is written "// &
                        "for a single geometry, so it needs driver 'Energy' or "// &
                        "'Gradient'. Any other driver would repeat the analysis at "// &
                        "every geometry it visits and overwrite the files each time.")
         return
      end if
   end subroutine check_bonding_files_run

   subroutine check_state_averaged_run(config, error)
      !! Refuse `keywords.mcscf.n_states > 1` where it has no implementation:
      !! a fragmented calculation, or a Hessian driver
      type(mqc_config_t), intent(in) :: config
      type(error_t), intent(inout) :: error

      ! Fragmented: each fragment would optimise its orbitals for its own state
      ! average, and the expansion would sum those `E_SA` values into a total
      ! no unfragmented calculation reproduces -- which roots are lowest, and
      ! so what is averaged, changes from monomer to dimer. The per-state
      ! energies are not carried back from a fragment worker either.
      !
      ! Hessian: one rank reaches `mcscf_calc_hessian`, which refuses, but
      ! several reach `distributed_unfragmented_hessian`, which differences
      ! `calc_gradient` and would return a Hessian of `E_SA` with nothing to
      ! say so. Refused here so the answer does not depend on the rank count.

      if (config%mcscf_n_states <= 1) return

      if (config%calc_type == CALC_TYPE_HESSIAN) then
         call error%set(ERROR_VALIDATION, "keywords.mcscf.n_states > 1 cannot be "// &
                        "combined with driver 'Hessian': there is no state-averaged "// &
                        "CASSCF Hessian, analytic or by differences of the gradient. "// &
                        "Use driver 'Gradient' for each root's gradient, or set "// &
                        "n_states to 1.")
         return
      end if

      if (is_fragmented(config)) then
         call error%set(ERROR_VALIDATION, "keywords.mcscf.n_states > 1 cannot be "// &
                        "combined with a fragmented calculation. Each fragment would "// &
                        "average over its own lowest roots, which are not the same "// &
                        "states from one fragment to the next, so the many-body sum "// &
                        "of those averages is not the state average of the whole "// &
                        "system. Run the whole system unfragmented, or set n_states "// &
                        "to 1.")
         return
      end if
   end subroutine check_state_averaged_run

   subroutine check_frozen_core_run(config, error)
      !! Refuse `keywords.mcscf.freeze_core` where it has no implementation, or
      !! no meaning
      type(mqc_config_t), intent(in) :: config
      type(error_t), intent(inout) :: error

      character(len=*), parameter :: KEY = "keywords.mcscf.freeze_core "

      call check_core_count("keywords.mcscf.n_frozen_core", config%mcscf_n_frozen_core, error)
      call check_core_count("keywords.correlation.n_frozen_core", config%corr_n_frozen_core, &
                            error)
      if (error%has_error()) return
      if (.not. config%mcscf_freeze_core) then
         if (config%mcscf_n_frozen_core >= 0) then
            call error%set(ERROR_VALIDATION, "keywords.mcscf.n_frozen_core says how many "// &
                           "core orbitals to freeze, and nothing is frozen without "// &
                           "keywords.mcscf.freeze_core: true.")
         end if
         return
      end if
      if (.not. config%mcscf_optimize_orbitals) then
         call error%set(ERROR_VALIDATION, KEY//"holds the core still while the other "// &
                        "orbitals are optimised, and a CASCI optimises none. Drop it, or "// &
                        "ask for 'casscf'.")
      else if (config%mcscf_n_states > 1) then
         call error%set(ERROR_VALIDATION, KEY//"is not implemented together with state "// &
                        "averaging (keywords.mcscf.n_states > 1).")
      else if (allocated(config%mcscf_avas_orbitals)) then
         call error%set(ERROR_VALIDATION, KEY//"is not implemented together with "// &
                        "keywords.mcscf.avas: AVAS mixes the inactive orbitals among "// &
                        "themselves, so none of them is a core orbital of the reference. "// &
                        "Give the active space by counts or with full_valence.")
      else if (config%calc_type == CALC_TYPE_INTERACTION_ENERGY) then
         call error%set(ERROR_VALIDATION, KEY//"is for driver 'Energy' and has not been "// &
                        "tried with driver 'InteractionEnergy'. Every fragment would hold "// &
                        "the core of its own reference; run driver 'Energy' with the same "// &
                        "fragments, or let the core go.")
      else if (config%calc_type /= CALC_TYPE_ENERGY) then
         ! The energy is not stationary in the rotations left out, and what
         ! they add to a derivative is not worked out.
         call error%set(ERROR_VALIDATION, KEY//"has energies only: with the core held the "// &
                        "energy is not stationary in the core's rotations, and the "// &
                        "response of the orbitals a derivative then needs is not "// &
                        "implemented. Use driver 'Energy', or let the core go for driver '"// &
                        calc_type_to_string(config%calc_type)//"'.")
      end if
   end subroutine check_frozen_core_run

   subroutine check_atomic_partition_run(config, error)
      !! Refuse `keywords.mcscf.ormas.lone_pair_partition: "atomic"` where it has
      !! no implementation, or no meaning
      type(mqc_config_t), intent(in) :: config
      type(error_t), intent(inout) :: error

      character(len=*), parameter :: KEY = "keywords.mcscf.ormas.lone_pair_partition 'atomic' "

      if (.not. config%mcscf_ormas_atomic_partition) return
      if (config%calc_type /= CALC_TYPE_ENERGY) then
         call error%set(ERROR_VALIDATION, KEY//"is for driver 'Energy' only, and the driver "// &
                        "is '"//calc_type_to_string(config%calc_type)//"'. The energy is not "// &
                        "stationary in the rotations the lone pairs are held from, and the "// &
                        "response a derivative then needs is not implemented. Run driver "// &
                        "'Energy', or use lone_pair_partition 'energy'.")
      else if (.not. config%mcscf_optimize_orbitals) then
         call error%set(ERROR_VALIDATION, KEY//"holds the lone pairs to their atoms while "// &
                        "the orbitals are optimised, and a CASCI optimises none. Drop it, "// &
                        "or ask for 'casscf'.")
      else if (.not. config%mcscf_freeze_core) then
         call error%set(ERROR_VALIDATION, KEY//"needs keywords.mcscf.freeze_core: true. A "// &
                        "lone pair that never has a hole is as full as the core, so with "// &
                        "the core free the two mix, and the valence space whose "// &
                        "quasi-atomic orbitals the lone pairs are made of is not "// &
                        "determined.")
      end if
   end subroutine check_atomic_partition_run

   subroutine read_memory_budget(json, config, error)
      !! `system.memory_gb`, refused where it is no amount of memory
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      character(len=*), parameter :: PATH = "system.memory_gb"
      real(dp), parameter :: ABSENT = -huge(1.0_dp)
      real(dp), parameter :: MOST = 1.0e6_dp   !! A petabyte
      character(len=24) :: number
      real(dp) :: asked

      if (error%has_error()) return
      asked = ABSENT
      call optional_real(json, PATH, asked)
      if (.not. asked > ABSENT) return
      if (asked > 0.0_dp .and. asked <= MOST) then
         config%memory_gb = asked
         return
      end if
      write (number, "(es12.4e3)") asked
      call error%set(ERROR_VALIDATION, PATH//" is "//trim(adjustl(number))//". It is the "// &
                     "memory each process may plan on, in gigabytes, above zero and at most "// &
                     "1e6. Leave the key out to go by what the machine has free.")
   end subroutine read_memory_budget

   subroutine check_core_count(key, count, error)
      !! Refuse a number of core orbitals that is no number of orbitals
      !!
      !! -1 is what an absent key has, and a deck may write it: count them from
      !! the elements.
      character(len=*), intent(in) :: key
      integer, intent(in) :: count
      type(error_t), intent(inout) :: error

      if (error%has_error() .or. count >= -1) return
      call error%set(ERROR_VALIDATION, key//" is "//int_to_key(count)//". Give how many "// &
                     "core orbitals to freeze, or -1, or leave the key out, to have them "// &
                     "counted from the elements.")
   end subroutine check_core_count

   subroutine check_orbital_checkpoint(config, error)
      !! Refuse `keywords.mcscf.checkpoint` where there is no one set of orbitals
      !! for the file to hold
      type(mqc_config_t), intent(in) :: config
      type(error_t), intent(inout) :: error

      character(len=*), parameter :: KEY = "keywords.mcscf.checkpoint "

      if (.not. allocated(config%mcscf_checkpoint)) return
      if (len_trim(config%mcscf_checkpoint) == 0) then
         call error%set(ERROR_VALIDATION, KEY//"is empty. Name the file, or leave the key out.")
      else if (.not. config%mcscf_optimize_orbitals) then
         call error%set(ERROR_VALIDATION, KEY//"keeps the orbitals of an optimisation, "// &
                        "and a CASCI optimises none. Drop it, or ask for 'casscf'.")
      else if (is_fragmented(config)) then
         call error%set(ERROR_VALIDATION, KEY//"is one file, and a fragmented run has "// &
                        "orbitals for every term. It is for a run without fragments; "// &
                        "system.checkpoint keeps the energies of the terms.")
      else if (config%calc_type /= CALC_TYPE_ENERGY) then
         call error%set(ERROR_VALIDATION, KEY//"is for driver 'Energy', whose one geometry "// &
                        "the orbitals belong to.")
      else if (allocated(config%molecules)) then
         if (size(config%molecules) > 1) then
            call error%set(ERROR_VALIDATION, KEY//"is one file, and this deck has several "// &
                           "molecules.")
         end if
      end if
   end subroutine check_orbital_checkpoint

   pure function is_fragmented(config) result(fragmented)
      !! Whether the deck asks for a many-body expansion: fragments declared on
      !! any molecule, and a level above zero -- what the adapter calls
      !! fragmented
      type(mqc_config_t), intent(in) :: config
      logical :: fragmented

      integer :: imol

      fragmented = config%nfrag > 0
      if (allocated(config%molecules)) then
         do imol = 1, size(config%molecules)
            if (config%molecules(imol)%nfrag > 0) fragmented = .true.
         end do
      end if
      fragmented = fragmented .and. config%frag_level > 0
   end function is_fragmented

   subroutine read_fragmentation(json, config, error)
      !! The keywords.fragmentation block, including per-level cutoffs
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(out) :: error

      ! TODO(mqc): `level`, `highest` and `cutoff` are dead here -- the cutoff
      ! loop they belonged to now lives in `read_cutoffs`.
      integer :: level, highest
      real(dp) :: cutoff
      logical :: found

      call json%info("keywords.fragmentation", found=found)
      if (.not. found) return

      call require_string(json, "keywords.fragmentation.method", config%frag_method, error)
      if (error%has_error()) return
      call optional_int(json, "keywords.fragmentation.level", config%frag_level, &
                        was_named=config%frag_level_set)
      call optional_int(json, "keywords.fragmentation.max_intersection_level", &
                        config%max_intersection_level)
      call optional_string(json, "keywords.fragmentation.counterpoise", config%counterpoise)
      call read_reference_fragment(json, config, error)
      if (error%has_error()) return
      call optional_string(json, "keywords.fragmentation.far_field", config%fmo_far_field)
      call optional_real(json, "keywords.fragmentation.resppc", config%fmo_resppc)
      call read_resdim(json, config, error)
      if (error%has_error()) return
      call optional_logical(json, "keywords.fragmentation.pieda", config%fmo_pieda)
      call read_pieda_hl(json, config, error)
      if (error%has_error()) return
      call read_pieda_dispersion(json, config, error)
      if (error%has_error()) return
      call optional_real(json, "keywords.fragmentation.rcut", config%efmo_rcut)
      ! Unitless and a *ratio* of a distance to a van der Waals contact, so
      ! zero or negative is not "no cutoff" the way a negative `resppc` is: it
      ! would put every pair in the effective list, which is EFP with in-vacuo
      ! monomers and not the method the deck asked for. Refused rather than run.
      if (config%efmo_rcut <= 0.0_dp) then
         call error%set(ERROR_VALIDATION, "keywords.fragmentation.rcut must be "// &
                        "positive. It is a separation in units of van der Waals "// &
                        "contact, so 1.0 is touching and 2.0 (the default) is twice "// &
                        "that; a value at or below zero leaves no pair quantum "// &
                        "mechanical at all.")
         return
      end if
      call optional_int(json, "keywords.fragmentation.max_outer", config%fmo_max_outer)
      call optional_real(json, "keywords.fragmentation.outer_tolerance", config%fmo_tolerance)
      call optional_int(json, "keywords.fragmentation.scf_max_iter", config%fmo_scf_max_iter)
      call optional_real(json, "keywords.fragmentation.scf_energy_tolerance", config%fmo_scf_energy_tol)
      call optional_real(json, "keywords.fragmentation.scf_density_tolerance", config%fmo_scf_density_tol)
      call optional_string(json, "keywords.fragmentation.embedding", config%embedding)
      call optional_string(json, "keywords.fragmentation.bond_breaking", config%bond_breaking)
      call read_afo_localization(json, config, error)
      if (error%has_error()) return
      call read_detached_atoms(json, config, error)
      if (error%has_error()) return
      call optional_real(json, "keywords.fragmentation.cap_scale", config%cap_scale)
      call optional_string(json, "keywords.fragmentation.cutoff_method", config%cutoff_method)
      call optional_string(json, "keywords.fragmentation.distance_metric", config%distance_metric)
      call optional_int(json, "keywords.fragmentation.global_groups", config%global_groups)
      call optional_int(json, "keywords.fragmentation.nodes_per_group", config%nodes_per_group)

      call read_cutoffs(json, config, error)
   end subroutine read_fragmentation

   subroutine read_afo_localization(json, config, error)
      !! `keywords.fragmentation.afo_localization`, "er" or "boys"
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: text
      logical :: found

      call get_string(json, "keywords.fragmentation.afo_localization", text, found)
      if (.not. found .or. .not. allocated(text)) return
      select case (to_lower(trim(adjustl(text))))
      case ("er", "boys")
         config%afo_localization = to_lower(trim(adjustl(text)))
      case default
         call error%set(ERROR_VALIDATION, "keywords.fragmentation.afo_localization: '"// &
                        trim(text)//"' is not a localization; expected 'er' "// &
                        "(Edmiston-Ruedenberg) or 'boys' (Foster-Boys)")
      end select
   end subroutine read_afo_localization

   subroutine read_detached_atoms(json, config, error)
      !! `keywords.fragmentation.detached_atoms`, 0-based as every atom index
      !! in a deck
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      integer, allocatable :: indices(:)
      logical :: found

      call json%get("keywords.fragmentation.detached_atoms", indices, found)
      if (.not. found) return
      if (.not. allocated(indices)) return
      if (any(indices < 0)) then
         call error%set(ERROR_VALIDATION, "keywords.fragmentation.detached_atoms: atom "// &
                        "indices are 0-based and cannot be negative")
         return
      end if
      config%detached_atoms = indices
   end subroutine read_detached_atoms

   subroutine read_efmo(json, config, error)
      !! The keywords.efmo block
      !!
      !! `rcut` is not here: it decides which pairs are solved quantum
      !! mechanically, which is a property of the partition, so it is read from
      !! `keywords.fragmentation` beside `resppc`.
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      call optional_logical(json, "keywords.efmo.charge_transfer", &
                            config%efmo_charge_transfer)
      call optional_real(json, "keywords.efmo.induction_damping", &
                         config%efmo_induction_damping)
      ! Zero is off and any positive number is a damping exponent, so the only
      ! unreadable value is a negative one: it would name a factor that grows
      ! with separation, which is not a damping at all.
      if (config%efmo_induction_damping < 0.0_dp) then
         call error%set(ERROR_VALIDATION, "keywords.efmo.induction_damping is the "// &
                        "exponent a of the Tang-Toennies-like factor "// &
                        "1 - exp(-a R^2)(1 + a R^2) that damps the induction "// &
                        "field, so it cannot be negative. Zero -- the default -- "// &
                        "leaves the field undamped; 0.6 is what GAMESS's EFMO "// &
                        "uses for a cluster of whole molecules.")
         return
      end if
   end subroutine read_efmo

   subroutine read_cutoffs(json, config, error)
      !! Per-level distance cutoffs from keywords.fragmentation.cutoffs
      !!
      !! Keys are either an n-mer name ("dimer", "trimer", ...) or the level as
      !! a decimal string ("2", "3", ...); both spellings mean the same level
      !! and the JSON may mix them. The result is an array indexed by level and
      !! sized to the highest one present, so `fragment_cutoffs(3)` is the
      !! trimer cutoff whichever spelling produced it.
      !!
      !! Both spellings are probed rather than enumerated: json-fortran offers
      !! no way to list an object's keys through the `json_file` interface.
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(out) :: error

      character(len=*), parameter :: PREFIX = "keywords.fragmentation.cutoffs."
      integer :: level, highest
      real(dp) :: cutoff, previous
      logical :: found
      logical :: present_level(MAX_MBE_LEVEL)

      call json%info("keywords.fragmentation.cutoffs", found=found)
      if (.not. found) return

      highest = 0
      present_level = .false.
      do level = 2, MAX_MBE_LEVEL
         found = .false.
         if (len(nmer_name(level)) > 0) call json%info(PREFIX//nmer_name(level), found=found)
         if (.not. found) call json%info(PREFIX//int_to_key(level), found=found)
         if (found) then
            present_level(level) = .true.
            highest = level
         end if
      end do
      if (highest < 2) return

      ! Sized to every supported level and filled with -1: downstream code reads
      ! "no cutoff at this level" off that sentinel and would take a 0 as
      ! "screen everything out".
      allocate (config%fragment_cutoffs(MAX_MBE_LEVEL))
      config%fragment_cutoffs = -1.0_dp

      previous = huge(1.0_dp)
      do level = 2, highest
         if (.not. present_level(level)) cycle
         cutoff = 0.0_dp
         if (len(nmer_name(level)) > 0) call optional_real(json, PREFIX//nmer_name(level), cutoff)
         call optional_real(json, PREFIX//int_to_key(level), cutoff)
         if (cutoff <= 0.0_dp) then
            call error%set(ERROR_VALIDATION, PREFIX//int_to_key(level)// &
                           " must be a positive number")
            return
         end if
         ! A higher-order cutoff above a lower-order one would screen in more
         ! trimers than dimers, which cannot be what anyone meant.
         if (cutoff > previous) then
            call error%set(ERROR_VALIDATION, "keywords.fragmentation.cutoffs: the level-"// &
                           int_to_key(level)//" cutoff exceeds a lower-order one; "// &
                           "cutoffs must decrease with n-mer level")
            return
         end if
         previous = cutoff
         config%fragment_cutoffs(level) = cutoff
      end do
   end subroutine read_cutoffs

   pure function nmer_name(level) result(name)
      !! The spelled-out key for an n-mer level, or "" past the named range
      integer, intent(in) :: level
      character(len=:), allocatable :: name

      select case (level)
      case (2)
         name = "dimer"
      case (3)
         name = "trimer"
      case (4)
         name = "tetramer"
      case (5)
         name = "pentamer"
      case (6)
         name = "hexamer"
      case (7)
         name = "heptamer"
      case (8)
         name = "octamer"
      case default
         name = ""
      end select
   end function nmer_name

   subroutine read_f12(json, spelling, config, error)
      !! The explicitly correlated keywords, and what such a method cannot take
      type(deck_file_t), intent(inout) :: json
      character(len=*), intent(in) :: spelling    !! `model.method`, as written
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      logical :: found_cabs, found_exponent

      call json%info("keywords.correlation.cabs_basis", found=found_cabs)
      call json%info("keywords.correlation.f12_exponent", found=found_exponent)
      if (.not. is_f12(config%method)) then
         if (found_cabs .or. found_exponent) then
            call error%set(ERROR_VALIDATION, "keywords.correlation.cabs_basis and "// &
                           "f12_exponent describe an explicitly correlated method, and "// &
                           "model.method is '"//trim(spelling)//"'. Remove them, or ask "// &
                           "for 'ri-mp2-f12', 'ri-ccsd-f12' or 'ri-ccsd(t)-f12'.")
         end if
         return
      end if

      call optional_string(json, "keywords.correlation.cabs_basis", config%corr_cabs_basis)
      call optional_real(json, "keywords.correlation.f12_exponent", config%corr_f12_exponent)
      if (.not. config%corr_f12_exponent > 0.0_dp) then
         call error%set(ERROR_VALIDATION, "keywords.correlation.f12_exponent must be positive")
      else if (.not. config%corr_density_fitting) then
         call error%set(ERROR_VALIDATION, "keywords.correlation.density_fitting is false, "// &
                        "and '"//trim(spelling)//"' has no conventional form here")
      else if (config%corr_scs) then
         call error%set(ERROR_VALIDATION, "keywords.correlation.scs with '"//trim(spelling)// &
                        "': spin-component scaling is not defined for the F12 correction "// &
                        "here. Drop it, or run 'ri-mp2'.")
      else if (.not. allocated(config%aux_basis) .and. .not. allocated(config%corr_aux_basis)) then
         call error%set(ERROR_VALIDATION, "'"//trim(spelling)//"' needs a "// &
                        "correlation-fitting basis: set model.aux_basis or "// &
                        "keywords.correlation.aux_basis, for instance to "// &
                        "aug-cc-pvtz-rifit beside cc-pvdz-f12")
      end if
   end subroutine read_f12

   subroutine read_f12_variant(json, spelling, config, error)
      !! `keywords.cc.f12_variant`: how the geminals enter coupled cluster
      type(deck_file_t), intent(inout) :: json
      character(len=*), intent(in) :: spelling    !! `model.method`, as written
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      character(len=*), parameter :: KEY = "keywords.cc.f12_variant"
      character(len=:), allocatable :: name
      integer :: kind
      logical :: found

      call json%info(KEY, found=found, var_type=kind)
      if (.not. found) return
      if (config%method /= METHOD_TYPE_CCSD_F12 .and. config%method /= METHOD_TYPE_CCSD_T_F12) then
         call error%set(ERROR_VALIDATION, "keywords.cc.f12_variant chooses between "// &
                        "explicitly correlated coupled cluster methods, and model.method is '"// &
                        trim(spelling)//"'. Remove it, or ask for 'ri-ccsd-f12' or "// &
                        "'ri-ccsd(t)-f12'.")
         return
      end if
      if (kind /= json_string) then
         call error%set(ERROR_VALIDATION, KEY//" must be a string, for example 'f12b'")
         return
      end if
      call optional_string(json, KEY, name)
      select case (to_lower(trim(name)))
      case ("(2)")
         config%cc_f12_variant = "(2)"
      case ("f12a", "f12b")
         config%cc_f12_variant = to_lower(trim(name))
      case ("f12c", "(f12*)", "f12*")
         config%cc_f12_variant = "f12c"
      case default
         call error%set(ERROR_VALIDATION, "keywords.cc.f12_variant '"//trim(name)//"' is not "// &
                        "one of '(2)', 'f12a', 'f12b' and '(f12*)', which is also 'f12c'")
      end select
   end subroutine read_f12_variant

   pure function is_f12(method_type) result(explicitly_correlated)
      integer, intent(in) :: method_type
      logical :: explicitly_correlated

      explicitly_correlated = method_type == METHOD_TYPE_MP2_F12 .or. &
                              method_type == METHOD_TYPE_CCSD_F12 .or. &
                              method_type == METHOD_TYPE_CCSD_T_F12
   end function is_f12

   subroutine check_method_supported(spelling, method_type, error)
      !! Refuse a method name nothing downstream can run
      !!
      !! Two failures, and they read the same to whoever typed the name. A
      !! spelling the parser does not know at all comes back UNKNOWN; a
      !! spelling it knows and no backend implements -- the F12 methods without
      !! density fitting -- parses cleanly and would otherwise stop in the factory, which can only
      !! `ERROR STOP`.
      character(len=*), intent(in) :: spelling
      integer, intent(in) :: method_type
      type(error_t), intent(inout) :: error

      character(len=*), parameter :: known = &
                                     "gfn1, gfn2, hf, dft, mp2 (also scs-, sos-, ri-, df-, dlpno-), ccsd, ccsd(t) "// &
                                     "(also ri-, df-), ri-mp2-f12, ri-ccsd-f12, "// &
                                     "ri-ccsd(t)-f12 (also df-), casscf, casci, mcscf, sapt0, sapt2, efp2"

      if (method_type == METHOD_TYPE_UNKNOWN) then
         call error%set(ERROR_VALIDATION, "unknown model.method '"//trim(spelling)// &
                        "'. Accepted: "//known)
         return
      end if

      select case (method_type)
      case (METHOD_TYPE_MP2_F12, METHOD_TYPE_CCSD_F12, METHOD_TYPE_CCSD_T_F12)
         if (.not. method_wants_density_fitting(spelling)) then
            call error%set(ERROR_VALIDATION, "model.method '"//trim(spelling)// &
                           "' is recognised but not implemented: explicitly correlated "// &
                           "methods are density fitted here. Ask for 'ri-"//trim(spelling)// &
                           "', with model.aux_basis.")
            return
         end if
      case default
         ! Every other type is implemented somewhere. Whether *this build* has
         ! the backend for it is deliberately not asked here: reading a deck
         ! must mean the same thing whatever was linked. `mqc_session` asks it
         ! instead, for the callers that cannot survive an `ERROR STOP`.
      end select
   end subroutine check_method_supported

   subroutine read_efp_dispersion(json, config, error)
      !! `keywords.efp.dispersion`: "all" or "dipole", or a refusal
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: text
      character(len=:), allocatable :: lowered
      integer :: i

      call optional_string(json, "keywords.efp.dispersion", text)
      if (.not. allocated(text)) return

      lowered = trim(adjustl(text))
      do i = 1, len(lowered)
         if (lowered(i:i) >= "A" .and. lowered(i:i) <= "Z") then
            lowered(i:i) = achar(iachar(lowered(i:i)) + 32)
         end if
      end do

      select case (lowered)
      case ("all")
         config%efp_quadrupole_blocks = .true.
      case ("dipole")
         config%efp_quadrupole_blocks = .false.
      case default
         call error%set(ERROR_VALIDATION, "unknown keywords.efp.dispersion '"//trim(text)// &
                        "'. Accepted: all, dipole")
      end select
   end subroutine read_efp_dispersion

   subroutine read_dft_dispersion(json, config, error)
      !! `keywords.dft.dispersion`: the name of a correction, or `false`
      !!
      !! Two JSON types are accepted because two readings of the key are both
      !! natural: `"d3bj"` or `"d4"` says which correction, and `false` says
      !! none. A bare `true` is refused rather than defaulted -- which
      !! correction was meant is exactly the thing a total energy will not
      !! reveal afterwards, and D3(BJ), D3(0) and D4 are different numbers for
      !! the same functional.
      !!
      !! The spelling and the build are both checked here -- the build per
      !! correction, since the two libraries are behind two independent options
      !! -- so a deck that cannot run is refused before a basis or a geometry is
      !! built. Whether
      !! the *functional* has published damping parameters is not -- that needs
      !! `model.functional`, and is answered where the correction is evaluated.
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: text
      character(len=:), allocatable :: lowered
      logical :: as_logical, found
      integer :: i, kind

      call json%info("keywords.dft.dispersion", found=found, var_type=kind)
      if (.not. found) return
      if (kind == json_logical) then
         call json%get("keywords.dft.dispersion", as_logical, found)
         if (as_logical) then
            call error%set(ERROR_VALIDATION, "keywords.dft.dispersion is `true`, which "// &
                           "does not say which correction. Name it: "//DISPERSION_KINDS//". "// &
                           "Use `false`, or leave the key out, for none.")
            return
         end if
         config%dft_dispersion = .false.
         return
      end if
      call optional_string(json, "keywords.dft.dispersion", text)
      if (.not. allocated(text)) return

      lowered = trim(adjustl(text))
      do i = 1, len(lowered)
         if (lowered(i:i) >= "A" .and. lowered(i:i) <= "Z") then
            lowered(i:i) = achar(iachar(lowered(i:i)) + 32)
         end if
      end do

      select case (lowered)
      case ("none", "off", "false")
         config%dft_dispersion = .false.
      case default
         if (.not. dispersion_kind_is_known(lowered)) then
            call error%set(ERROR_VALIDATION, "unknown keywords.dft.dispersion '"//trim(text)// &
                           "'. Accepted: "//DISPERSION_KINDS//", none")
            return
         end if
         if (.not. dispersion_kind_available(lowered)) then
            ! Refused here rather than after a basis and a geometry have been
            ! built, and naming the flag that fixes it -- the one for *this*
            ! correction, since "d3bj" and "d4" come from two libraries behind
            ! two independent options. Running without the correction is not an
            ! option: it biases every energy the same way and nothing in the
            ! output would say it was missing.
            call error%set(ERROR_VALIDATION, "keywords.dft.dispersion asked for '"// &
                           trim(lowered)//"', and this build has no library for it. "// &
                           "Configure with -D"//trim(dispersion_kind_option(lowered))//"=ON.")
            return
         end if
         config%dft_dispersion = .true.
         config%dft_dispersion_type = lowered
      end select
   end subroutine read_dft_dispersion

   subroutine read_scf_eri_path(json, config, error)
      !! `keywords.scf.eri_path`, checked for spelling, or a refusal
      !!
      !! Refused here rather than where the path is chosen, so a typo is
      !! reported before any integral is computed. Whether the build *has*
      !! the path named is not asked here: reading a deck must mean the same
      !! thing whatever was linked. The backend refuses that one.
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: text
      character(len=:), allocatable :: lowered
      integer :: i

      call optional_string(json, "keywords.scf.eri_path", text)
      if (.not. allocated(text)) return

      lowered = trim(adjustl(text))
      do i = 1, len(lowered)
         if (lowered(i:i) >= "A" .and. lowered(i:i) <= "Z") then
            lowered(i:i) = achar(iachar(lowered(i:i)) + 32)
         end if
      end do

      select case (lowered)
      case ("rys", "rotaxis", "hgp", "hybrid", "auto")
         config%scf_eri_path = lowered
      case default
         call error%set(ERROR_VALIDATION, "unknown keywords.scf.eri_path '"//trim(text)// &
                        "'. Accepted: rys, rotaxis, hgp, hybrid, auto")
      end select
   end subroutine read_scf_eri_path

   subroutine read_raman_method(json, config, error)
      !! `properties.raman.method`, as a `RAMAN_METHOD_*` code, or a refusal
      !!
      !! Absent, the default on the type stands.
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: name

      call optional_string(json, "properties.raman.method", name)
      if (.not. allocated(name)) return
      select case (to_lower(trim(adjustl(name))))
      case ("analytic")
         config%raman_method = RAMAN_METHOD_ANALYTIC
      case ("field")
         config%raman_method = RAMAN_METHOD_FIELD
      case ("displacements")
         config%raman_method = RAMAN_METHOD_DISPLACEMENTS
      case default
         call error%set(ERROR_VALIDATION, "properties.raman.method is '"// &
                        trim(name)//"'. Accepted: 'analytic' (the "// &
                        "default: no finite difference, Hartree-Fock only, and a "// &
                        "Kohn-Sham reference takes 'field' in its place), 'field' "// &
                        "(the gradient differenced over electric fields) and "// &
                        "'displacements' (the polarizability differenced over "// &
                        "nuclear positions).")
      end select
   end subroutine read_raman_method

   subroutine read_nmr_probes(json, config, error)
      !! `properties.nmr.probes`, a list of points each `[x, y, z]`
      !!
      !! In the unit the deck writes its geometry in. Left unallocated when
      !! the key is absent. A point that is not three finite numbers is
      !! refused with its position in the list: a string, a logical or a
      !! null would otherwise be read as a number.
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      character(len=*), parameter :: KEY = "properties.nmr.probes"
      character(len=*), parameter :: SHAPE = " is a list of points, each [x, y, z] in "// &
                                     "the unit and frame of the geometry"
      real(dp), allocatable :: point(:)
      integer :: kind, n, i, k, n_here
      logical :: found, numbers

      call json%info(KEY, found=found, var_type=kind, n_children=n)
      if (.not. found) return
      if (kind /= json_array .or. n < 1) then
         call error%set(ERROR_VALIDATION, KEY//SHAPE//".")
         return
      end if
      allocate (config%nmr_probes(3, n))
      do i = 1, n
         if (allocated(point)) deallocate (point)
         call json%info(KEY//"("//int_to_key(i)//")", found=found, var_type=kind, &
                        n_children=n_here)
         numbers = found .and. kind == json_array .and. n_here == 3
         do k = 1, merge(3, 0, numbers)
            call json%info(KEY//"("//int_to_key(i)//")("//int_to_key(k)//")", found=found, &
                           var_type=kind)
            numbers = numbers .and. found .and. (kind == json_real .or. kind == json_integer)
         end do
         if (numbers) call json%get(KEY//"("//int_to_key(i)//")", point, found)
         if (json%failed()) call json%clear_exceptions()
         if (.not. numbers .or. .not. found .or. .not. allocated(point)) allocate (point(0))
         if (size(point) == 3) then
            if (.not. all(ieee_is_finite(point))) point = point(:0)
         end if
         if (size(point) /= 3) then
            call error%set(ERROR_VALIDATION, KEY//SHAPE//"; entry "//int_to_key(i)// &
                           " is not three numbers.")
            return
         end if
         config%nmr_probes(:, i) = point
      end do
   end subroutine read_nmr_probes

   subroutine read_coupling_terms(json, config, error)
      !! `properties.spin_spin_coupling.terms`, as a mask over `COUPLING_*`, or a refusal
      !!
      !! Absent, every term is computed. Each name has a short form.
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      character(len=*), parameter :: KEY = "properties.spin_spin_coupling.terms"
      character(len=*), parameter :: ACCEPTED = "'fermi_contact' (or 'fc'), 'spin_dipole' "// &
                                     "('sd'), 'paramagnetic_spin_orbit' ('pso') and "// &
                                     "'diamagnetic_spin_orbit' ('dso')"
      character(len=:), allocatable :: name
      integer :: kind, n, i, term
      logical :: found

      call json%info(KEY, found=found, var_type=kind, n_children=n)
      if (.not. found) return
      if (kind /= json_array .or. n < 1) then
         call error%set(ERROR_VALIDATION, KEY//" is a list of one or more of "//ACCEPTED// &
                        ". Leave it out for all four.")
         return
      end if
      config%spin_spin_terms = .false.
      config%spin_spin_terms_named = .true.
      do i = 1, n
         call json%get(KEY//"("//int_to_key(i)//")", name, found)
         if (.not. found .or. .not. allocated(name)) name = ""
         select case (to_lower(trim(adjustl(name))))
         case ("fermi_contact", "fc")
            term = COUPLING_FC
         case ("spin_dipole", "sd")
            term = COUPLING_SD
         case ("paramagnetic_spin_orbit", "pso")
            term = COUPLING_PSO
         case ("diamagnetic_spin_orbit", "dso")
            term = COUPLING_DSO
         case default
            call error%set(ERROR_VALIDATION, KEY//" names '"//trim(name)//"'. Accepted: "// &
                           ACCEPTED//".")
            return
         end select
         config%spin_spin_terms(term) = .true.
      end do
   end subroutine read_coupling_terms

   subroutine read_composite(json, config, error)
      !! `keywords.composite`, and what the driver of that name leaves no room for
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      character(len=*), parameter :: KEY = "keywords.composite"
      character(len=:), allocatable :: text
      logical :: found
      integer :: n_sets, i

      call json%info(KEY, found=found)
      if (config%calc_type /= CALC_TYPE_COMPOSITE) then
         if (found) then
            call error%set(ERROR_VALIDATION, KEY//' is only read by driver "Composite", and '// &
                           "this deck asks for driver '"//calc_type_to_string(config%calc_type)// &
                           "'. It would be ignored.")
         end if
         return
      end if

      call json%info("properties", found=found)
      if (found) then
         call error%set(ERROR_VALIDATION, 'driver "Composite" computes no properties: it runs '// &
                        "several wave functions, and none of them is the composite one")
         return
      end if

      call optional_logical(json, KEY//".optimize", config%composite%optimize)
      call optional_logical(json, KEY//".frequencies", config%composite%frequencies)
      call optional_real(json, KEY//".frequency_scale", config%composite%frequency_scale)
      call optional_int(json, KEY//".symmetry_number", config%composite%symmetry_number)
      call optional_logical(json, KEY//".core_valence", config%composite%core_valence)

      call json%info(KEY//".cbs_basis", found=found, n_children=n_sets)
      if (found) then
         if (n_sets /= size(config%composite%cbs_basis)) then
            call error%set(ERROR_VALIDATION, KEY//".cbs_basis must name two basis sets, "// &
                           "smaller first, as in ['aug-cc-pvtz', 'aug-cc-pvqz']")
            return
         end if
         do i = 1, n_sets
            call take_basis(KEY//".cbs_basis("//int_to_key(i)//")", config%composite%cbs_basis(i))
            if (error%has_error()) return
         end do
      end if
      call take_basis(KEY//".cc_basis", config%composite%cc_basis)
      if (error%has_error()) return
      call take_basis(KEY//".core_valence_basis", config%composite%core_valence_basis)
      if (error%has_error()) return

      call config%composite%validate(error)
      if (error%has_error()) return

      ! What the geometry and the frequencies default to.
      if (.not. allocated(config%basis)) config%basis = "cc-pvtz"
      if (.not. allocated(config%aux_basis) .and. .not. allocated(config%corr_aux_basis)) then
         config%corr_aux_basis = fitting_set(config%basis)
      end if

   contains

      subroutine take_basis(path, name)
         !! A basis set name, refused rather than cut short
         character(len=*), intent(in) :: path
         character(len=*), intent(inout) :: name

         if (allocated(text)) deallocate (text)
         call optional_string(json, path, text)
         if (.not. allocated(text)) return
         if (len_trim(text) > len(name)) then
            call error%set(ERROR_VALIDATION, path//" is too long to be a basis set name")
            return
         end if
         name = normalize_basis_name(text)
      end subroutine take_basis

   end subroutine read_composite

   subroutine read_hessian_method(json, config, error)
      !! `keywords.hessian.method`, as a `HESSIAN_METHOD_*` code, or a refusal
      !!
      !! Case-insensitive; `semi_numerical` and `seminumerical` are accepted
      !! for `semi-numerical`. Refused rather than defaulted: a deck that
      !! asked for `numerical` and quietly got the analytic Hessian would
      !! report a number from a route it did not pick.
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: text

      call optional_string(json, "keywords.hessian.method", text)
      if (.not. allocated(text)) return

      select case (to_lower(trim(adjustl(text))))
      case ("analytic")
         config%hessian_method = HESSIAN_METHOD_ANALYTIC
      case ("semi-numerical", "semi_numerical", "seminumerical")
         config%hessian_method = HESSIAN_METHOD_SEMI_NUMERICAL
      case ("numerical")
         config%hessian_method = HESSIAN_METHOD_NUMERICAL
      case default
         call error%set(ERROR_VALIDATION, "unknown keywords.hessian.method '"//trim(text)// &
                        "'. Accepted: analytic, semi-numerical, numerical")
      end select
   end subroutine read_hessian_method

   subroutine read_efp_response(json, config, error)
      !! `keywords.efp.response`, as a code, or a refusal
      !!
      !! Refused here rather than where the choice is acted on, an SCF and a
      !! multipole expansion later, and refused rather than quietly resolved: a
      !! deck that asked for `matrix_free` and got the size rule instead would
      !! report a timing for a route it did not pick.
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: text
      character(len=:), allocatable :: lowered
      integer :: i

      call optional_string(json, "keywords.efp.response", text)
      if (.not. allocated(text)) return

      lowered = trim(adjustl(text))
      do i = 1, len(lowered)
         if (lowered(i:i) >= "A" .and. lowered(i:i) <= "Z") then
            lowered(i:i) = achar(iachar(lowered(i:i)) + 32)
         end if
      end do

      select case (lowered)
      case ("auto")
         config%efp_response = EFP_RESPONSE_AUTO
      case ("dense")
         config%efp_response = EFP_RESPONSE_DENSE
      case ("matrix_free")
         config%efp_response = EFP_RESPONSE_MATRIX_FREE
      case default
         call error%set(ERROR_VALIDATION, "unknown keywords.efp.response '"//trim(text)// &
                        "'. Accepted: auto, dense, matrix_free")
      end select
   end subroutine read_efp_response

   subroutine read_excited_states(json, config, error)
      !! `keywords.excited_states`: how many roots, of what kind, or a refusal
      !!
      !! The two spelled keys are validated here rather than where the solver
      !! reads them, for the reason `read_efp_response` gives: a deck that
      !! asked for `tda` and silently got the full problem would report a
      !! number under the name of an approximation it did not run. The
      !! tolerance floor is refused here for the same reason -- clamping it
      !! would report convergence at a threshold the deck never asked for.
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: text

      call optional_int(json, "keywords.excited_states.n_states", config%excited_n_states)
      if (config%excited_n_states < 0) then
         call error%set(ERROR_VALIDATION, "keywords.excited_states.n_states is "// &
                        trim(to_char(config%excited_n_states))//"; it counts roots, so "// &
                        "it cannot be negative. Zero is how a deck asks for none.")
         return
      end if

      call optional_string(json, "keywords.excited_states.method", text)
      if (allocated(text)) then
         select case (to_lower(trim(adjustl(text))))
         case ("tda", "rpa", "sf-tda")
            config%excited_method = to_lower(trim(adjustl(text)))
         case default
            call error%set(ERROR_VALIDATION, "unknown keywords.excited_states.method '"// &
                           trim(text)//"'. Accepted: tda, rpa, sf-tda")
            return
         end select
         deallocate (text)
      end if

      call optional_string(json, "keywords.excited_states.spin", text)
      if (allocated(text)) then
         select case (to_lower(trim(adjustl(text))))
         case ("singlet", "triplet", "both")
            config%excited_spin = to_lower(trim(adjustl(text)))
            config%excited_spin_set = .true.
         case default
            call error%set(ERROR_VALIDATION, "unknown keywords.excited_states.spin '"// &
                           trim(text)//"'. Accepted: singlet, triplet, both")
            return
         end select
         deallocate (text)
      end if
      ! Spin-flip roots are not chosen by spin, so an unset `spin` says so
      ! and does not keep the word that means a closed shell's singlets. A
      ! deck that set it is refused where the reference is known.
      if (trim(config%excited_method) == "sf-tda" .and. .not. config%excited_spin_set) then
         config%excited_spin = "spin-flip"
      end if

      call optional_string(json, "keywords.excited_states.spin_orbit", text)
      if (allocated(text)) then
         select case (to_lower(trim(adjustl(text))))
         case ("none", "somf", "one_electron", "koseki")
            config%excited_spin_orbit = to_lower(trim(adjustl(text)))
         case default
            call error%set(ERROR_VALIDATION, "unknown keywords.excited_states.spin_orbit '"// &
                           trim(text)//"'. Accepted: none, somf, one_electron, koseki")
            return
         end select
         deallocate (text)
         ! The coupling is between excited states, and with no roots asked for
         ! the excited-state block does not run at all: the deck would finish
         ! without its couplings and without a word.
         if (config%excited_spin_orbit /= "none" .and. config%excited_n_states == 0) then
            call error%set(ERROR_VALIDATION, "keywords.excited_states.spin_orbit '"// &
                           trim(config%excited_spin_orbit)//"' couples excited states, and "// &
                           "keywords.excited_states.n_states asks for none. Set "// &
                           "n_states to the number of singlets and triplets to couple.")
            return
         end if
      end if

      call optional_real(json, "keywords.excited_states.tolerance", config%excited_tolerance)
      if (config%excited_tolerance < MIN_EXCITED_TOL) then
         call error%set(ERROR_VALIDATION, "keywords.excited_states.tolerance is "// &
                        trim(to_char(config%excited_tolerance))//", below the floor of "// &
                        trim(to_char(MIN_EXCITED_TOL))//". The excitation energies rest "// &
                        "on an exchange-correlation quadrature whose own error is well "// &
                        "above that, so the solver would iterate on grid noise and never "// &
                        "reach the residual. Ask for 1e-8 or looser.")
         return
      end if

      ! `n_states` and `tolerance` above are refused when they are outside what
      ! the solver can do; these three were read straight through, so "batch":
      ! 0 or "max_iter": -1 validated, fingerprinted, and reached the backend
      ! to be found there or not at all.
      call optional_int(json, "keywords.excited_states.max_iter", config%excited_max_iter)
      if (config%excited_max_iter < 1) then
         call error%set(ERROR_VALIDATION, "keywords.excited_states.max_iter is "// &
                        trim(to_char(config%excited_max_iter))//", and a solver given "// &
                        "no iterations cannot converge anything. Ask for 1 or more.")
         return
      end if

      call optional_int(json, "keywords.excited_states.max_subspace", &
                        config%excited_max_subspace)
      if (config%excited_max_subspace < 0) then
         call error%set(ERROR_VALIDATION, "keywords.excited_states.max_subspace is "// &
                        trim(to_char(config%excited_max_subspace))//". Zero takes the "// &
                        "solver's own rule; a negative subspace is not a size.")
         return
      end if

      call optional_int(json, "keywords.excited_states.batch", config%excited_batch)
      if (config%excited_batch < 1) then
         call error%set(ERROR_VALIDATION, "keywords.excited_states.batch is "// &
                        trim(to_char(config%excited_batch))//", and a batch of no "// &
                        "vectors is a loop that does nothing. Ask for 1 or more.")
         return
      end if
   end subroutine read_excited_states

   subroutine read_neo(json, config, error)
      !! `keywords.neo`: which nuclei get orbitals of their own, and in what basis
      !!
      !! `quantum_nuclei` is either a list of 0-based atom indices or a list of
      !! element symbols; the first entry decides which, and the two are not
      !! mixed. A `neo` block without it is refused rather than read as "none":
      !! a deck that opened the block meant to quantise something.
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error
      character(len=*), parameter :: path = "keywords.neo.quantum_nuclei"
      character(len=:), allocatable :: text
      integer, allocatable :: indices(:)
      logical :: found
      integer :: n, i, kind

      call json%info("keywords.neo", found=found)
      if (.not. found) return
      call optional_string(json, "keywords.neo.nuclear_basis", text)
      if (allocated(text)) then
         if (len_trim(adjustl(text)) > len(config%neo_nuclear_basis)) then
            call error%set(ERROR_VALIDATION, "keywords.neo.nuclear_basis is longer than "// &
                           int_to_key(len(config%neo_nuclear_basis))//" characters")
            return
         end if
         config%neo_nuclear_basis = trim(adjustl(text))
         deallocate (text)
      end if
      call optional_string(json, "keywords.neo.epc", text)
      if (allocated(text)) then
         select case (trim(adjustl(text)))
         case ("17-1", "epc17-1")
            config%neo_epc = "17-1"
         case ("17-2", "epc17-2")
            config%neo_epc = "17-2"
         case ("", "none")
            config%neo_epc = ""
         case default
            call error%set(ERROR_VALIDATION, "unknown keywords.neo.epc '"//trim(text)// &
                           "'. Accepted: 17-1, 17-2, none")
            return
         end select
         deallocate (text)
      end if
      call json%info(path, found=found, n_children=n)
      if (.not. found) then
         call error%set(ERROR_VALIDATION, "keywords.neo needs quantum_nuclei: a list of "// &
                        '0-based atom indices, or of element symbols such as ["H"]')
         return
      end if
      if (n < 1) then
         call error%set(ERROR_VALIDATION, "keywords.neo.quantum_nuclei is empty")
         return
      end if
      call json%info(path//"(1)", found=found, var_type=kind)
      select case (kind)
      case (json_integer, json_real)
         call json%get(path, indices, found)
         if (.not. found) then
            call error%set(ERROR_VALIDATION, "keywords.neo.quantum_nuclei could not be read "// &
                           "as a list of integers")
            return
         end if
         if (any(indices < 0)) then
            call error%set(ERROR_VALIDATION, "keywords.neo.quantum_nuclei: atom indices "// &
                           "are 0-based and cannot be negative")
            return
         end if
         config%neo_quantum_indices = indices + 1
      case (json_string)
         allocate (config%neo_quantum_symbols(n))
         do i = 1, n
            call json%get(path//"("//int_to_key(i)//")", text, found)
            if (.not. found .or. len_trim(text) == 0) then
               call error%set(ERROR_VALIDATION, "keywords.neo.quantum_nuclei["// &
                              int_to_key(i - 1)//"] is not an element symbol")
               return
            end if
            config%neo_quantum_symbols(i) = trim(adjustl(text))
         end do
      case default
         call error%set(ERROR_VALIDATION, "keywords.neo.quantum_nuclei must be a list of "// &
                        "0-based atom indices or a list of element symbols")
         return
      end select
      config%neo_active = .true.
   end subroutine read_neo

   subroutine read_atom_charges(json, atom_charges, error)
      !! `properties.bonding_analysis.atom_charges`, one integer an atom
      !!
      !! What the integers may be, and whether there are as many as atoms, is
      !! the analysis's to check: it has the molecule.
      type(deck_file_t), intent(inout) :: json
      integer, allocatable, intent(inout) :: atom_charges(:)
      type(error_t), intent(inout) :: error

      character(len=*), parameter :: KEY = "properties.bonding_analysis.atom_charges"
      logical :: found
      integer :: i, kind, n

      if (error%has_error()) return
      call json%info(KEY, found=found, var_type=kind, n_children=n)
      if (.not. found) return
      if (kind /= json_array .or. n < 1) then
         call error%set(ERROR_VALIDATION, KEY//" is a list of integers, the charge of "// &
                        "each atom in the order of the geometry.")
         return
      end if
      allocate (atom_charges(n))
      do i = 1, n
         call require_int(json, KEY//"("//int_to_key(i)//")", atom_charges(i), error)
         if (error%has_error()) return
      end do
   end subroutine read_atom_charges

   subroutine read_conical_intersection(json, config, error)
      !! The `keywords.optimization` keys only a conical intersection search reads
      !!
      !! The values are checked here, where a bad one can be quoted back.
      !! Whether the rest of the deck can support the search is decided in
      !! `mqc_config_adapter`, which has the method and the fragment count.
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      character(len=*), parameter :: BLOCK = "keywords.optimization."
      logical :: found
      integer :: i, n
      integer :: states(2)

      if (error%has_error()) return
      call optional_string(json, BLOCK//"conical_method", config%opt_conical_method)

      call json%info(BLOCK//"states", found=found, n_children=n)
      if (found) then
         if (n /= 2) then
            call error%set(ERROR_VALIDATION, BLOCK//"states must be [state_i, state_j], "// &
                           "the two states to intersect.")
            return
         end if
         do i = 1, 2
            call require_int(json, BLOCK//"states("//int_to_key(i)//")", states(i), error)
            if (error%has_error()) return
         end do
         config%opt_conical_states = states
      end if

      call optional_positive_real(json, BLOCK//"penalty_strength", &
                                  config%opt_penalty_strength, error)
      call optional_positive_real(json, BLOCK//"penalty_width", config%opt_penalty_width, error)
      call optional_positive_real(json, BLOCK//"gap_tolerance", config%opt_gap_tolerance, error)
   end subroutine read_conical_intersection

   subroutine optional_positive_real(json, path, value, error)
      !! Read a real that has to be positive, leaving `value` alone when absent
      !!
      !! Zero or below would otherwise read as "not given" further on.
      type(deck_file_t), intent(inout) :: json
      character(len=*), intent(in) :: path
      real(dp), intent(inout) :: value
      type(error_t), intent(inout) :: error

      logical :: found

      if (error%has_error()) return
      call json%info(path, found=found)
      if (.not. found) return
      call require_real(json, path, value, error)
      if (error%has_error()) return
      if (value <= 0.0_dp) then
         call error%set(ERROR_VALIDATION, path//" is "//trim(to_char(value))// &
                        "; it must be positive.")
      end if
   end subroutine optional_positive_real

   subroutine read_frozen_atoms(json, config, error)
      !! `keywords.optimization.frozen_atoms`, a flat list of atom indices
      !!
      !! Zero-based in the deck, as every atom index in this format is, and
      !! stored one-based. The conversion happens once, here.
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      integer :: n_frozen, i, atom
      logical :: found

      call json%info("keywords.optimization.frozen_atoms", found=found, n_children=n_frozen)
      if (.not. found .or. n_frozen < 1) return

      allocate (config%opt_frozen_atoms(n_frozen))
      do i = 1, n_frozen
         atom = -1
         call optional_int(json, "keywords.optimization.frozen_atoms("// &
                           int_to_key(i)//")", atom)
         if (atom < 0) then
            call error%set(ERROR_VALIDATION, &
                           "keywords.optimization.frozen_atoms["//int_to_key(i - 1)// &
                           "] is not an atom index. Indices are 0-based.")
            return
         end if
         config%opt_frozen_atoms(i) = atom + 1
      end do
   end subroutine read_frozen_atoms

   subroutine read_constraints(json, config, error)
      !! `keywords.optimization.constraints`, one object per held coordinate
      !!
      !! Each names a `type` and the `atoms` it is measured over, and the two
      !! have to agree: a bond takes two atoms and a torsion four. The count is
      !! the only thing that can catch the mistake -- three atoms under
      !! `"type": "torsion"` is a perfectly well-formed list of integers.
      use mqc_optimizer_types, only: constraint_from_string, constraint_atom_count
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: prefix, kind_text
      integer :: n_cons, n_atoms_here, expected, i, k, atom
      logical :: found

      call json%info("keywords.optimization.constraints", found=found, n_children=n_cons)
      if (.not. found .or. n_cons < 1) return

      allocate (config%opt_constraint_kinds(n_cons))
      allocate (config%opt_constraint_atoms(4, n_cons))
      config%opt_constraint_atoms = 0

      do i = 1, n_cons
         prefix = "keywords.optimization.constraints("//int_to_key(i)//")"

         kind_text = ""
         call optional_string(json, prefix//".type", kind_text)
         config%opt_constraint_kinds(i) = constraint_from_string(kind_text)
         expected = constraint_atom_count(config%opt_constraint_kinds(i))
         if (expected == 0) then
            call error%set(ERROR_VALIDATION, shown(prefix)// &
                           ' has type "'//trim(kind_text)//'". Use bond, angle, '// &
                           "torsion, cartesian or bond-difference.")
            return
         end if

         call json%info(prefix//".atoms", found=found, n_children=n_atoms_here)
         if (.not. found) then
            call error%set(ERROR_VALIDATION, shown(prefix)// &
                           " names no atoms")
            return
         end if
         if (n_atoms_here /= expected) then
            call error%set(ERROR_VALIDATION, shown(prefix)//' is a "'// &
                           trim(kind_text)//'", which is measured over '// &
                           trim(to_char(expected))//" atoms, but "// &
                           trim(to_char(n_atoms_here))//" were given.")
            return
         end if

         do k = 1, n_atoms_here
            atom = -1
            call optional_int(json, prefix//".atoms("//int_to_key(k)//")", atom)
            if (atom < 0) then
               call error%set(ERROR_VALIDATION, shown(prefix)// &
                              " has an atom that is not an index. Indices are 0-based.")
               return
            end if
            config%opt_constraint_atoms(k, i) = atom + 1
         end do
      end do
   end subroutine read_constraints

   subroutine read_fukui_scf(json, config)
      !! Resolve `properties.fukui.scf` against `keywords.scf`
      !!
      !! **Must run after the `keywords.scf` block.** Inheritance here is a
      !! seed followed by an overwrite: every field starts at the value that
      !! converged the neutral, and `optional_*` leaves it alone when the deck
      !! does not name the key. That is why nothing below tests for "absent"
      !! and why no field carries a sentinel -- the state "unset" is spelled by
      !! the field still holding the inherited value.
      !!
      !! `inherit_scf: false` skips the seed, leaving the type defaults for
      !! anything the object does not name.
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config

      call optional_logical(json, "properties.fukui.scf.inherit_scf", &
                            config%fukui_scf%inherit_scf)

      if (config%fukui_scf%inherit_scf) then
         config%fukui_scf%max_iter = config%scf_maxiter
         config%fukui_scf%energy_tol = config%scf_tolerance
         config%fukui_scf%density_tol = config%scf_density_tolerance
         config%fukui_scf%grad_tol = config%scf_gradient_tolerance
         config%fukui_scf%linear_dependence = config%scf_linear_dependence
         config%fukui_scf%level_shift = config%scf_level_shift
         config%fukui_scf%use_diis = config%scf_use_diis
         config%fukui_scf%diis_size = config%scf_diis_size
         config%fukui_scf%incremental_fock = config%scf_incremental_fock
         config%fukui_scf%allow_crap_scf = config%allow_crap_scf
         if (allocated(config%scf_accelerator)) then
            config%fukui_scf%accelerator = config%scf_accelerator
         end if
         ! Both spellings, in the order `config_to_driver` resolves them for the
         ! neutral: `keywords.scf.guess` is the superseded one and
         ! `keywords.guess.type` the current one, so the latter wins where a
         ! deck somehow carries both.
         if (allocated(config%scf_guess)) config%fukui_scf%guess = config%scf_guess
         if (allocated(config%scf_convergence_metric)) then
            config%fukui_scf%convergence_metric = config%scf_convergence_metric
         end if
         if (allocated(config%guess_type)) config%fukui_scf%guess = config%guess_type
         ! The ladder comes across whole or not at all. A rung names a basis,
         ! and half a ladder is not a cheaper start -- it is a different one.
         if (allocated(config%guess_steps)) then
            config%fukui_scf%guess_steps = config%guess_steps
         end if
      end if

      call optional_int(json, "properties.fukui.scf.maxiter", config%fukui_scf%max_iter)
      call optional_real(json, "properties.fukui.scf.tolerance", config%fukui_scf%energy_tol)
      call optional_real(json, "properties.fukui.scf.density_tolerance", &
                         config%fukui_scf%density_tol)
      call optional_real(json, "properties.fukui.scf.gradient_tolerance", &
                         config%fukui_scf%grad_tol)
      call optional_real(json, "properties.fukui.scf.linear_dependence_threshold", &
                         config%fukui_scf%linear_dependence)
      call optional_real(json, "properties.fukui.scf.level_shift", &
                         config%fukui_scf%level_shift)
      call optional_logical(json, "properties.fukui.scf.diis", config%fukui_scf%use_diis)
      call optional_int(json, "properties.fukui.scf.diis_size", config%fukui_scf%diis_size)
      call optional_logical(json, "properties.fukui.scf.incremental_fock", &
                            config%fukui_scf%incremental_fock)
      call optional_logical(json, "properties.fukui.scf.allow_crap_scf", &
                            config%fukui_scf%allow_crap_scf)
      call read_fixed_string(json, "properties.fukui.scf.accelerator", &
                             config%fukui_scf%accelerator)
      call read_fixed_string(json, "properties.fukui.scf.convergence_metric", &
                             config%fukui_scf%convergence_metric)
      call read_fixed_string(json, "properties.fukui.scf.guess", config%fukui_scf%guess)
   end subroutine read_fukui_scf

   subroutine read_fixed_string(json, key, target)
      !! `optional_string` onto a fixed-length field, leaving it alone if absent
      !!
      !! `optional_string` takes a deferred-length allocatable, which the
      !! `character(len=32)` fields on `scf_numerics_t` are not. Reading into a
      !! local and assigning only when the key was there keeps the "absent
      !! means keep what you inherited" rule intact.
      type(deck_file_t), intent(inout) :: json
      character(len=*), intent(in) :: key
      character(len=*), intent(inout) :: target
      character(len=:), allocatable :: buf

      call optional_string(json, key, buf)
      if (allocated(buf)) target = buf
   end subroutine read_fixed_string

   subroutine read_guess_steps(json, config, error)
      !! The basis-set-projection ladder, one entry per preliminary SCF
      !!
      !! Order is the order written: the first step is the cheapest basis and the
      !! last hands its density to the target one from `model.basis`, which is not
      !! listed here. Three SCFs -- STO-3G, 6-31G, cc-pVTZ -- is two steps.
      !!
      !! The schema has already refused a `subscf` that does not belong to a
      !! projection guess, and a projection guess with no steps.
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: prefix
      integer :: n_steps, i
      logical :: found

      call json%info("keywords.guess.subscf.steps", found=found, n_children=n_steps)
      if (.not. found .or. n_steps < 1) return

      allocate (config%guess_steps(n_steps))
      do i = 1, n_steps
         prefix = "keywords.guess.subscf.steps("//trim(to_char(i))//")"
         call optional_string(json, prefix//".basis", config%guess_steps(i)%basis)
         if (.not. allocated(config%guess_steps(i)%basis)) then
            call error%set(ERROR_VALIDATION, shown(prefix)//" has no basis")
            return
         end if
         call optional_int(json, prefix//".maxiter", config%guess_steps(i)%maxiter)
         call optional_real(json, prefix//".tolerance", config%guess_steps(i)%tolerance)
      end do
   end subroutine read_guess_steps

   subroutine read_molecule(json, prefix, base_dir, charge, multiplicity, geom, &
                            nfrag, fragments, uniform, nbonds, nbroken, bonds, error)
      !! One entry of the molecules array
      type(deck_file_t), intent(inout) :: json
      character(len=*), intent(in) :: prefix    !! e.g. "molecules(1)"
      character(len=*), intent(in) :: base_dir  !! For resolving a relative xyz path
      integer, intent(out) :: charge, multiplicity
      type(geometry_type), intent(inout) :: geom
      integer, intent(out) :: nfrag
      type(input_fragment_t), allocatable, intent(out) :: fragments(:)
      logical, intent(out) :: uniform
      integer, intent(out) :: nbonds, nbroken
      type(bond_t), allocatable, intent(out) :: bonds(:)
      type(error_t), intent(out) :: error

      charge = 0
      multiplicity = 1
      nfrag = 0
      nbonds = 0
      nbroken = 0

      call read_molecule_geometry(json, prefix, base_dir, geom, error)
      if (error%has_error()) return

      call require_int(json, prefix//".molecular_charge", charge, error)
      if (error%has_error()) return
      call require_int(json, prefix//".molecular_multiplicity", multiplicity, error)
      if (error%has_error()) return
      if (multiplicity <= 0) then
         call error%set(ERROR_VALIDATION, shown(prefix)//".molecular_multiplicity must be >= 1")
         return
      end if

      call read_fragments(json, prefix, base_dir, geom%natoms, nfrag, fragments, uniform, error)
      if (error%has_error()) return

      call read_connectivity(json, prefix, geom%natoms, nfrag, fragments, &
                             nbonds, nbroken, bonds, error)
   end subroutine read_molecule

   subroutine read_spin_scaling(json, config)
      !! `keywords.correlation.scs` and its two factors
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config   !! `corr_scs` as the method name set it

      type(mqc_config_t) :: defaults
      logical :: name_scales

      name_scales = config%corr_scs
      call optional_logical(json, "keywords.correlation.scs", config%corr_scs)
      ! A plain method name left both factors at one. Asked for by the key, the
      ! scaling starts from the factors the key is documented to have.
      if (config%corr_scs .and. .not. name_scales) then
         config%corr_scs_ss = defaults%corr_scs_ss
         config%corr_scs_os = defaults%corr_scs_os
      end if
      call optional_real(json, "keywords.correlation.scs_ss", config%corr_scs_ss)
      call optional_real(json, "keywords.correlation.scs_os", config%corr_scs_os)
   end subroutine read_spin_scaling

   subroutine read_correlation_basis(json, config, error)
      !! `keywords.correlation.aux_basis`, refused where nothing would fit with it
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      if (error%has_error()) return
      call optional_string(json, "keywords.correlation.aux_basis", config%corr_aux_basis)
      if (.not. allocated(config%corr_aux_basis)) return
      if (config%corr_density_fitting) return
      ! A double hybrid's second-order term is fitted when a fitting set is
      ! named. Whether the functional is one is not known here; the backend
      ! knows, and refuses it for one that is not.
      if (config%method == METHOD_TYPE_DFT) return
      call error%set(ERROR_VALIDATION, "keywords.correlation.aux_basis was given, and "// &
                     "this calculation fits no correlation integrals. Use a fitted "// &
                     "method such as 'ri-mp2' or 'dlpno-mp2', or remove it.")
   end subroutine read_correlation_basis

   subroutine read_local_correlation(json, config, error)
      !! `keywords.correlation.local`, the truncation of a DLPNO-MP2 energy
      !!
      !! `accuracy` sets every threshold and is read first, so a threshold
      !! named beside it replaces that one of the set.
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
         !! `corr_local%enabled` in: whether the method name asks for it
      type(error_t), intent(inout) :: error

      character(len=*), parameter :: KEY = "keywords.correlation.local"
      character(len=:), allocatable :: text
      logical :: given

      if (error%has_error()) return
      call json%info(KEY, found=given)
      if (given .and. .not. config%corr_local%enabled) then
         if (config%method /= METHOD_TYPE_DFT) then
            call error%set(ERROR_VALIDATION, KEY//" was given, and model.method is not a "// &
                           "local method. Set model.method to 'dlpno-mp2', or remove it.")
            return
         end if
         ! A double hybrid has no local spelling, so the block is the request.
         config%corr_local%enabled = .true.
      end if
      if (.not. config%corr_local%enabled) return
      if (config%method /= METHOD_TYPE_DFT .and. .not. config%corr_density_fitting) then
         call error%set(ERROR_VALIDATION, "keywords.correlation.density_fitting is off, and "// &
                        "'dlpno-mp2' has no unfitted form. Remove it, or use 'mp2'.")
         return
      end if

      call optional_string(json, KEY//".accuracy", text)
      if (allocated(text)) then
         call config%corr_local%set_accuracy(to_lower(trim(adjustl(text))), error)
         if (error%has_error()) return
         deallocate (text)
      end if
      call optional_string(json, KEY//".localization", text)
      if (allocated(text)) then
         if (len_trim(adjustl(text)) > len(config%corr_local%localization)) then
            call error%set(ERROR_VALIDATION, KEY//".localization must be boys or ibo, not '"// &
                           trim(text)//"'")
            return
         end if
         config%corr_local%localization = to_lower(trim(adjustl(text)))
      end if
      associate (local => config%corr_local)
         call optional_real(json, KEY//".pno_threshold", local%pno_threshold)
         call optional_real(json, KEY//".domain_threshold", local%domain_threshold)
         call optional_real(json, KEY//".fitting_threshold", local%fitting_threshold)
         call optional_real(json, KEY//".pair_threshold", local%pair_threshold)
         call optional_real(json, KEY//".pair_overlap_threshold", local%pair_overlap_threshold)
         call optional_real(json, KEY//".fock_threshold", local%fock_threshold)
         call optional_real(json, KEY//".integral_threshold", local%integral_threshold)
         call optional_real(json, KEY//".convergence", local%convergence)
         call optional_int(json, KEY//".max_iter", local%max_iter)
      end associate
      call config%corr_local%validate(error)
   end subroutine read_local_correlation

   subroutine read_ormas_partition(json, config, error)
      !! `keywords.mcscf.ormas`, the subspaces and their occupation windows
      !!
      !! Absent leaves the arrays unallocated, which is what a complete active
      !! space looks like from here. The schema has already established that
      !! there are three lists of one length or `lone_pair_holes` in their
      !! place, so this only reads.
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      integer :: n_spaces, n_atoms, i
      logical :: found

      if (error%has_error()) return
      call json%info("keywords.mcscf.ormas.lone_pair_holes", found=found)
      if (found) then
         call require_int(json, "keywords.mcscf.ormas.lone_pair_holes", &
                          config%mcscf_ormas_lone_pair_holes, error)
         if (error%has_error()) return
         if (config%mcscf_ormas_lone_pair_holes < 0) then
            call error%set(ERROR_VALIDATION, "keywords.mcscf.ormas.lone_pair_holes is "// &
                           "the most electrons the lone pairs may lose between them, "// &
                           "so it is zero or more")
            return
         end if
         call read_lone_pair_partition(json, config, error)
         if (error%has_error()) return
         call read_coupled_steps(json, config, error)
         if (error%has_error()) return
         call json%info("keywords.mcscf.ormas.lone_pairs", found=found, n_children=n_atoms)
         if (.not. found) return
         allocate (config%mcscf_ormas_lone_pairs(n_atoms))
         do i = 1, n_atoms
            call require_int(json, "keywords.mcscf.ormas.lone_pairs("//int_to_key(i)//")", &
                             config%mcscf_ormas_lone_pairs(i), error)
            if (error%has_error()) return
         end do
         if (n_atoms < 1 .or. any(config%mcscf_ormas_lone_pairs < 0)) then
            call error%set(ERROR_VALIDATION, "keywords.mcscf.ormas.lone_pairs lists how "// &
                           "many lone pairs each atom has, one entry per atom and none "// &
                           "negative")
         end if
         return
      end if
      call json%info("keywords.mcscf.ormas.subspaces", found=found, n_children=n_spaces)
      if (.not. found .or. n_spaces <= 0) return

      allocate (config%mcscf_ormas_subspaces(n_spaces))
      allocate (config%mcscf_ormas_min_electrons(n_spaces))
      allocate (config%mcscf_ormas_max_electrons(n_spaces))

      do i = 1, n_spaces
         call require_int(json, "keywords.mcscf.ormas.subspaces("// &
                          int_to_key(i)//")", config%mcscf_ormas_subspaces(i), error)
         call require_int(json, "keywords.mcscf.ormas.min_electrons("// &
                          int_to_key(i)//")", config%mcscf_ormas_min_electrons(i), error)
         call require_int(json, "keywords.mcscf.ormas.max_electrons("// &
                          int_to_key(i)//")", config%mcscf_ormas_max_electrons(i), error)
         if (error%has_error()) return
      end do
   end subroutine read_ormas_partition

   subroutine read_lone_pair_partition(json, config, error)
      !! `keywords.mcscf.ormas.lone_pair_partition`: what chooses the lone pairs
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: text

      call optional_string(json, "keywords.mcscf.ormas.lone_pair_partition", text)
      if (.not. allocated(text)) return
      select case (to_lower(trim(adjustl(text))))
      case ("energy")
         config%mcscf_ormas_atomic_partition = .false.
      case ("atomic")
         config%mcscf_ormas_atomic_partition = .true.
      case default
         call error%set(ERROR_VALIDATION, "keywords.mcscf.ormas.lone_pair_partition '"// &
                        trim(text)//"' is not known. 'energy' lets the orbital "// &
                        "optimisation choose the lone pairs, and 'atomic' holds each to "// &
                        "one atom.")
      end select
   end subroutine read_lone_pair_partition

   subroutine read_coupled_steps(json, config, error)
      !! `keywords.mcscf.ormas.coupled_steps`, refused where false is no choice
      !! there is
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      character(len=*), parameter :: KEY = "keywords.mcscf.ormas.coupled_steps: false "

      call optional_logical(json, "keywords.mcscf.ormas.coupled_steps", &
                            config%mcscf_ormas_coupled_steps)
      if (config%mcscf_ormas_coupled_steps) return
      if (.not. config%mcscf_ormas_atomic_partition) then
         call error%set(ERROR_VALIDATION, KEY//"needs lone_pair_partition 'atomic'. Where the "// &
                        "energy chooses the lone pairs, rotating them into the bonding "// &
                        "orbitals does nearly what a hole does, and orbitals stepped at a "// &
                        "fixed CI vector creep along it for thousands of iterations.")
      else if (config%mcscf_ormas_lone_pair_holes < 1) then
         call error%set(ERROR_VALIDATION, KEY//"is for lone_pair_holes of one or more. "// &
                        "Without a hole the steps are never coupled to the CI vector.")
      end if
   end subroutine read_coupled_steps

   subroutine read_mcscf_pt2(json, config, error)
      !! `keywords.mcscf.pt2`: the perturbative correction on the CAS wave function
      !!
      !! "nevpt2" (or "sc-nevpt2") is strongly contracted NEVPT2, the only one
      !! implemented. CASPT2 and the partially contracted and quasi-degenerate
      !! NEVPT2 variants are refused by name rather than read as the one that
      !! exists, since each gives a different number.
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: text

      if (error%has_error()) return
      call optional_string(json, "keywords.mcscf.pt2", text)
      if (.not. allocated(text)) return
      select case (to_lower(trim(adjustl(text))))
      case ("none", "")
         config%mcscf_nevpt2 = .false.
      case ("nevpt2", "sc-nevpt2")
         config%mcscf_nevpt2 = .true.
      case ("caspt2", "rs2", "ms-caspt2", "xms-caspt2", "pc-nevpt2", "qd-nevpt2")
         call error%set(ERROR_VALIDATION, "keywords.mcscf.pt2 '"//trim(text)// &
                        "' is not implemented. Strongly contracted NEVPT2 ('nevpt2') "// &
                        "is the only perturbative correction on a CAS wave function.")
      case default
         call error%set(ERROR_VALIDATION, "keywords.mcscf.pt2 '"//trim(text)// &
                        "' is not a correction this program knows. Use 'nevpt2' or "// &
                        "leave the key out.")
      end select
   end subroutine read_mcscf_pt2

   subroutine read_mcscf_state_averaging(json, config, error)
      !! `keywords.mcscf.n_states` and `.weights`: how many roots the
      !! orbitals average over, and how much each one counts
      !!
      !! Absent weights default to an equal average over `n_states` roots --
      !! the one default that needs `n_states` first, so it is filled in here
      !! rather than on the field itself. Left unallocated when `n_states` is
      !! 1, since nothing downstream reads a single-state weight and an
      !! always-allocated `[1.0]` would be one more thing to keep in sync with
      !! the default.
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      real(dp), parameter :: WEIGHT_SUM_TOLERANCE = 1.0e-10_dp
         !! How far the weights may sum from one: loose enough for a deck's
         !! decimal thirds, tight enough that a typo is caught.
      real(dp) :: total
      integer :: n_weights, i
      logical :: found

      if (error%has_error()) return
      call optional_int(json, "keywords.mcscf.n_states", config%mcscf_n_states)
      if (config%mcscf_n_states < 1) then
         call error%set(ERROR_VALIDATION, "keywords.mcscf.n_states is "// &
                        trim(to_char(config%mcscf_n_states))//"; a state average "// &
                        "needs at least one root.")
         return
      end if

      call json%info("keywords.mcscf.weights", found=found, n_children=n_weights)
      if (.not. found) then
         if (config%mcscf_n_states > 1) then
            allocate (config%mcscf_state_weights(config%mcscf_n_states))
            config%mcscf_state_weights = 1.0_dp/real(config%mcscf_n_states, dp)
         end if
         call read_mcscf_gradient_roots(json, config, error)
         if (error%has_error()) return
         call read_mcscf_nac_pairs(json, config, error)
         return
      end if

      if (n_weights /= config%mcscf_n_states) then
         call error%set(ERROR_VALIDATION, "keywords.mcscf.weights has "// &
                        trim(to_char(n_weights))//" entries but keywords.mcscf.n_states "// &
                        "asks for "//trim(to_char(config%mcscf_n_states))// &
                        ": one weight per state.")
         return
      end if

      allocate (config%mcscf_state_weights(n_weights))
      total = 0.0_dp
      do i = 1, n_weights
         call require_real(json, "keywords.mcscf.weights("//int_to_key(i)//")", &
                           config%mcscf_state_weights(i), error)
         if (error%has_error()) return
         if (config%mcscf_state_weights(i) < 0.0_dp) then
            call error%set(ERROR_VALIDATION, "keywords.mcscf.weights["// &
                           int_to_key(i - 1)//"] is "// &
                           trim(to_char(config%mcscf_state_weights(i)))// &
                           "; a state weight cannot be negative.")
            return
         end if
         total = total + config%mcscf_state_weights(i)
      end do
      if (abs(total - 1.0_dp) > WEIGHT_SUM_TOLERANCE) then
         call error%set(ERROR_VALIDATION, "keywords.mcscf.weights sums to "// &
                        trim(to_char(total))//", not 1. State weights must add to one.")
         return
      end if
      call read_mcscf_gradient_roots(json, config, error)
      if (error%has_error()) return
      call read_mcscf_nac_pairs(json, config, error)
   end subroutine read_mcscf_state_averaging

   subroutine read_mcscf_gradient_roots(json, config, error)
      !! `keywords.mcscf.gradient_roots`: the string `"all"` or a list of
      !! 1-based root indices -- which states a Gradient driver's fused
      !! multi-root SA-CASSCF gradient builds. `"all"` and an
      !! absent key both resolve to `config%mcscf_gradient_roots` left
      !! unallocated; called from `read_mcscf_state_averaging`, after
      !! `mcscf_n_states` is already set, since a list is validated against it.
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      character(len=*), parameter :: PATH = "keywords.mcscf.gradient_roots"
      character(len=:), allocatable :: text
      integer, allocatable :: roots(:)
      logical :: found
      integer :: kind, n, i, j

      if (error%has_error()) return
      call json%info(PATH, found=found, n_children=n)
      if (.not. found) return
      call json%info(PATH, found=found, var_type=kind)

      if (kind == json_string) then
         call require_string(json, PATH, text, error)
         if (error%has_error()) return
         if (trim(adjustl(text)) /= "all") then
            call error%set(ERROR_VALIDATION, PATH//" is '"//trim(text)//"'; the only "// &
                           "accepted string is 'all' (or give an explicit list of roots).")
         end if
         return
      end if

      if (n < 1) then
         call error%set(ERROR_VALIDATION, PATH//" is empty; give at least one root.")
         return
      end if
      allocate (roots(n))
      do i = 1, n
         call require_int(json, PATH//"("//int_to_key(i)//")", roots(i), error)
         if (error%has_error()) return
         if (roots(i) < 1 .or. roots(i) > config%mcscf_n_states) then
            call error%set(ERROR_VALIDATION, PATH//"["//int_to_key(i - 1)//"] is "// &
                           trim(to_char(roots(i)))//"; roots are 1-based and there are "// &
                           trim(to_char(config%mcscf_n_states))//" averaged states.")
            return
         end if
         do j = 1, i - 1
            if (roots(j) == roots(i)) then
               call error%set(ERROR_VALIDATION, PATH//" repeats root "// &
                              trim(to_char(roots(i)))//".")
               return
            end if
         end do
      end do
      config%mcscf_gradient_roots = roots
   end subroutine read_mcscf_gradient_roots

   subroutine read_mcscf_nac_pairs(json, config, error)
      !! `keywords.mcscf.nac_pairs`: an explicit list of `[state_i, state_j]`
      !! pairs (1-based, distinct) -- which nonadiabatic couplings a Gradient
      !! driver's `czt_sa_casscf_nacs` builds. Absent leaves
      !! `config%mcscf_nac_pairs` unallocated (no NAC requested); unlike
      !! `gradient_roots` there is no `"all"` spelling, since the pair count
      !! grows with the square of `n_states`. Called from
      !! `read_mcscf_state_averaging`, after `mcscf_n_states` is set, since
      !! each pair is validated against it.
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      character(len=*), parameter :: PATH = "keywords.mcscf.nac_pairs"
      character(len=:), allocatable :: pair_path
      integer, allocatable :: pair(:), pairs(:, :)
      logical :: found
      integer :: n, ip, jp, k

      if (error%has_error()) return
      call json%info(PATH, found=found, n_children=n)
      if (.not. found) return
      if (n < 1) then
         call error%set(ERROR_VALIDATION, PATH//" is empty; give at least one pair.")
         return
      end if

      allocate (pairs(2, n))
      do ip = 1, n
         pair_path = PATH//"("//int_to_key(ip)//")"
         call json%get(pair_path, pair, found)
         if (.not. found .or. .not. allocated(pair)) then
            call error%set(ERROR_PARSE, shown(pair_path)//" is not a list")
            return
         end if
         if (size(pair) /= 2) then
            call error%set(ERROR_VALIDATION, shown(pair_path)//" must be [state_i, state_j]")
            return
         end if
         do k = 1, 2
            if (pair(k) < 1 .or. pair(k) > config%mcscf_n_states) then
               call error%set(ERROR_VALIDATION, shown(pair_path)//" entry "// &
                              trim(to_char(pair(k)))//" is not one of the "// &
                              trim(to_char(config%mcscf_n_states))//" averaged states.")
               return
            end if
         end do
         if (pair(1) == pair(2)) then
            call error%set(ERROR_VALIDATION, shown(pair_path)//": a coupling needs two "// &
                           "different states, not ["//trim(to_char(pair(1)))//", "// &
                           trim(to_char(pair(2)))//"].")
            return
         end if
         pairs(:, ip) = pair
         do jp = 1, ip - 1
            if ((pairs(1, jp) == pair(1) .and. pairs(2, jp) == pair(2)) .or. &
                (pairs(1, jp) == pair(2) .and. pairs(2, jp) == pair(1))) then
               call error%set(ERROR_VALIDATION, PATH//" repeats the pair ["// &
                              trim(to_char(pair(1)))//", "//trim(to_char(pair(2)))//"].")
               return
            end if
         end do
      end do
      config%mcscf_nac_pairs = pairs
   end subroutine read_mcscf_nac_pairs

   subroutine read_avas_orbitals(json, config, error)
      !! `keywords.mcscf.avas.orbitals`, a list of atomic orbital labels
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: label
      integer :: n_labels, i
      logical :: found

      if (error%has_error()) return
      call json%info("keywords.mcscf.avas.orbitals", found=found, n_children=n_labels)
      if (.not. found .or. n_labels <= 0) return

      allocate (character(len=MAX_ORBITAL_LABEL_LEN) :: config%mcscf_avas_orbitals(n_labels))
      do i = 1, n_labels
         call require_string(json, "keywords.mcscf.avas.orbitals("//int_to_key(i)//")", &
                             label, error)
         if (error%has_error()) return
         if (len_trim(label) > MAX_ORBITAL_LABEL_LEN) then
            call error%set(ERROR_VALIDATION, "the orbital label '"//trim(label)// &
                           "' is longer than "//int_to_key(MAX_ORBITAL_LABEL_LEN)// &
                           " characters. They read like 'N 2p' or 'Cr 3d'.")
            return
         end if
         config%mcscf_avas_orbitals(i) = trim(adjustl(label))
      end do
   end subroutine read_avas_orbitals

   subroutine read_molecule_geometry(json, prefix, base_dir, geom, error)
      !! Either an xyz file reference or inline symbols plus a flat coordinate list
      type(deck_file_t), intent(inout) :: json
      character(len=*), intent(in) :: prefix, base_dir
      type(geometry_type), intent(inout) :: geom
      type(error_t), intent(out) :: error

      character(len=:), allocatable :: xyz_rel, symbol
      real(dp), allocatable :: flat(:)
      integer :: natoms, iatom
      logical :: has_xyz, has_symbols, found

      call json%info(prefix//".xyz", found=has_xyz)
      call json%info(prefix//".symbols", found=has_symbols, n_children=natoms)

      if (has_xyz .and. has_symbols) then
         call error%set(ERROR_VALIDATION, shown(prefix)// &
                        ": give either xyz or symbols+geometry, not both")
         return
      end if

      if (has_xyz) then
         call require_string(json, prefix//".xyz", xyz_rel, error)
         if (error%has_error()) return
         ! Relative to the input deck, so a deck and its geometries travel
         ! together regardless of where the job is launched from.
         call read_xyz_file(join_path(base_dir, xyz_rel), geom, error)
         if (error%has_error()) call error%add_context(shown(prefix)//".xyz")
         return
      end if

      if (.not. has_symbols .or. natoms <= 0) then
         call error%set(ERROR_VALIDATION, shown(prefix)// &
                        ": must give either xyz or symbols+geometry")
         return
      end if

      call json%get(prefix//".geometry", flat, found)
      if (.not. found .or. .not. allocated(flat)) then
         call error%set(ERROR_VALIDATION, shown(prefix)//".geometry is missing")
         return
      end if
      if (size(flat) /= 3*natoms) then
         call error%set(ERROR_VALIDATION, shown(prefix)//".geometry: expected "// &
                        int_to_key(3*natoms)//" values, got "//int_to_key(size(flat)))
         return
      end if

      geom%natoms = natoms
      allocate (character(len=MAX_ELEMENT_SYMBOL_LEN) :: geom%elements(natoms))
      allocate (geom%coords(3, natoms))
      do iatom = 1, natoms
         call require_string(json, prefix//".symbols("//int_to_key(iatom)//")", symbol, error)
         if (error%has_error()) return
         geom%elements(iatom) = trim(adjustl(symbol))
         geom%coords(1:3, iatom) = flat(3*(iatom - 1) + 1:3*iatom)
      end do
   end subroutine read_molecule_geometry

   subroutine read_fragments(json, prefix, base_dir, natoms, nfrag, fragments, uniform, error)
      !! The fragments array, with its parallel charge, multiplicity and potential lists
      !!
      !! `fragment_potentials` is the one of those that may be given as a **single
      !! string rather than a list**, when `uniform_system` says every fragment is
      !! the same species.
      !!
      !! Potential paths are resolved against the deck, exactly as `xyz` is.
      !!
      !! `uniform_system` is checked rather than believed: fragments claimed
      !! uniform must agree in atom count, so a deck that mixes species and says
      !! otherwise is refused rather than handed the wrong potential.
      type(deck_file_t), intent(inout) :: json
      character(len=*), intent(in) :: prefix
      character(len=*), intent(in) :: base_dir  !! For resolving relative potential paths
      integer, intent(in) :: natoms
      integer, intent(out) :: nfrag
      type(input_fragment_t), allocatable, intent(out) :: fragments(:)
      logical, intent(out) :: uniform
      type(error_t), intent(out) :: error

      integer, allocatable :: indices(:)
      character(len=:), allocatable :: frag_path, shared, one
      integer :: ifrag, n_here, n_pot
      logical :: found, has_list

      nfrag = 0
      uniform = .false.
      call json%info(prefix//".fragments", found=found, n_children=nfrag)
      if (.not. found .or. nfrag <= 0) then
         nfrag = 0
         return
      end if

      call optional_logical(json, prefix//".uniform_system", uniform)

      ! A single string broadcasts; a list is read per fragment. Which one was written
      ! is settled by asking for the string first -- `json%get` on a list into a scalar
      ! does not find one, so this distinguishes the two without inspecting types.
      call json%get(prefix//".fragment_potentials", shared, found)
      if (.not. (found .and. allocated(shared))) then
         if (allocated(shared)) deallocate (shared)
      end if
      n_pot = 0
      call json%info(prefix//".fragment_potentials", found=has_list, n_children=n_pot)
      has_list = has_list .and. .not. allocated(shared)
      if (has_list .and. n_pot /= nfrag) then
         call error%set(ERROR_VALIDATION, shown(prefix)// &
                        ": 'fragment_potentials' has "//int_to_key(n_pot)// &
                        " entries for "//int_to_key(nfrag)//" fragments")
         return
      end if
      if (allocated(shared) .and. .not. uniform .and. nfrag > 1) then
         call error%set(ERROR_VALIDATION, shown(prefix)// &
                        ": 'fragment_potentials' is a single potential for "// &
                        int_to_key(nfrag)//" fragments, which only makes sense with "// &
                        "'uniform_system': true")
         return
      end if

      allocate (fragments(nfrag))
      do ifrag = 1, nfrag
         frag_path = prefix//".fragments("//int_to_key(ifrag)//")"

         call json%get(frag_path, indices, found)
         if (.not. found .or. .not. allocated(indices)) then
            call error%set(ERROR_PARSE, shown(frag_path)//" is not a list of atom indices")
            return
         end if
         n_here = size(indices)
         if (n_here == 0) then
            call error%set(ERROR_VALIDATION, shown(frag_path)//" is empty")
            return
         end if
         if (any(indices < 0) .or. any(indices >= natoms)) then
            call error%set(ERROR_VALIDATION, shown(frag_path)// &
                           ": atom index out of range for natoms="//int_to_key(natoms)// &
                           " (indices are 0-based)")
            return
         end if
         fragments(ifrag)%indices = indices

         ! Charges and multiplicities default per fragment, so a missing list
         ! is neutral singlets rather than an error.
         fragments(ifrag)%charge = 0
         fragments(ifrag)%multiplicity = 1
         call optional_int(json, prefix//".fragment_charges("//int_to_key(ifrag)//")", &
                           fragments(ifrag)%charge)
         call optional_int(json, prefix//".fragment_multiplicities("//int_to_key(ifrag)//")", &
                           fragments(ifrag)%multiplicity)

         ! A fragment with no potential named for it stays quantum, so an absent
         ! entry is not an error -- it is the mixed QM/EFP case.
         if (allocated(shared)) then
            fragments(ifrag)%potential = join_path(base_dir, shared)
         else if (has_list) then
            if (allocated(one)) deallocate (one)
            call json%get(prefix//".fragment_potentials("//int_to_key(ifrag)//")", &
                          one, found)
            if (found .and. allocated(one)) then
               if (len_trim(one) > 0) then
                  fragments(ifrag)%potential = join_path(base_dir, trim(one))
               end if
            end if
         end if
      end do

      ! The uniformity claim, checked. Atom count is the cheap necessary
      ! condition for a potential's atoms to be superposable onto a fragment's;
      ! the loader still checks composition when it reads the file, which is
      ! where the elements become known.
      if (uniform) then
         do ifrag = 2, nfrag
            if (size(fragments(ifrag)%indices) /= size(fragments(1)%indices)) then
               call error%set(ERROR_VALIDATION, shown(prefix)// &
                              ": 'uniform_system' is true but fragment "// &
                              int_to_key(ifrag)//" has "// &
                              int_to_key(size(fragments(ifrag)%indices))// &
                              " atoms where the first has "// &
                              int_to_key(size(fragments(1)%indices)))
               return
            end if
         end do
      end if
   end subroutine read_fragments

   subroutine read_connectivity(json, prefix, natoms, nfrag, fragments, &
                                nbonds, nbroken, bonds, error)
      !! The connectivity list, deriving which bonds fragmentation breaks
      type(deck_file_t), intent(inout) :: json
      character(len=*), intent(in) :: prefix
      integer, intent(in) :: natoms, nfrag
      type(input_fragment_t), allocatable, intent(in) :: fragments(:)
      integer, intent(out) :: nbonds, nbroken
      type(bond_t), allocatable, intent(out) :: bonds(:)
      type(error_t), intent(out) :: error

      integer, allocatable :: triple(:)
      character(len=:), allocatable :: bond_path
      integer :: ibond
      logical :: found

      nbonds = 0
      nbroken = 0
      call json%info(prefix//".connectivity", found=found, n_children=nbonds)
      if (.not. found .or. nbonds <= 0) then
         nbonds = 0
         return
      end if

      allocate (bonds(nbonds))
      do ibond = 1, nbonds
         bond_path = prefix//".connectivity("//int_to_key(ibond)//")"
         call json%get(bond_path, triple, found)
         if (.not. found .or. .not. allocated(triple)) then
            call error%set(ERROR_PARSE, shown(bond_path)//" is not a list")
            return
         end if
         if (size(triple) /= 3) then
            call error%set(ERROR_VALIDATION, shown(bond_path)//" must be [i, j, order]")
            return
         end if
         if (any(triple(1:2) < 0) .or. any(triple(1:2) >= natoms)) then
            call error%set(ERROR_VALIDATION, shown(bond_path)// &
                           ": atom index out of range for natoms="//int_to_key(natoms))
            return
         end if
         if (triple(3) <= 0) then
            call error%set(ERROR_VALIDATION, shown(bond_path)//": bond order must be positive")
            return
         end if

         bonds(ibond)%atom_i = triple(1)
         bonds(ibond)%atom_j = triple(2)
         bonds(ibond)%order = triple(3)
         bonds(ibond)%is_broken = bond_is_broken(triple(1), triple(2), nfrag, fragments)
         if (bonds(ibond)%is_broken) nbroken = nbroken + 1
      end do
   end subroutine read_connectivity

   pure function bond_is_broken(atom_i, atom_j, nfrag, fragments) result(broken)
      !! Whether fragmentation severs the bond between two atoms
      !!
      !! Broken means the two atoms do not belong to the same set of fragments.
      !! Comparing *sets* rather than asking "are they both in some fragment"
      !! is what makes this correct for overlapping fragments, where an atom
      !! can legitimately be in more than one.
      integer, intent(in) :: atom_i, atom_j
      integer, intent(in) :: nfrag
      type(input_fragment_t), allocatable, intent(in) :: fragments(:)
      logical :: broken

      integer :: ifrag
      logical :: in_i, in_j

      broken = .false.
      if (nfrag <= 0 .or. .not. allocated(fragments)) return

      do ifrag = 1, nfrag
         in_i = any(fragments(ifrag)%indices == atom_i)
         in_j = any(fragments(ifrag)%indices == atom_j)
         if (in_i .neqv. in_j) then
            broken = .true.
            return
         end if
      end do
   end function bond_is_broken

   ! ==========================================================================
   !  Accessors
   !
   !  json-fortran reports a missing key through `found` rather than failing,
   !  so "required" and "optional" differ only in what happens when it is
   !  false. The optional forms leave the target at whatever default the config
   !  type declared, which is how the defaults stay in one place.
   ! ==========================================================================

   subroutine look_for(json, path, wanted, found)
      !! Whether a key is there with a value of its type
      !!
      !! A value of another type, `null` among them, is noted in
      !! `json%wrong_type`, which refuses the deck, and counts as absent here.
      ! The library turns one type into another where it can: 1.5 is the integer
      ! 1, "yes" is false, null is NaN. Where it cannot it says the key is
      ! absent. Either way the deck ran on something it did not say.
      type(deck_file_t), intent(inout) :: json
      character(len=*), intent(in) :: path
      integer, intent(in) :: wanted   !! `json_integer`, `json_real`, ...
      logical, intent(out) :: found

      real(dp) :: number
      integer :: kind
      logical :: there

      found = .false.
      call json%info(path, found=there, var_type=kind)
      if (.not. there) return
      number = 0.0_dp
      if (kind == json_real) call json%get(path, number, there)
      found = json_type_fits(kind, wanted, number)
      if (found .or. allocated(json%wrong_type)) return
      json%wrong_type = shown(path)//" must be "//json_type_name(wanted)// &
                        ", and the deck gives it "//json_type_name(kind)//"."
   end subroutine look_for

   pure function shown(path) result(text)
      !! A path as a message gives it: the library's `molecules(1).fragments(2)`
      !! is `molecules[0].fragments[1]`
      character(len=*), intent(in) :: path
      character(len=:), allocatable :: text

      integer :: at, opened, closed, number, status

      text = ""
      at = 1
      do
         opened = index(path(at:), "(")
         if (opened == 0) exit
         opened = at + opened - 1
         closed = opened + index(path(opened:), ")") - 1
         if (closed < opened) exit
         read (path(opened + 1:closed - 1), *, iostat=status) number
         if (status /= 0) exit
         text = text//path(at:opened - 1)//"["//int_to_key(number - 1)//"]"
         at = closed + 1
      end do
      text = text//path(at:)
   end function shown

   subroutine get_string(json, path, value, found)
      !! `json%get`, for a key whose value has to have this type
      type(deck_file_t), intent(inout) :: json
      character(len=*), intent(in) :: path
      character(len=:), allocatable, intent(out) :: value
      logical, intent(out) :: found

      call look_for(json, path, json_string, found)
      if (found) call json%get(path, value, found)
   end subroutine get_string

   subroutine get_int(json, path, value, found)
      !! `json%get`, for a key whose value has to have this type
      type(deck_file_t), intent(inout) :: json
      character(len=*), intent(in) :: path
      integer, intent(out) :: value
      logical, intent(out) :: found

      value = 0
      call look_for(json, path, json_integer, found)
      if (found) call json%get(path, value, found)
   end subroutine get_int

   subroutine get_real(json, path, value, found)
      !! `json%get`, for a key whose value has to have this type
      type(deck_file_t), intent(inout) :: json
      character(len=*), intent(in) :: path
      real(dp), intent(out) :: value
      logical, intent(out) :: found

      value = 0.0_dp
      call look_for(json, path, json_real, found)
      if (found) call json%get(path, value, found)
   end subroutine get_real

   subroutine get_logical(json, path, value, found)
      !! `json%get`, for a key whose value has to have this type
      type(deck_file_t), intent(inout) :: json
      character(len=*), intent(in) :: path
      logical, intent(out) :: value
      logical, intent(out) :: found

      value = .false.
      call look_for(json, path, json_logical, found)
      if (found) call json%get(path, value, found)
   end subroutine get_logical

   subroutine require_string(json, path, value, error)
      !! Fetch a string, or record a missing-key error
      type(deck_file_t), intent(inout) :: json
      character(len=*), intent(in) :: path
      character(len=:), allocatable, intent(out) :: value
      type(error_t), intent(out) :: error

      logical :: found

      call get_string(json, path, value, found)
      if (.not. found .or. .not. allocated(value)) then
         call error%set(ERROR_VALIDATION, "Missing required key: "//shown(path))
      end if
   end subroutine require_string

   subroutine require_label(json, path, value, error)
      !! `require_string`, for a key no calculation reads: a number does too,
      !! kept as the library writes it
      type(deck_file_t), intent(inout) :: json
      character(len=*), intent(in) :: path
      character(len=:), allocatable, intent(out) :: value
      type(error_t), intent(out) :: error

      integer :: kind
      logical :: found

      call json%info(path, found=found, var_type=kind)
      if (found .and. (kind == json_integer .or. kind == json_real)) then
         call json%get(path, value, found)
      else
         call require_string(json, path, value, error)
      end if
   end subroutine require_label

   subroutine require_int(json, path, value, error)
      !! Fetch an integer, or record a missing-key error
      type(deck_file_t), intent(inout) :: json
      character(len=*), intent(in) :: path
      integer, intent(out) :: value
      type(error_t), intent(out) :: error

      logical :: found

      call get_int(json, path, value, found)
      if (.not. found) call error%set(ERROR_VALIDATION, "Missing required key: "//shown(path))
   end subroutine require_int

   subroutine require_real(json, path, value, error)
      !! Fetch a real, or record a missing-key error
      type(deck_file_t), intent(inout) :: json
      character(len=*), intent(in) :: path
      real(dp), intent(out) :: value
      type(error_t), intent(out) :: error

      logical :: found

      call get_real(json, path, value, found)
      if (.not. found) call error%set(ERROR_VALIDATION, "Missing required key: "//shown(path))
   end subroutine require_real

   subroutine optional_string(json, path, value)
      !! Fetch a string if present, leaving `value` untouched otherwise
      type(deck_file_t), intent(inout) :: json
      character(len=*), intent(in) :: path
      character(len=:), allocatable, intent(inout) :: value

      character(len=:), allocatable :: text
      logical :: found

      call get_string(json, path, text, found)
      if (found .and. allocated(text)) value = text
   end subroutine optional_string

   subroutine optional_int(json, path, value, was_named)
      !! Fetch an integer if present, leaving `value` at its default otherwise
      type(deck_file_t), intent(inout) :: json
      character(len=*), intent(in) :: path
      integer, intent(inout) :: value
      logical, intent(out), optional :: was_named
         !! Whether the deck wrote the key at all. A default left in place is
         !! indistinguishable from a value that happens to equal it, and a
         !! reader whose two consumers have different defaults -- as MBE and
         !! EFMO do for the fragmentation level -- needs the difference.

      integer :: found_value
      logical :: found

      call get_int(json, path, found_value, found)
      if (found) value = found_value
      if (present(was_named)) was_named = found
   end subroutine optional_int

   subroutine named(json, path, was_named)
      !! Whether the deck mentioned a key at all
      !!
      !! `optional_real` leaves a default in place when a key is absent, which
      !! loses the difference between "the user did not say" and "the user asked
      !! for exactly the default". MAKEFP needs it: it converges its SCF harder
      !! than the shared default, because the multipoles and the response are
      !! taken from that density, unless a deck actually asks otherwise.
      type(deck_file_t), intent(inout) :: json
      character(len=*), intent(in) :: path
      logical, intent(out) :: was_named

      real(dp) :: ignored

      call get_real(json, path, ignored, was_named)
   end subroutine named

   subroutine read_resdim(json, config, error)
      !! `keywords.fragmentation.resdim`, refused if negative
      !!
      !! Absent leaves `fmo_resdim` at its negative "not given", which the
      !! driver resolves by method and level. A deck cannot write that itself:
      !! a negative separation means nothing, and zero already says "no
      !! approximation".
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      real(dp) :: value
      logical :: found

      call get_real(json, "keywords.fragmentation.resdim", value, found)
      if (.not. found) return
      if (value < 0.0_dp) then
         call error%set(ERROR_VALIDATION, "keywords.fragmentation.resdim must be zero "// &
                        "or positive. It is a separation in units of van der Waals "// &
                        "contact past which an FMO pair is taken as electrostatics "// &
                        "instead of solved; 0 solves every pair.")
         return
      end if
      config%fmo_resdim = value
   end subroutine read_resdim

   subroutine read_pieda_hl(json, config, error)
      !! `keywords.fragmentation.pieda_hl`: "gamess" (default) or "projected"
      !!
      !! Read whatever `pieda` says, so a deck can set it before turning PIEDA
      !! on without the value being silently dropped.
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: value
      logical :: found

      call get_string(json, "keywords.fragmentation.pieda_hl", value, found)
      if (.not. found .or. .not. allocated(value)) return
      select case (trim(value))
      case ("gamess", "projected")
         config%fmo_pieda_hl = trim(value)
      case default
         call error%set(ERROR_VALIDATION, "keywords.fragmentation.pieda_hl must be "// &
                        "'gamess' or 'projected', not '"//trim(value)//"'.")
      end select
   end subroutine read_pieda_hl

   subroutine read_pieda_dispersion(json, config, error)
      !! `keywords.fragmentation.pieda_dispersion`: "none" (default), or a
      !! known dispersion kind ("d3bj", "d4")
      !!
      !! Spelling only, checked against the same vocabulary
      !! `keywords.dft.dispersion` uses. Whether `pieda` is on and whether
      !! this build has the library the kind needs are `check_pieda_support`'s
      !! to refuse, once both keys have been read.
      type(deck_file_t), intent(inout) :: json
      type(mqc_config_t), intent(inout) :: config
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: text, lowered
      integer :: i

      call optional_string(json, "keywords.fragmentation.pieda_dispersion", text)
      if (.not. allocated(text)) return

      lowered = trim(adjustl(text))
      do i = 1, len(lowered)
         if (lowered(i:i) >= "A" .and. lowered(i:i) <= "Z") then
            lowered(i:i) = achar(iachar(lowered(i:i)) + 32)
         end if
      end do

      if (lowered == "none") then
         config%fmo_pieda_dispersion = "none"
         return
      end if
      if (.not. dispersion_kind_is_known(lowered)) then
         call error%set(ERROR_VALIDATION, "unknown keywords.fragmentation.pieda_dispersion '"// &
                        trim(text)//"'. Accepted: "//DISPERSION_KINDS//", none")
         return
      end if
      config%fmo_pieda_dispersion = lowered
   end subroutine read_pieda_dispersion

   subroutine optional_real(json, path, value)
      !! Fetch a real if present, leaving `value` at its default otherwise
      type(deck_file_t), intent(inout) :: json
      character(len=*), intent(in) :: path
      real(dp), intent(inout) :: value

      real(dp) :: found_value
      logical :: found

      call get_real(json, path, found_value, found)
      if (found) value = found_value
   end subroutine optional_real

   subroutine optional_real_seen(json, path, value, seen)
      !! `optional_real`, and whether the key was there
      type(deck_file_t), intent(inout) :: json
      character(len=*), intent(in) :: path
      real(dp), intent(inout) :: value
      logical, intent(out) :: seen

      real(dp) :: found_value

      call get_real(json, path, found_value, seen)
      if (seen) value = found_value
   end subroutine optional_real_seen

   subroutine optional_real_or_absent(json, path, value)
      !! Fetch a real if present, leaving `value` unallocated otherwise
      type(deck_file_t), intent(inout) :: json
      character(len=*), intent(in) :: path
      real(dp), allocatable, intent(out) :: value

      real(dp) :: found_value
      logical :: found

      call get_real(json, path, found_value, found)
      if (found) value = found_value
   end subroutine optional_real_or_absent

   subroutine optional_int_or_absent(json, path, value)
      !! Fetch an integer if present, leaving `value` unallocated otherwise
      type(deck_file_t), intent(inout) :: json
      character(len=*), intent(in) :: path
      integer, allocatable, intent(out) :: value

      integer :: found_value
      logical :: found

      call get_int(json, path, found_value, found)
      if (found) value = found_value
   end subroutine optional_int_or_absent

   subroutine resolve_gpu_request(config, backend_named, error)
      !! Settle `system.gpu` against `backend`, then refuse a request nothing can honour
      !!
      !! Four things happen here, all of them before a calculation is set up
      !! rather than once per fragment inside one:
      !!
      !!   * `system.gpu` resolves into `backend`, so everything downstream reads
      !!     one field however the deck spelled the question. Naming both and
      !!     disagreeing -- `"gpu": true` beside `"backend": "cpu"` -- is refused
      !!     rather than resolved by precedence.
      !!   * asking for cuEST on a build without it is refused. This is asked of
      !!     the bridge that linked, not of a preprocessor symbol, so the answer
      !!     describes the binary.
      !!   * asking for cuEST for a method it has no implementation of is refused.
      !!     Substituting the CPU silently would report a provenance and a set of
      !!     timings that were not true.
      !!   * asking for terco on a build without it is refused.
      type(mqc_config_t), intent(inout) :: config
      logical, intent(in) :: backend_named  !! Whether the deck had a root `backend` key
      type(error_t), intent(out) :: error

      integer :: backend_kind

      if (config%gpu_set) then
         if (backend_named) then
            call parse_backend_name(config%backend, backend_kind, error)
            if (error%has_error()) return
            if ((backend_kind == BACKEND_CUEST .or. &
                 backend_kind == BACKEND_TERCO) .neqv. config%gpu) then
               call error%set(ERROR_VALIDATION, "system.gpu and backend disagree: "// &
                              "system.gpu is "//trim(merge("true ", "false", config%gpu))// &
                              " but backend is '"//trim(config%backend)// &
                              "'. Name one of them, not both.")
               return
            end if
         end if
         ! Only when the deck did NOT name a backend. Overwriting a named one
         ! here would take `"gpu": true` beside `"backend": "terco"` and run
         ! cuEST, reporting a backend the deck never asked for.
         if (.not. backend_named) then
            if (config%gpu) then
               config%backend = "cuest"
            else
               config%backend = "libcint"
            end if
         end if
      end if

      call parse_backend_name(config%backend, backend_kind, error)
      if (error%has_error()) return

      if (backend_kind == BACKEND_TERCO) then
         if (.not. terco_backend_available()) then
            call error%set(ERROR_VALIDATION, "backend 'terco' was asked for, but this "// &
                           "build has no terco backend. Rebuild with CMake and "// &
                           "-DMQC_ENABLE_TERCO=ON -DTERCO_ROOT=<terco checkout>, or "// &
                           "drop the request to run on the CPU.")
         end if
         return
      end if

      if (backend_kind /= BACKEND_CUEST) return

      if (.not. cuest_backend_available()) then
         call error%set(ERROR_VALIDATION, gpu_asked_by(config)//" but this build has "// &
                        "no cuEST backend. Rebuild with CMake and "// &
                        "-DMQC_ENABLE_CUEST=ON -DCUEST_ROOT=<cuest archive>, or drop "// &
                        "the request to run on the CPU.")
         return
      end if

      if (.not. method_runs_on_cuest(config%method)) then
         call error%set(ERROR_VALIDATION, gpu_asked_by(config)//" but '"// &
                        trim(method_type_to_string(config%method))//"' has no cuEST "// &
                        "implementation; only Hartree-Fock and DFT are offloaded. "// &
                        "Run it on the CPU, or pick a method the GPU has.")
         return
      end if
   end subroutine resolve_gpu_request

   pure function gpu_asked_by(config) result(text)
      !! Which key asked for the GPU, so the refusal names what the deck wrote
      type(mqc_config_t), intent(in) :: config
      character(len=:), allocatable :: text

      if (config%gpu_set) then
         text = "system.gpu is true"
      else
         text = "backend '"//trim(config%backend)//"' was asked for"
      end if
   end function gpu_asked_by

   subroutine optional_logical_seen(json, path, value, seen)
      !! Fetch a boolean, and say whether the deck named it
      !!
      !! Needed wherever a default comes from somewhere other than the field's
      !! initialiser -- the method name, say -- because "absent" and "false" have
      !! to be told apart before the name can be allowed to lose to a keyword.
      type(deck_file_t), intent(inout) :: json
      character(len=*), intent(in) :: path
      logical, intent(inout) :: value
      logical, intent(out) :: seen

      logical :: found_value

      call get_logical(json, path, found_value, seen)
      if (seen) value = found_value
   end subroutine optional_logical_seen

   subroutine optional_logical(json, path, value)
      !! Fetch a boolean if present, leaving `value` at its default otherwise
      type(deck_file_t), intent(inout) :: json
      character(len=*), intent(in) :: path
      logical, intent(inout) :: value

      logical :: found_value
      logical :: found

      call get_logical(json, path, found_value, found)
      if (found) value = found_value
   end subroutine optional_logical

   ! ==========================================================================
   !  Small string utilities
   ! ==========================================================================

   pure function int_to_key(value) result(key)
      !! An integer as the string json-fortran's paths and keys want
      integer, intent(in) :: value
      character(len=:), allocatable :: key
      character(len=16) :: buffer

      write (buffer, "(I0)") value
      key = trim(buffer)
   end function int_to_key

   pure function directory_of(path) result(directory)
      !! The directory part of a path, or "." when there is none
      character(len=*), intent(in) :: path
      character(len=:), allocatable :: directory

      integer :: slash

      slash = index(path, "/", back=.true.)
      if (slash > 0) then
         directory = path(1:slash - 1)
      else
         directory = "."
      end if
   end function directory_of

   pure function join_path(directory, relative) result(joined)
      !! Join a directory and a relative path
      !!
      !! An absolute `relative` wins, so a deck can point at a geometry
      !! somewhere else entirely.
      character(len=*), intent(in) :: directory, relative
      character(len=:), allocatable :: joined

      if (len_trim(relative) > 0) then
         if (relative(1:1) == "/") then
            joined = trim(relative)
            return
         end if
      end if
      joined = trim(directory)//"/"//trim(relative)
   end function join_path

end module mqc_json_config_reader
