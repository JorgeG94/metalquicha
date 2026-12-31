module test_mqc_json_reader
   !! Behavioural tests for the JSON input reader.
   !!
   !! Ported from the `.mqc` parser's suite when that format was retired: the
   !! assertions are the same requirements, restated against the format that
   !! replaced it. They are what the reader is actually *for*, as distinct from
   !! `test_mqc_json_config`, which checks it against real decks.
   !!
   !! Each test writes a scratch deck and reads it back. The deck is assembled
   !! by `write_deck` from a handful of optional blocks, so a test says what it
   !! varies and nothing else -- the `.mqc` originals repeated forty lines of
   !! file-writing per case, which buried the one line that mattered.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use mqc_json_config_reader, only: read_json_config_file
   use mqc_config_types, only: mqc_config_t
   use mqc_config_adapter, only: config_to_driver, driver_config_t
   use mqc_cube_config, only: CUBE_NONE, CUBE_OCCUPIED, CUBE_ALL, CUBE_LISTED
   use mqc_method_types, only: METHOD_TYPE_GFN1, METHOD_TYPE_GFN2, METHOD_TYPE_HF, &
                               METHOD_TYPE_DFT, METHOD_TYPE_MP2, METHOD_TYPE_CCSD_T, &
                               METHOD_TYPE_MCSCF
   use mqc_calc_types, only: CALC_TYPE_ENERGY, CALC_TYPE_GRADIENT, CALC_TYPE_HESSIAN, &
                             CALC_TYPE_INTERACTION_ENERGY, CALC_TYPE_COMPOSITE
   use mqc_calculation_defaults, only: DEFAULT_DISPLACEMENT, DEFAULT_TEMPERATURE, &
                                       RAMAN_METHOD_ANALYTIC, RAMAN_METHOD_DISPLACEMENTS, &
                                       RAMAN_METHOD_FIELD, &
                                       COUPLING_FC, COUPLING_SD, COUPLING_PSO, COUPLING_DSO, &
                                       DEFAULT_COSX_GRID, DEFAULT_GDM_START, &
                                       DEFAULT_GDM_MAX_ROTATION, &
                                       HESSIAN_METHOD_ANALYTIC, HESSIAN_METHOD_SEMI_NUMERICAL, &
                                       HESSIAN_METHOD_NUMERICAL, &
                                       DEFAULT_FRAG_LEVEL, &
                                       DEFAULT_PRESSURE, DEFAULT_RESPONSE_TOL, &
                                       DEFAULT_RESPONSE_MAX_ITER, DEFAULT_SCF_CONV, &
                                       DEFAULT_STABILITY_TOL, &
                                       DEFAULT_STABILITY_MAX_ITER, &
                                       DEFAULT_SOSCF_START, &
                                       DEFAULT_SCF_DENSITY_CONV, DEFAULT_VDW_SCALE, &
                                       DEFAULT_DYNAMIC_TOL, DEFAULT_DYNAMIC_MAXITER, &
                                       EFP_RESPONSE_AUTO, EFP_RESPONSE_DENSE, &
                                       EFP_RESPONSE_MATRIX_FREE, &
                                       DEFAULT_EXCITED_TOL, DEFAULT_EXCITED_MAX_ITER, &
                                       DEFAULT_RESPONSE_BATCH
   use mqc_error, only: error_t
   use mqc_cuest_iface, only: parse_backend_name, BACKEND_AUTO, BACKEND_CUEST, &
                              BACKEND_CZT, method_runs_on_cuest
   use mqc_cuest_bridge, only: cuest_backend_available
   use mqc_dispersion, only: dispersion_available
   use mqc_dispersion_d4, only: dispersion_d4_available
   use pic_types, only: dp
   implicit none
   private
   public :: collect_mqc_json_reader_tests
   public :: remove_deck  !! Tidy the scratch file away

   character(len=*), parameter :: DECK = "test_json_reader_scratch.json"

contains

   subroutine collect_mqc_json_reader_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("minimal_deck", test_minimal), &
                  new_unittest("scf_eri_path_is_read_and_a_misspelling_refused", &
                               test_scf_eri_path), &
                  new_unittest("fragments", test_fragments), &
                  new_unittest("connectivity_marks_broken_bonds", test_connectivity), &
                  new_unittest("no_fragments", test_no_fragments), &
                  new_unittest("xtb_method_spelling", test_method_xtb), &
                  new_unittest("logger_level", test_log_level), &
                  new_unittest("memory_budget", test_memory_gb), &
                  new_unittest("memory_budget_is_shared_among_ranks", test_memory_sharers), &
                  new_unittest("efp_dispersion_blocks", test_efp_dispersion), &
                  new_unittest("hessian_settings", test_hessian), &
                  new_unittest("hessian_method_spellings", test_hessian_method), &
                  new_unittest("allow_crap_scf", test_allow_crap_scf), &
                  new_unittest("scf_tolerances_record_being_named", test_scf_tolerances), &
                  new_unittest("efp_keywords", test_efp_keywords), &
                  new_unittest("neo_keywords", test_neo_keywords), &
                  new_unittest("hessian_defaults", test_hessian_defaults), &
                  new_unittest("aimd_settings", test_aimd), &
                  new_unittest("fragmentation_settings", test_fragmentation), &
                  new_unittest("fragmentation_level_records_being_named", &
                               test_frag_level_named), &
                  new_unittest("interaction_energy_driver_and_reference", &
                               test_interaction_energy_keyword), &
                  new_unittest("bond_breaking_defaults", test_bond_breaking_defaults), &
                  new_unittest("detached_atoms_read_as_given", test_detached_atoms), &
                  new_unittest("afo_localization_is_read_and_a_misspelling_refused", &
                               test_afo_localization), &
                  new_unittest("fmo_scf_keywords", test_fmo_scf_keywords), &
                  new_unittest("df_without_aux_fails", test_df_without_aux), &
                  new_unittest("fragmentation_cutoffs", test_cutoffs), &
                  new_unittest("efmo_keywords", test_efmo_keywords), &
                  new_unittest("efmo_rcut_must_be_positive", test_efmo_rcut_refused), &
                  new_unittest("fmo_resdim_is_read_and_left_unset_by_silence", &
                               test_fmo_resdim), &
                  new_unittest("fmo_pieda_and_pieda_hl", test_fmo_pieda), &
                  new_unittest("cutoffs_must_decrease", test_cutoffs_monotonic), &
                  new_unittest("global_groups", test_global_groups), &
                  new_unittest("nodes_per_group", test_nodes_per_group), &
                  new_unittest("xtb_solvation", test_solvation), &
                  new_unittest("inline_symbols_and_geometry", test_inline_geometry), &
                  new_unittest("error_missing_schema", test_missing_schema), &
                  new_unittest("error_missing_molecules", test_missing_molecules), &
                  new_unittest("cc_keywords", test_cc_keywords), &
                  new_unittest("excited_states_keywords", test_excited_states), &
                  new_unittest("excited_states_only_where_they_are_read", &
                               test_excited_states_run_gate), &
                  new_unittest("cc_spin_adapted_keyword", test_cc_spin_adapted), &
                  new_unittest("mcscf_keywords", test_mcscf_keywords), &
                  new_unittest("mcscf_pt2", test_mcscf_pt2), &
                  new_unittest("f12_method_and_keywords", test_f12), &
                  new_unittest("mcscf_state_averaging", test_mcscf_state_averaging), &
                  new_unittest("mcscf_gradient_roots", test_mcscf_gradient_roots), &
                  new_unittest("mcscf_nac_pairs", test_mcscf_nac_pairs), &
                  new_unittest("casci_spelling_fixes_the_orbitals", test_casci_spelling), &
                  new_unittest("backend_keyword", test_backend_keyword), &
                  new_unittest("system_gpu_keyword", test_gpu_keyword), &
                  new_unittest("system_gpu_conflicts_with_backend", test_gpu_conflict), &
                  new_unittest("cuest_method_allow_list", test_cuest_methods), &
                  new_unittest("pcm_keywords", test_pcm_keywords), &
                  new_unittest("pcm_correlation_scheme", test_pcm_correlation), &
                  new_unittest("local_correlation_settings", test_local_correlation), &
                  new_unittest("local_correlation_refusals", test_local_refusals), &
                  new_unittest("correlation_aux_basis", test_correlation_basis), &
                  new_unittest("spin_scaling_by_keyword", test_spin_scaling), &
                  new_unittest("natural_orbitals_property", test_natural_orbitals), &
                  new_unittest("intrinsic_orbitals_property", test_intrinsic_orbitals), &
                  new_unittest("terco_keeps_pcm", test_terco_keeps_pcm), &
                  new_unittest("dft_keywords", test_dft_keywords), &
                  new_unittest("dft_dispersion", test_dft_dispersion), &
                  new_unittest("fragment_potentials", test_fragment_potentials), &
                  new_unittest("uniform_system_broadcast", test_uniform_system), &
                  new_unittest("uniform_system_is_checked", test_uniform_rejected), &
                  new_unittest("bonding_analysis_property", test_bonding_analysis), &
                  new_unittest("bonding_analysis_cube", test_bonding_cube), &
                  new_unittest("bonding_analysis_molden", test_bonding_molden), &
                  new_unittest("charges_property", test_charges_property), &
                  new_unittest("bond_orders_property", test_bond_orders_property), &
                  new_unittest("property_requests_must_be_objects", test_property_objects), &
                  new_unittest("property_names_are_lowered_and_checked", test_property_names), &
                  new_unittest("avas_orbital_labels", test_avas_keywords), &
                  new_unittest("ormas_partition", test_ormas_keywords), &
                  new_unittest("lone_pair_partition", test_lone_pair_partition), &
                  new_unittest("full_valence_space", test_full_valence), &
                  new_unittest("mcscf_frozen_core", test_mcscf_frozen_core), &
                  new_unittest("mcscf_checkpoint", test_mcscf_checkpoint), &
                  new_unittest("frozen_core_count", test_frozen_core_count), &
                  new_unittest("wrong_types_are_refused", test_wrong_types), &
                  new_unittest("wrong_entries_are_refused", test_wrong_entries), &
                  new_unittest("a_whole_real_is_an_integer", test_whole_reals), &
                  new_unittest("a_block_is_an_object", test_blocks), &
                  new_unittest("schema_strings_are_strings", test_schema_strings), &
                  new_unittest("optimization_hess_end", test_hess_end), &
                  new_unittest("optimization_target", test_opt_target), &
                  new_unittest("conical_intersection_keys", test_conical_keys), &
                  new_unittest("scf_diis_controls", test_diis_keywords), &
                  new_unittest("scf_stability_controls", test_stability_keywords), &
                  new_unittest("scf_gdm_controls", test_gdm_keywords), &
                  new_unittest("scf_second_order_controls", test_second_order_keywords), &
                  new_unittest("scf_exchange_cosx", test_scf_exchange), &
                  new_unittest("incremental_fock keyword", test_incremental_fock_keyword), &
                  new_unittest("fukui_population_defaults_to_hirshfeld", &
                               test_fukui_population_default), &
                  new_unittest("fukui_scf_inherits_keywords_scf", test_fukui_scf_inherit), &
                  new_unittest("fukui_scf_overrides_per_key", test_fukui_scf_override), &
                  new_unittest("fukui_scf_inherit_false_drops_the_seed", test_fukui_scf_no_inherit), &
                  new_unittest("fukui_scf_inherits_the_current_guess_spelling", &
                               test_fukui_scf_guess_spelling), &
                  new_unittest("model_relativistic_is_read_and_refused_by_name", &
                               test_relativistic), &
                  new_unittest("scf_maxiter_named_flag", test_maxiter_named), &
                  new_unittest("scf_convergence_metric", test_convergence_metric), &
                  new_unittest("restricted_open_keyword", test_restricted_open), &
                  new_unittest("nmr_property_request", test_nmr_request), &
                  new_unittest("raman_property_request", test_raman_request), &
                  new_unittest("composite_defaults", test_composite_defaults), &
                  new_unittest("composite_block", test_composite_block), &
                  new_unittest("composite_refusals", test_composite_refusals), &
                  new_unittest("error_malformed_json", test_malformed) &
                  ]
   end subroutine collect_mqc_json_reader_tests

   ! ==========================================================================
   !  Deck construction
   ! ==========================================================================

   subroutine write_deck(model, driver, keywords, system, molecule, root)
      !! Write a scratch deck, omitting any block given as an empty string
      !!
      !! Every argument is a JSON fragment without its trailing comma; the
      !! commas are placed here so a caller never has to think about them.
      character(len=*), intent(in) :: model     !! Body of "model"
      character(len=*), intent(in) :: driver    !! Value of "driver"
      character(len=*), intent(in) :: keywords  !! Body of "keywords", or ""
      character(len=*), intent(in) :: system    !! Body of "system", or ""
      character(len=*), intent(in) :: molecule  !! Body of molecules[0]
      character(len=*), intent(in), optional :: root
         !! Extra root-level keys, for the few that live there rather than in a
         !! block -- `backend` is the one this exists for.

      integer :: unit

      open (newunit=unit, file=DECK, status="replace", action="write")
      write (unit, "(A)") "{"
      write (unit, "(A)") '  "schema": {"name": "mqc-frag", "version": "1.0"},'
      if (present(root)) then
         if (len_trim(root) > 0) write (unit, "(A)") "  "//root//","
      end if
      write (unit, "(A)") '  "model": {'//model//'},'
      write (unit, "(A)") '  "driver": "'//driver//'",'
      if (len_trim(keywords) > 0) write (unit, "(A)") '  "keywords": {'//keywords//'},'
      if (len_trim(system) > 0) write (unit, "(A)") '  "system": {'//system//'},'
      write (unit, "(A)") '  "molecules": [{'//molecule//'}]'
      write (unit, "(A)") "}"
      close (unit)
   end subroutine write_deck

   pure function two_atoms() result(text)
      !! A two-atom hydrogen molecule given inline
      character(len=:), allocatable :: text
      text = '"symbols": ["H", "H"], "geometry": [0.0, 0.0, 0.0, 0.7, 0.0, 0.0], '// &
             '"molecular_charge": 0, "molecular_multiplicity": 1'
   end function two_atoms

   subroutine refuse(error, says)
      !! Read the scratch deck, which has to be refused in these words
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: says

      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "accepted, where it should say: "//says)
      if (allocated(error)) return
      call check(error, index(parse_error%get_message(), says) > 0, &
                 "wanted: "//says//" and got: "//parse_error%get_message())
   end subroutine refuse

   subroutine test_wrong_entries(error)
      !! An entry of a list is held to its type as a value by itself is
      !!
      !! `true` as a coordinate was read as one, which moved an atom an Angstrom,
      !! and 1.9 as an atom index as 1.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error
      integer :: k

      character(len=*), parameter :: FOUR = '"symbols": ["H", "H", "H", "H"], '// &
                                     '"molecular_charge": 0, "molecular_multiplicity": 1, '
      character(len=*), parameter :: PLACED = FOUR// &
                                     '"geometry": [0, 0, 0, 0, 0, 0.74, 3, 0, 0, 3, 0, 0.74], '
      character(len=*), parameter :: PAIRS = '"fragments": [[0, 1], [2, 3]], '
      character(len=*), parameter :: AN_INTEGER = " must be an integer, and the deck gives it "

      character(len=240), parameter :: MOLECULES(17) = [character(len=240) :: &
                                                      FOUR//'"geometry": [true, 0, 0, 0, 0, 0.74, 3, 0, 0, 3, 0, 0.74]', &
                                                     FOUR//'"geometry": [0, 0, 0, 0, 0, "0.74 A", 3, 0, 0, 3, 0, 0.74]', &
                                                      FOUR//'"geometry": [null, 0, 0, 0, 0, 0.74, 3, 0, 0, 3, 0, 0.74]', &
                                                        FOUR//'"geometry": "0 0 0"', &
                                                        PLACED//'"cell": [10, "10", 10]', &
                                                        PLACED//'"cell": null', &
                                                        PLACED//'"fragments": [[0.9, 1.9], [2, 3]]', &
                                                        PLACED//'"fragments": [["0", 1], [2, 3]]', &
                                                        PLACED//'"fragments": [0, 1, 2, 3]', &
                                                        PLACED//'"fragments": null', &
                                                        PLACED//PAIRS//'"fragment_charges": [0, 0.5]', &
                                                        PLACED//PAIRS//'"fragment_charges": null', &
                                                        PLACED//PAIRS//'"fragment_multiplicities": 1', &
                                                        PLACED//'"connectivity": [[0, 1.5, 1]]', &
                                                        PLACED//'"connectivity": [[0, 1, 1], ["2", 3, 1]]', &
                                                        PLACED//'"connectivity": null', &
                                                        PLACED//PAIRS//'"fragment_potentials": ["water.efp", null]']
      character(len=96), parameter :: SAID(17) = [character(len=96) :: &
                                       "molecules[0].geometry[0] must be a number, and the deck gives it true or false", &
                                            "molecules[0].geometry[5] must be a number, and the deck gives it a string", &
                                                "molecules[0].geometry[0] must be a number, and the deck gives it null", &
                                      "molecules[0].geometry must be a list of numbers, and the deck gives it a string", &
                                                "molecules[0].cell[1] must be a number, and the deck gives it a string", &
                                              "molecules[0].cell must be a list of numbers, and the deck gives it null", &
                                                  "molecules[0].fragments[0][0]"//AN_INTEGER//"a number", &
                                                  "molecules[0].fragments[0][0]"//AN_INTEGER//"a string", &
                                           "molecules[0].fragments[0] must be a list, and the deck gives it an integer", &
                                           "molecules[0].fragments must be a list of lists, and the deck gives it null", &
                                                  "molecules[0].fragment_charges[1]"//AN_INTEGER//"a number", &
                                                  "molecules[0].fragment_charges must be a list of integers", &
                                                  "molecules[0].fragment_multiplicities must be a list of integers", &
                                                  "molecules[0].connectivity[0][1]"//AN_INTEGER//"a number", &
                                                  "molecules[0].connectivity[1][0]"//AN_INTEGER//"a string", &
                                                  "molecules[0].connectivity must be a list of lists", &
                                                  "molecules[0].fragment_potentials[1] must be a string"]

      character(len=112), parameter :: KEYWORDS(15) = [character(len=112) :: &
                        '"mcscf": {"ormas": {"subspaces": [1, 2.7], "min_electrons": [1, 2], "max_electrons": [2, 3]}}', &
                       '"mcscf": {"ormas": {"subspaces": [1, 2], "min_electrons": [null, 2], "max_electrons": [2, 3]}}', &
                       '"mcscf": {"ormas": {"subspaces": [1, 2], "min_electrons": [1, 2], "max_electrons": [2, true]}}', &
                             '"mcscf": {"full_valence": true, "ormas": {"lone_pair_holes": 1, "lone_pairs": [1.5, 1]}}', &
                                                       '"mcscf": {"avas": {"orbitals": ["H 1s", 1]}}', &
                                                       '"mcscf": {"n_states": 2, "weights": ["0.5", 0.5]}', &
                                                       '"mcscf": {"n_states": 2, "gradient_roots": [1.5]}', &
                                                       '"mcscf": {"n_states": 2, "nac_pairs": [[1, 2.5]]}', &
                                                       '"fragmentation": {"method": "MBE", "detached_atoms": [0.5]}', &
                                                       '"fragmentation": {"method": "MBE", "detached_atoms": 1}', &
                                                       '"optimization": {"frozen_atoms": [0, 1.5]}', &
                                               '"optimization": {"constraints": [{"type": "bond", "atoms": [0, "1"]}]}', &
                                                       '"optimization": {"constraints": ["bond"]}', &
                                                       '"neo": {"quantum_nuclei": [0, "H"]}', &
                                                       '"neo": {"quantum_nuclei": ["H", 1]}']
      character(len=72), parameter :: NAMED(15) = [character(len=72) :: &
                                                   "keywords.mcscf.ormas.subspaces[1] must be an integer", &
                                                   "keywords.mcscf.ormas.min_electrons[0] must be an integer", &
                                                   "keywords.mcscf.ormas.max_electrons[1] must be an integer", &
                                                   "keywords.mcscf.ormas.lone_pairs[0] must be an integer", &
                                                   "keywords.mcscf.avas.orbitals[1] must be a string", &
                                                   "keywords.mcscf.weights[0] must be a number", &
                                                   "keywords.mcscf.gradient_roots[0] must be an integer", &
                                                   "keywords.mcscf.nac_pairs[0][1] must be an integer", &
                                                   "keywords.fragmentation.detached_atoms[0] must be an integer", &
                                                   "keywords.fragmentation.detached_atoms must be a list of integers", &
                                                   "keywords.optimization.frozen_atoms[1] must be an integer", &
                                                   "keywords.optimization.constraints[0].atoms[1] must be an integer", &
                                                   "keywords.optimization.constraints[0] must be an object", &
                                                   "keywords.neo.quantum_nuclei[1] must be an integer", &
                                                   "keywords.neo.quantum_nuclei[1] must be a string"]

      do k = 1, size(MOLECULES)
         call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", trim(MOLECULES(k)))
         call refuse(error, trim(SAID(k)))
         if (allocated(error)) return
      end do
      do k = 1, size(KEYWORDS)
         call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", trim(KEYWORDS(k)), &
                         "", two_atoms())
         call refuse(error, trim(NAMED(k)))
         if (allocated(error)) return
      end do
      ! A message made where the value is read counts the same way.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      '"symbols": ["H"], "geometry": [0, 0, 0], "molecular_charge": 0.5, '// &
                      '"molecular_multiplicity": 2')
      call refuse(error, "molecules[0].molecular_charge must be an integer")
      if (allocated(error)) return

      ! What stood for an entry before still does.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      PLACED//'"fragments": [[0.0, 1.0], [2, 3]], "fragment_charges": [0.0, 0], '// &
                      '"connectivity": [[0, 1.0, 1]]')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, all(config%fragments(1)%indices == [0, 1]) .and. &
                 config%bonds(1)%atom_j == 1 .and. close_enough(config%geometry%coords(1, 3), 3.0_dp), &
                 "1.0 is an index and 3 is a coordinate")
   end subroutine test_wrong_entries

   subroutine test_whole_reals(error)
      !! 2.0 is 2 in every list of integers there is, and 1.5 in none
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      character(len=*), parameter :: HF = '"method": "hf", "basis": "sto-3g"'

      call write_deck(HF, "Energy", '"optimization": {"states": [1, 2.0]}, '// &
                      '"neo": {"quantum_nuclei": [0.0]}', "", two_atoms(), &
                      root='"properties": {"bonding_analysis": {"type": "gms_quao", '// &
                      '"adaptation_split": true, "atom_charges": [1.0, -1], '// &
                      '"cube": {"orbitals": [1.0]}}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, all(config%opt_conical_states == [1, 2]) .and. &
                 all(config%neo_quantum_indices == [1]) .and. &
                 all(config%bonding_atom_charges == [1, -1]) .and. &
                 all(config%bonding_cube%indices == [1]), "a whole real was misread")
      if (allocated(error)) return

      call write_deck(HF, "Energy", '"optimization": {"states": [1, 1.5]}', "", two_atoms())
      call refuse(error, "keywords.optimization.states[1] must be an integer")
      if (allocated(error)) return
      call write_deck(HF, "Energy", '"neo": {"quantum_nuclei": [0.5]}', "", two_atoms())
      call refuse(error, "keywords.neo.quantum_nuclei[0] must be an integer")
      if (allocated(error)) return
      call write_deck(HF, "Energy", '"neo": {"quantum_nuclei": "H"}', "", two_atoms())
      call refuse(error, "quantum_nuclei must be a list of 0-based atom indices or of element symbols")
      if (allocated(error)) return
      call write_deck(HF, "Energy", "", "", two_atoms(), &
                      root='"properties": {"bonding_analysis": {"type": "gms_quao", '// &
                      '"cube": {"orbitals": [1.5]}}}')
      call refuse(error, "properties.bonding_analysis.cube.orbitals[0] must be an integer")
   end subroutine test_whole_reals

   subroutine test_blocks(error)
      !! A block that is not an object has no keys to be wrong, and set nothing
      type(error_type), allocatable, intent(out) :: error
      integer :: k

      character(len=48), parameter :: VALUES(4) = [character(len=48) :: '"tight"', "5", "null", "[]"]
      character(len=24), parameter :: TYPES(4) = [character(len=24) :: "a string", "an integer", &
                                                                                                         "null", "a list"]
      character(len=24), parameter :: NESTED(13) = [character(len=24) :: &
                                                    "scf", "correlation", "cc", "dft", "mcscf", &
                                                    "pcm", "efp", "efmo", "guess", "hessian", "xtb", &
                                                    "optimization", "fragmentation"]
      character(len=48), parameter :: DEEPER(5) = [character(len=48) :: &
                                                   '"mcscf": {"avas": 5}', &
                                                   '"mcscf": {"ormas": 5}', &
                                                   '"correlation": {"local": 5}', &
                                                   '"fragmentation": {"method": "MBE", "cutoffs": 5}', &
                                                   '"aimd": 5']
      character(len=32), parameter :: PATHS(5) = [character(len=32) :: &
                                                  "keywords.mcscf.avas", "keywords.mcscf.ormas", &
                                                  "keywords.correlation.local", &
                                                  "keywords.fragmentation.cutoffs", "keywords.aimd"]

      do k = 1, size(VALUES)
         call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                         '"scf": '//trim(VALUES(k)), "", two_atoms())
         call refuse(error, "keywords.scf must be an object, and the deck gives it "//trim(TYPES(k)))
         if (allocated(error)) return
         call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", two_atoms(), &
                         root='"keywords": '//trim(VALUES(k)))
         call refuse(error, "keywords must be an object, and the deck gives it "//trim(TYPES(k)))
         if (allocated(error)) return
         call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", two_atoms(), &
                         root='"system": '//trim(VALUES(k)))
         call refuse(error, "system must be an object, and the deck gives it "//trim(TYPES(k)))
         if (allocated(error)) return
      end do
      do k = 1, size(NESTED)
         call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                         '"'//trim(NESTED(k))//'": null', "", two_atoms())
         call refuse(error, "keywords."//trim(NESTED(k))//" must be an object")
         if (allocated(error)) return
      end do
      do k = 1, size(DEEPER)
         call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", trim(DEEPER(k)), "", &
                         two_atoms())
         call refuse(error, trim(PATHS(k))//" must be an object")
         if (allocated(error)) return
      end do
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", '"logger": "debug"', &
                      two_atoms())
      call refuse(error, "system.logger must be an object")
   end subroutine test_blocks

   subroutine test_schema_strings(error)
      !! `schema.name` and `schema.version` are strings, or numbers: they decide
      !! nothing, and 1.0 is what many a deck says
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error
      integer :: unit, k

      character(len=48), parameter :: TAKEN(3) = [character(len=48) :: &
                                                  '{"name": "x", "version": 1.0}', &
                                                  '{"name": "x", "version": 1}', &
                                                  '{"name": 5, "version": "1.0"}']
      character(len=48), parameter :: BLOCKS(6) = [character(len=48) :: &
                                                   '{"name": "x", "version": true}', &
                                                   '{"name": "x", "version": [1]}', &
                                                   '{"name": {}, "version": "1.0"}', &
                                                   '{"name": false, "version": "1.0"}', &
                                                   '{"name": "x", "version": null}', "5"]
      character(len=48), parameter :: SAID(6) = [character(len=48) :: &
                                                 "schema.version must be a string", &
                                                 "schema.version must be a string", &
                                                 "schema.name must be a string", &
                                                 "schema.name must be a string", &
                                                 "schema.version must be a string", &
                                                 "schema must be an object"]

      do k = 1, size(TAKEN)
         open (newunit=unit, file=DECK, status="replace", action="write")
         write (unit, "(A)") '{"schema": '//trim(TAKEN(k))//','
         write (unit, "(A)") '"model": {"method": "hf", "basis": "sto-3g"}, "driver": "Energy",'
         write (unit, "(A)") '"molecules": [{'//two_atoms()//'}]}'
         close (unit)
         call read_deck(config, parse_error)
         call check(error,.not. parse_error%has_error(), trim(TAKEN(k))//": "// &
                    parse_error%get_message())
         if (allocated(error)) return
      end do
      do k = 1, size(BLOCKS)
         open (newunit=unit, file=DECK, status="replace", action="write")
         write (unit, "(A)") '{"schema": '//trim(BLOCKS(k))//','
         write (unit, "(A)") '"model": {"method": "hf", "basis": "sto-3g"}, "driver": "Energy",'
         write (unit, "(A)") '"molecules": [{'//two_atoms()//'}]}'
         close (unit)
         call refuse(error, trim(SAID(k)))
         if (allocated(error)) return
      end do
      open (newunit=unit, file=DECK, status="replace", action="write")
      write (unit, "(A)") '{"schema": {"name": "x", "version": "1.0"},'
      write (unit, "(A)") '"model": {"method": "hf", "basis": "sto-3g"}, "driver": "Energy",'
      write (unit, "(A)") '"molecules": {'//two_atoms()//'}}'
      close (unit)
      call refuse(error, "molecules must be a list of objects, and the deck gives it an object")
   end subroutine test_schema_strings

   subroutine test_scf_eri_path(error)
      !! `keywords.scf.eri_path`: absent leaves it unset, a spelling is kept
      !! lowercase, and anything else is refused at read time
      type(error_type), allocatable, intent(out) :: error

      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "hf", "basis": "6-31g"', "Energy", "", "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. allocated(config%scf_eri_path), &
                 "a deck that says nothing must leave eri_path to the backend")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "6-31g"', "Energy", &
                      '"scf": {"eri_path": "RotAxis"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, allocated(config%scf_eri_path), "scf.eri_path was not read")
      if (allocated(error)) return
      call check(error, config%scf_eri_path == "rotaxis", &
                 "scf.eri_path must be stored lowercase, got '"//config%scf_eri_path//"'")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "6-31g"', "Energy", &
                      '"scf": {"eri_path": "HGP"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%scf_eri_path == "hgp", &
                 "scf.eri_path must accept hgp, got '"//config%scf_eri_path//"'")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "6-31g"', "Energy", &
                      '"scf": {"eri_path": "hybrid"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%scf_eri_path == "hybrid", &
                 "scf.eri_path must accept hybrid, got '"//config%scf_eri_path//"'")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "6-31g"', "Energy", &
                      '"scf": {"eri_path": "rotated"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a misspelled eri_path must be refused when the deck is read")
      if (allocated(error)) return
      call check(error, index(parse_error%get_message(), "eri_path") > 0, &
                 "the refusal must name the key")
   end subroutine test_scf_eri_path

   subroutine read_deck(config, parse_error)
      !! Read the scratch deck back
      type(mqc_config_t), intent(out) :: config
      type(error_t), intent(out) :: parse_error

      call read_json_config_file(DECK, config, parse_error)
   end subroutine read_deck

   ! ==========================================================================
   !  Tests
   ! ==========================================================================

   subroutine test_minimal(error)
      !! The smallest deck the reader accepts, and every field it implies
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "XTB-GFN2"', "Energy", "", "", two_atoms())
      call read_deck(config, parse_error)

      call check(error,.not. parse_error%has_error(), &
                 "minimal deck should parse: "//parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%schema_name, "mqc-frag")
      if (allocated(error)) return
      call check(error, config%schema_version, "1.0")
      if (allocated(error)) return
      call check(error, config%index_base, 0, "index_base defaults to 0")
      if (allocated(error)) return
      call check(error, config%units, "angstrom", "units default to angstrom")
      if (allocated(error)) return
      call check(error, config%method, METHOD_TYPE_GFN2)
      if (allocated(error)) return
      call check(error, config%calc_type, CALC_TYPE_ENERGY)
      if (allocated(error)) return
      call check(error, config%charge, 0)
      if (allocated(error)) return
      call check(error, config%multiplicity, 1)
      if (allocated(error)) return
      call check(error, config%nmol, 0, "one molecule uses single-molecule mode")
      if (allocated(error)) return
      call check(error, config%geometry%natoms, 2)
      if (allocated(error)) return
      call check(error, trim(config%geometry%elements(1)), "H")
      if (allocated(error)) return
      call check(error, close_enough(config%geometry%coords(1, 2), 0.7_dp), &
                 "second atom sits at x = 0.7")
   end subroutine test_minimal

   subroutine test_fragments(error)
      !! Fragment definitions and their per-fragment charge and multiplicity
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "XTB-GFN1"', "Gradient", "", "", &
                      '"symbols": ["H", "H", "O", "H"], '// &
                      '"geometry": [0,0,0, 0.7,0,0, 2,0,0, 2.7,0,0], '// &
                      '"molecular_charge": 1, "molecular_multiplicity": 2, '// &
                      '"fragments": [[0, 1], [2, 3]], '// &
                      '"fragment_charges": [0, 1], '// &
                      '"fragment_multiplicities": [1, 2]')
      call read_deck(config, parse_error)

      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%method, METHOD_TYPE_GFN1)
      if (allocated(error)) return
      call check(error, config%calc_type, CALC_TYPE_GRADIENT)
      if (allocated(error)) return
      call check(error, config%charge, 1)
      if (allocated(error)) return
      call check(error, config%multiplicity, 2)
      if (allocated(error)) return
      call check(error, config%nfrag, 2)
      if (allocated(error)) return
      call check(error, size(config%fragments(1)%indices), 2)
      if (allocated(error)) return
      call check(error, config%fragments(1)%indices(1), 0, "indices stay 0-based")
      if (allocated(error)) return
      call check(error, config%fragments(1)%charge, 0)
      if (allocated(error)) return
      call check(error, config%fragments(2)%charge, 1)
      if (allocated(error)) return
      call check(error, config%fragments(2)%multiplicity, 2)
   end subroutine test_fragments

   subroutine test_connectivity(error)
      !! A bond between two fragments is broken; one inside a fragment is not
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "XTB-GFN2"', "Energy", "", "", &
                      '"symbols": ["H", "H", "H", "H"], '// &
                      '"geometry": [0,0,0, 0.7,0,0, 2,0,0, 2.7,0,0], '// &
                      '"molecular_charge": 0, "molecular_multiplicity": 1, '// &
                      '"fragments": [[0, 1], [2, 3]], '// &
                      '"connectivity": [[0, 1, 1], [1, 2, 1]]')
      call read_deck(config, parse_error)

      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%nbonds, 2)
      if (allocated(error)) return
      ! 0-1 lies inside fragment 1; 1-2 crosses from fragment 1 to fragment 2.
      call check(error,.not. config%bonds(1)%is_broken, &
                 "a bond inside one fragment is not broken")
      if (allocated(error)) return
      call check(error, config%bonds(2)%is_broken, &
                 "a bond between two fragments is broken")
      if (allocated(error)) return
      call check(error, config%nbroken, 1)
      if (allocated(error)) return
      call check(error, config%bonds(2)%atom_i, 1)
      if (allocated(error)) return
      call check(error, config%bonds(2)%atom_j, 2)
      if (allocated(error)) return
      call check(error, config%bonds(2)%order, 1)
   end subroutine test_connectivity

   subroutine test_no_fragments(error)
      !! A deck without a fragments key is unfragmented, not an error
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "XTB-GFN2"', "Energy", "", "", two_atoms())
      call read_deck(config, parse_error)

      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%nfrag, 0)
      if (allocated(error)) return
      call check(error, config%nbonds, 0)
   end subroutine test_no_fragments

   subroutine test_method_xtb(error)
      !! "XTB-GFN1" and "gfn1" mean the same method
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "XTB-GFN1"', "Energy", "", "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, config%method, METHOD_TYPE_GFN1)
      if (allocated(error)) return

      call write_deck('"method": "gfn1"', "Energy", "", "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, config%method, METHOD_TYPE_GFN1, &
                 "the bare spelling should reach the same method")
   end subroutine test_method_xtb

   subroutine test_efp_dispersion(error)
      !! keywords.efp.dispersion switches the quadrupole blocks, defaults to all
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "hf"', "MakeFP", '"efp": {"dispersion": "dipole"}', &
                      "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%efp_quadrupole_blocks, "dipole should switch the blocks off")
      if (allocated(error)) return

      call write_deck('"method": "hf"', "MakeFP", "", "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, config%efp_quadrupole_blocks, "the blocks should default to on")
      if (allocated(error)) return

      call write_deck('"method": "hf"', "MakeFP", '"efp": {"dispersion": "octupole"}', &
                      "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "an unknown dispersion word must be refused")
   end subroutine test_efp_dispersion

   subroutine test_memory_gb(error)
      !! system.memory_gb reaches memory_gb, and stays negative when absent.
      !! What is no amount of memory is refused, minus one among it, which is
      !! what an absent key leaves.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error
      character(len=8), parameter :: NO_AMOUNT(5) = &
                                     ["0       ", "-1.0    ", "-64     ", "1e300   ", "1000001 "]
      integer :: k

      call write_deck('"method": "XTB-GFN2"', "Energy", "", &
                      '"memory_gb": 120.5', two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, abs(config%memory_gb - 120.5_dp) < 1.0e-12_dp, &
                 "memory_gb should carry the deck's figure")
      if (allocated(error)) return

      call write_deck('"method": "XTB-GFN2"', "Energy", "", "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, config%memory_gb < 0.0_dp, &
                 "memory_gb should stay negative, meaning the machine decides")
      if (allocated(error)) return

      do k = 1, size(NO_AMOUNT)
         call parse_error%clear()
         call write_deck('"method": "XTB-GFN2"', "Energy", "", &
                         '"memory_gb": '//trim(NO_AMOUNT(k)), two_atoms())
         call read_deck(config, parse_error)
         call check(error, index(parse_error%get_message(), "system.memory_gb is ") > 0, &
                    trim(NO_AMOUNT(k))//" was taken for an amount of memory")
         if (allocated(error)) return
      end do
   end subroutine test_memory_gb

   subroutine test_memory_sharers(error)
      !! The machine's figure is divided among the ranks on the node, and the
      !! deck's is not
      !!
      !! Every rank on a node reads the same free memory, so eight ranks each
      !! planning on sixty per cent of it plan on nearly five times what
      !! exists. `set_memory_sharers` is what tells a rank it is one of
      !! several. The deck's figure is per rank already and must come back
      !! whole whatever the count. The machine's own figure moves a little
      !! between two readings, so the division is held to five per cent; on a
      !! machine that reports nothing the budget is the caller's blind
      !! constant either way and there is nothing to divide.
      use mqc_memory, only: memory_budget, set_memory_budget, set_memory_sharers, &
                            available_memory_bytes
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: BLIND = 1.0e9_dp, SHARE = 0.5_dp
      real(dp) :: alone, among_four

      call set_memory_budget(-1.0_dp)
      call set_memory_sharers(1)
      alone = memory_budget(BLIND, SHARE)
      call set_memory_sharers(4)
      among_four = memory_budget(BLIND, SHARE)
      if (available_memory_bytes() > 0.0_dp) then
         call check(error, abs(4.0_dp*among_four - alone) < 0.05_dp*alone, &
                    "four ranks on a node should each plan on a quarter of the machine")
      else
         call check(error, abs(among_four - BLIND) <= 0.0_dp, &
                    "with no figure from the machine the blind constant stands")
      end if
      if (allocated(error)) then
         call set_memory_sharers(1)
         return
      end if

      call set_memory_budget(2.0_dp)
      call check(error, abs(memory_budget(BLIND, SHARE) - 2.0e9_dp) < 1.0_dp, &
                 "the deck's figure is per rank and must not be divided again")
      call set_memory_budget(-1.0_dp)
      call set_memory_sharers(1)
   end subroutine test_memory_sharers

   subroutine test_log_level(error)
      !! system.logger.level reaches log_level, and defaults when absent
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "XTB-GFN2"', "Energy", "", &
                      '"logger": {"level": "verbose"}', two_atoms())
      call read_deck(config, parse_error)

      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, allocated(config%log_level), "log_level should be set")
      if (allocated(error)) return
      call check(error, config%log_level, "verbose")
      if (allocated(error)) return

      ! Absent, the default stands -- and does not pick up a neighbouring key.
      call write_deck('"method": "XTB-GFN2"', "Energy", "", "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, config%log_level, "info", "log_level defaults to info")
      if (allocated(error)) return
      call check(error, config%fragment_breakdown, "csv", &
                 "fragment_breakdown defaults to csv")
   end subroutine test_log_level

   subroutine test_allow_crap_scf(error)
      !! The escape hatch is off unless the deck says otherwise
      !!
      !! Both directions are checked. The default matters more than the set
      !! value: it decides whether a non-converged SCF stops the run or is
      !! folded into the total, and a default that drifted to true would put
      !! this program back to reporting numbers built from SCFs that never
      !! settled -- which is the failure it exists to prevent.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "XTB-GFN2"', "Energy", &
                      '"scf": {"maxiter": 40}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%allow_crap_scf, &
                 "allow_crap_scf must default to false when the deck is silent")
      if (allocated(error)) return

      call write_deck('"method": "XTB-GFN2"', "Energy", &
                      '"scf": {"maxiter": 40, "allow_crap_scf": true}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%allow_crap_scf, "allow_crap_scf was not read")
   end subroutine test_allow_crap_scf

   subroutine test_scf_tolerances(error)
      !! Both SCF thresholds, and whether the deck named them
      !!
      !! The values alone are not enough here, which is why the flags exist. A
      !! caller with a stricter default of its own -- MAKEFP converges to
      !! 1e-10/1e-8 because the multipoles and the response come off that
      !! density -- has to be able to tell "the deck asked for 1e-6" from "the
      !! deck said nothing and 1e-6 is what the field was initialised to". Both
      !! arrive as 1e-6. If these flags ever come back true for a silent deck,
      !! MAKEFP quietly loses three digits of density; if they stay false for a
      !! deck that named a tolerance, the user is ignored, which is the bug this
      !! replaced -- a deck asking for 1e-6 watched the SCF grind past 37 steps.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"scf": {"maxiter": 40}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%scf_tolerance_set, &
                 "a deck that never mentions scf.tolerance must not look like it did")
      if (allocated(error)) return
      call check(error,.not. config%scf_density_tolerance_set, &
                 "a deck that never mentions scf.density_tolerance must not look like it did")
      if (allocated(error)) return
      call check(error, close_enough(config%scf_tolerance, DEFAULT_SCF_CONV), &
                 "the silent deck must still carry the shared default")
      if (allocated(error)) return
      call check(error, close_enough(config%scf_density_tolerance, DEFAULT_SCF_DENSITY_CONV), &
                 "the silent deck must still carry the shared density default")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"scf": {"tolerance": 1.0e-8, "density_tolerance": 1.0e-7}', &
                      "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, close_enough(config%scf_tolerance, 1.0e-8_dp), &
                 "scf.tolerance was not read")
      if (allocated(error)) return
      call check(error, close_enough(config%scf_density_tolerance, 1.0e-7_dp), &
                 "scf.density_tolerance was not read")
      if (allocated(error)) return
      call check(error, config%scf_tolerance_set, &
                 "scf.tolerance was read but not recorded as named")
      if (allocated(error)) return
      call check(error, config%scf_density_tolerance_set, &
                 "scf.density_tolerance was read but not recorded as named")
      if (allocated(error)) return

      ! Naming the default is not the same request as saying nothing, and this
      ! is the case that a bare `optional_real` cannot tell apart.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"scf": {"tolerance": 1.0e-6}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%scf_tolerance_set, &
                 "asking for exactly the default is still asking")
      if (allocated(error)) return
      call check(error,.not. config%scf_density_tolerance_set, &
                 "one key named must not set the other's flag")
   end subroutine test_scf_tolerances

   subroutine test_efp_keywords(error)
      !! `keywords.efp`: the silent deck, the deck that names all four, the typo
      !!
      !! The first case is the one that matters. Everything in this group is a
      !! number the MAKEFP path used to hold as a literal, and the whole of the
      !! change is that a deck can now name it -- so a deck that names none of
      !! them has to arrive carrying exactly what the solver would have used on
      !! its own. That is why these defaults are the constants themselves and not
      !! copies of their values: a copy stays right until someone moves the
      !! original, and then a silent deck starts overriding it with the old
      !! number, which is invisible from anywhere.
      !!
      !! The third case pins a refusal. `response` picks between two routes to the
      !! same equations, and a deck asking for one is usually about to time it; a
      !! misspelling that fell back to "auto" would produce a number the user
      !! would read as belonging to the route they asked for.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "hf", "basis": "6-31g"', "MakeFP", &
                      '"scf": {"maxiter": 40}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, close_enough(config%efp_dynamic_tolerance, DEFAULT_DYNAMIC_TOL), &
                 "a deck with no efp block must carry the solver's own tolerance")
      if (allocated(error)) return
      call check(error, config%efp_dynamic_maxiter == DEFAULT_DYNAMIC_MAXITER, &
                 "a deck with no efp block must carry the solver's own iteration cap")
      if (allocated(error)) return
      call check(error, config%efp_response == EFP_RESPONSE_AUTO, &
                 "a deck with no efp block must leave the route to the size rule")
      if (allocated(error)) return
      call check(error, close_enough(config%efp_vdw_scale, DEFAULT_VDW_SCALE), &
                 "a deck with no efp block must carry the screening grid's own scale")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "6-31g"', "MakeFP", &
                      '"efp": {"dynamic_tolerance": 5.0e-5, "dynamic_maxiter": 40, '// &
                      '"response": "matrix_free", "vdw_scale": 0.8}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, close_enough(config%efp_dynamic_tolerance, 5.0e-5_dp), &
                 "efp.dynamic_tolerance was not read")
      if (allocated(error)) return
      call check(error, config%efp_dynamic_maxiter == 40, &
                 "efp.dynamic_maxiter was not read")
      if (allocated(error)) return
      call check(error, config%efp_response == EFP_RESPONSE_MATRIX_FREE, &
                 "efp.response was not read")
      if (allocated(error)) return
      call check(error, close_enough(config%efp_vdw_scale, 0.8_dp), &
                 "efp.vdw_scale was not read")
      if (allocated(error)) return

      ! The other two spellings, since only one of the three can be the default.
      call write_deck('"method": "hf", "basis": "6-31g"', "MakeFP", &
                      '"efp": {"response": "Dense"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%efp_response == EFP_RESPONSE_DENSE, &
                 "efp.response 'Dense' was not read, or was read case-sensitively")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "6-31g"', "MakeFP", &
                      '"efp": {"response": "matrix-free"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "an unknown efp.response must be refused, not resolved to auto")
      if (allocated(error)) return
      call check(error, index(parse_error%get_message(), "matrix_free") > 0, &
                 "the refusal must name the spellings that would have worked: "// &
                 parse_error%get_message())
   end subroutine test_efp_keywords

   subroutine test_neo_keywords(error)
      !! `keywords.neo`: absent, by index, by symbol, and the block that names nothing
      !!
      !! The indices are 0-based in the deck and 1-based in the config, which is
      !! the convention every other atom list here follows; the test pins the
      !! shift so a deck's `[0]` can never quietly mean the second atom.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "hf", "basis": "6-31g"', "Energy", &
                      '"scf": {"maxiter": 40}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%neo_active, "a deck with no neo block quantised something")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "6-31g"', "Energy", &
                      '"neo": {"quantum_nuclei": [1], "nuclear_basis": "pb5-d"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%neo_active, "neo.quantum_nuclei by index was not read")
      if (allocated(error)) return
      call check(error, allocated(config%neo_quantum_indices), "the index list is missing")
      if (allocated(error)) return
      call check(error, size(config%neo_quantum_indices) == 1 .and. &
                 config%neo_quantum_indices(1) == 2, "deck index 1 must be the second atom")
      if (allocated(error)) return
      call check(error, trim(config%neo_nuclear_basis) == "pb5-d", "neo.nuclear_basis was not read")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "6-31g"', "Energy", &
                      '"neo": {"quantum_nuclei": ["H"]}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, allocated(config%neo_quantum_symbols), "the symbol list is missing")
      if (allocated(error)) return
      call check(error, trim(config%neo_quantum_symbols(1)) == "H", "the symbol was not read")
      if (allocated(error)) return
      call check(error, trim(config%neo_nuclear_basis) == "pb4-d", &
                 "a silent nuclear_basis must be PB4-D")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "6-31g"', "Energy", &
                      '"neo": {"nuclear_basis": "pb4-d"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "a neo block naming no nucleus was accepted")
      if (allocated(error)) return

      call write_deck('"method": "dft", "basis": "6-31g", "functional": "b3lyp"', "Energy", &
                      '"neo": {"quantum_nuclei": ["H"], "epc": "17-2"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, trim(config%neo_epc) == "17-2", "neo.epc was not read")
      if (allocated(error)) return

      call write_deck('"method": "dft", "basis": "6-31g", "functional": "b3lyp"', "Energy", &
                      '"neo": {"quantum_nuclei": ["H"], "epc": "19"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "an unknown epc functional was accepted")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "6-31g"', "Energy", &
                      '"neo": {"quantum_nuclei": [0], "nuclear_bases": "pb4-d"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "a misspelt neo key was accepted")
   end subroutine test_neo_keywords

   subroutine test_hessian(error)
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "XTB-GFN2"', "Hessian", &
                      '"hessian": {"finite_difference_displacement": 0.005, '// &
                      '"temperature": 300.0, "pressure": 1.5, '// &
                      '"response_tolerance": 1.0e-6, "response_max_iter": 20, '// &
                      '"response_batch": 7, "method": "numerical"}', "", two_atoms())
      call read_deck(config, parse_error)

      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%calc_type, CALC_TYPE_HESSIAN)
      if (allocated(error)) return
      call check(error, close_enough(config%hessian_displacement, 0.005_dp))
      if (allocated(error)) return
      call check(error, close_enough(config%hessian_temperature, 300.0_dp))
      if (allocated(error)) return
      call check(error, close_enough(config%hessian_pressure, 1.5_dp))
      if (allocated(error)) return
      call check(error, close_enough(config%hessian_response_tol, 1.0e-6_dp))
      if (allocated(error)) return
      call check(error, config%hessian_response_max_iter, 20)
      if (allocated(error)) return
      call check(error, config%hessian_response_batch, 7)
      if (allocated(error)) return
      call check(error, config%hessian_method, HESSIAN_METHOD_NUMERICAL, "method: numerical was not read")
   end subroutine test_hessian

   subroutine test_hessian_method(error)
      !! Every spelling of `keywords.hessian.method`, and a refusal of anything else
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error
      character(len=14), parameter :: SPELLINGS(8) = [character(len=14) :: &
                                            "analytic", "Analytic", "semi-numerical", "SEMI_NUMERICAL", "seminumerical", &
                                                      "numerical", "Numerical", " numerical "]
      integer, parameter :: EXPECTED(8) = [HESSIAN_METHOD_ANALYTIC, HESSIAN_METHOD_ANALYTIC, &
                                           HESSIAN_METHOD_SEMI_NUMERICAL, HESSIAN_METHOD_SEMI_NUMERICAL, &
                                           HESSIAN_METHOD_SEMI_NUMERICAL, HESSIAN_METHOD_NUMERICAL, &
                                           HESSIAN_METHOD_NUMERICAL, HESSIAN_METHOD_NUMERICAL]
      integer :: i

      do i = 1, size(SPELLINGS)
         call write_deck('"method": "XTB-GFN2"', "Hessian", &
                         '"hessian": {"method": "'//trim(SPELLINGS(i))//'"}', "", two_atoms())
         call read_deck(config, parse_error)
         call check(error,.not. parse_error%has_error(), &
                    trim(SPELLINGS(i))//" should parse: "//parse_error%get_message())
         if (allocated(error)) return
         call check(error, config%hessian_method, EXPECTED(i), &
                    "hessian method "//trim(SPELLINGS(i)))
         if (allocated(error)) return
      end do

      call write_deck('"method": "XTB-GFN2"', "Hessian", '"hessian": {"method": "central"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "an unknown hessian method was accepted")
      if (allocated(error)) return
      call check(error, index(parse_error%get_message(), "analytic, semi-numerical, numerical") > 0, &
                 "the refusal should list the accepted values: "//parse_error%get_message())
   end subroutine test_hessian_method

   subroutine test_hessian_defaults(error)
      !! An empty hessian block leaves every default in place
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "XTB-GFN2"', "Hessian", '"hessian": {}', "", two_atoms())
      call read_deck(config, parse_error)

      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, close_enough(config%hessian_displacement, DEFAULT_DISPLACEMENT))
      if (allocated(error)) return
      call check(error, close_enough(config%hessian_temperature, DEFAULT_TEMPERATURE))
      if (allocated(error)) return
      call check(error, close_enough(config%hessian_pressure, DEFAULT_PRESSURE))
      if (allocated(error)) return
      call check(error, close_enough(config%hessian_response_tol, DEFAULT_RESPONSE_TOL))
      if (allocated(error)) return
      call check(error, config%hessian_response_max_iter, DEFAULT_RESPONSE_MAX_ITER)
      if (allocated(error)) return
      call check(error, config%hessian_method, HESSIAN_METHOD_ANALYTIC, "method should default to analytic")
   end subroutine test_hessian_defaults

   subroutine test_aimd(error)
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "XTB-GFN2"', "Energy", &
                      '"aimd": {"dt": 0.5, "nsteps": 1000, '// &
                      '"initial_temperature": 350.0, "output_frequency": 10, '// &
                      '"thermostat": "langevin", "thermostat_temperature": 400.0, '// &
                      '"relaxation_time": 50.0, "seed": 42, "restart": "a.restart", '// &
                      '"restart_frequency": 20, "freeze_terms": false}', &
                      "", two_atoms())
      call read_deck(config, parse_error)

      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, close_enough(config%aimd_dt, 0.5_dp))
      if (allocated(error)) return
      call check(error, config%aimd_nsteps, 1000)
      if (allocated(error)) return
      call check(error, close_enough(config%aimd_initial_temperature, 350.0_dp))
      if (allocated(error)) return
      call check(error, config%aimd_output_frequency, 10)
      if (allocated(error)) return
      call check(error, config%aimd_thermostat, "langevin")
      if (allocated(error)) return
      call check(error, allocated(config%aimd_thermostat_temperature) .and. &
                 allocated(config%aimd_relaxation_time), "the thermostat settings should be read")
      if (allocated(error)) return
      call check(error, close_enough(config%aimd_thermostat_temperature, 400.0_dp))
      if (allocated(error)) return
      call check(error, close_enough(config%aimd_relaxation_time, 50.0_dp))
      if (allocated(error)) return
      call check(error, config%aimd_seed, 42)
      if (allocated(error)) return
      call check(error, config%aimd_restart, "a.restart")
      if (allocated(error)) return
      call check(error, config%aimd_restart_frequency, 20)
      if (allocated(error)) return
      call check(error,.not. config%aimd_freeze_terms, "freeze_terms should be read")
      if (allocated(error)) return

      call write_deck('"method": "XTB-GFN2"', "Energy", &
                      '"aimd": {"steps": 5, "thermostat": "nose-hoover", "chain_length": 4, '// &
                      '"thermostat_final_temperature": 500.0, "barostat": "mttk", '// &
                      '"pressure": 100.0, "barostat_time": 700.0, "compressibility": 1e-4, '// &
                      '"refresh_terms": 25, "confinement_radius": 9.0, '// &
                      '"confinement_force_constant": 2.5}', "", &
                      '"cell": [9.0, 10.0, 11.0], '//two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%aimd_barostat == "mttk" .and. config%aimd_chain_length == 4 .and. &
                 config%aimd_refresh_terms == 25, "the barostat, the chain and the refresh")
      if (allocated(error)) return
      call check(error, close_enough(config%aimd_final_temperature, 500.0_dp) .and. &
                 close_enough(config%aimd_pressure, 100.0_dp) .and. &
                 close_enough(config%aimd_barostat_time, 700.0_dp) .and. &
                 close_enough(config%aimd_compressibility, 1.0e-4_dp) .and. &
                 close_enough(config%aimd_confinement_radius, 9.0_dp) .and. &
                 close_enough(config%aimd_confinement_force_constant, 2.5_dp), "their numbers")
      if (allocated(error)) return
      call check(error, size(config%cell) == 3 .and. close_enough(config%cell(2), 10.0_dp), "cell")
      if (allocated(error)) return

      ! Not a list, and more than one system to put in the box
      call write_deck('"method": "XTB-GFN2"', "Energy", "", "", '"cell": "cubic", '//two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "a cell that is not numbers must be refused")
      if (allocated(error)) return
      call write_deck('"method": "XTB-GFN2"', "Energy", "", "", &
                      '"cell": [9.0, 10.0, 11.0], '//two_atoms()//'}, {'//two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "a cell with two molecules must be refused")
      if (allocated(error)) return

      call write_deck('"method": "XTB-GFN2"', "Energy", '"aimd": {"steps": 5}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. (parse_error%has_error() .or. &
                              allocated(config%aimd_thermostat_temperature) .or. &
                              allocated(config%aimd_relaxation_time)), &
                 "settings the deck leaves out have to read as absent")
   end subroutine test_aimd

   subroutine test_fragmentation(error)
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "XTB-GFN2"', "Energy", &
                      '"fragmentation": {"method": "gmbe", "level": 3, '// &
                      '"max_intersection_level": 5, "embedding": "none", '// &
                      '"bond_breaking": "caps", "cap_scale": 0.71, '// &
                      '"cutoff_method": "distance", "distance_metric": "min"}', &
                      "", two_atoms())
      call read_deck(config, parse_error)

      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      ! `gmbe` rather than `MBE` + allow_overlapping_fragments: the flag is
      ! gone and the method names the expansion on its own now.
      call check(error, config%frag_method, "gmbe")
      if (allocated(error)) return
      call check(error, config%frag_level, 3)
      if (allocated(error)) return
      call check(error, config%max_intersection_level, 5)
      if (allocated(error)) return
      call check(error, config%embedding, "none")
      if (allocated(error)) return
      call check(error, config%bond_breaking, "caps")
      if (allocated(error)) return
      call check(error, abs(config%cap_scale - 0.71_dp) < 1.0e-12_dp, &
                 "cap_scale should read back as given")
      if (allocated(error)) return
      call check(error, config%cutoff_method, "distance")
      if (allocated(error)) return
      call check(error, config%distance_metric, "min")
      if (allocated(error)) return
      call check(error, config%frag_level_set, &
                 "a deck that writes the level should record having written it")
   end subroutine test_fragmentation

   subroutine test_interaction_energy_keyword(error)
      !! `driver: "InteractionEnergy"` and `keywords.fragmentation.reference_fragment`
      !!
      !! The driver says what is computed and the keyword which fragment it is
      !! computed for, so each is refused without the other rather than
      !! ignored: a reference on an Energy deck would run the full expansion
      !! and look as though it had been honoured. The index is 0-based as the
      !! deck writes it and stored so, and a string or a negative number is
      !! refused at read time. What needs the partition -- the upper bound, the
      !! level -- is the adapter's, and `test_mqc_config_roundtrip` has it.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error
      character(len=*), parameter :: MODEL = '"method": "hf", "basis": "sto-3g"'
      character(len=*), parameter :: FRAGMENTED = &
                                     '"symbols": ["H", "H", "H", "H", "H", "H"], '// &
                                     '"geometry": [0,0,0, 0.7,0,0, 4,0,0, 4.7,0,0, 8,0,0, 8.7,0,0], '// &
                                     '"molecular_charge": 0, "molecular_multiplicity": 1, '// &
                                     '"fragments": [[0, 1], [2, 3], [4, 5]]'

      ! The ordinary deck: both halves, the index kept as written.
      call write_deck(MODEL, "InteractionEnergy", &
                      '"fragmentation": {"method": "MBE", "level": 2, "reference_fragment": 2}', &
                      "", FRAGMENTED)
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%calc_type == CALC_TYPE_INTERACTION_ENERGY, &
                 'driver "InteractionEnergy" should parse to CALC_TYPE_INTERACTION_ENERGY')
      if (allocated(error)) return
      call check(error, config%reference_fragment_set, "reference_fragment was not recorded as given")
      if (allocated(error)) return
      call check(error, config%reference_fragment, 2)
      if (allocated(error)) return

      ! The other spelling, and fragment 0, which a `value /= 0` test for
      ! presence would lose.
      call write_deck(MODEL, "interaction_energy", &
                      '"fragmentation": {"method": "MBE", "level": 2, "reference_fragment": 0}', &
                      "", FRAGMENTED)
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%calc_type == CALC_TYPE_INTERACTION_ENERGY, &
                 'driver "interaction_energy" should parse like "InteractionEnergy"')
      if (allocated(error)) return
      call check(error, config%reference_fragment_set .and. config%reference_fragment == 0, &
                 "reference_fragment 0 should read back as given, and as given")
      if (allocated(error)) return

      ! A silent Energy deck names no reference.
      call write_deck(MODEL, "Energy", '"fragmentation": {"method": "MBE", "level": 2}', &
                      "", FRAGMENTED)
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%reference_fragment_set, &
                 "a deck without reference_fragment should not record one")
      if (allocated(error)) return

      ! The driver alone.
      call write_deck(MODEL, "InteractionEnergy", '"fragmentation": {"method": "MBE", "level": 2}', &
                      "", FRAGMENTED)
      call read_deck(config, parse_error)
      call check(error, refused_naming(parse_error, "reference_fragment"), &
                 "InteractionEnergy without a reference fragment was accepted")
      if (allocated(error)) return

      ! The keyword alone, which is the one that would otherwise be ignored.
      call write_deck(MODEL, "Energy", &
                      '"fragmentation": {"method": "MBE", "level": 2, "reference_fragment": 1}', &
                      "", FRAGMENTED)
      call read_deck(config, parse_error)
      call check(error, refused_naming(parse_error, "InteractionEnergy"), &
                 "an Energy deck carrying reference_fragment was accepted")
      if (allocated(error)) return

      call write_deck(MODEL, "InteractionEnergy", &
                      '"fragmentation": {"method": "MBE", "level": 2, "reference_fragment": -1}', &
                      "", FRAGMENTED)
      call read_deck(config, parse_error)
      call check(error, refused_naming(parse_error, "0-based"), &
                 "a negative reference_fragment was accepted")
      if (allocated(error)) return

      call write_deck(MODEL, "InteractionEnergy", &
                      '"fragmentation": {"method": "MBE", "level": 2, "reference_fragment": "1"}', &
                      "", FRAGMENTED)
      call read_deck(config, parse_error)
      call check(error, refused_naming(parse_error, "must be an integer"), &
                 "a reference_fragment spelled as a string was accepted")
   end subroutine test_interaction_energy_keyword

   logical function refused_naming(parse_error, text) result(refused)
      !! Whether the read failed with a message containing `text`
      type(error_t), intent(in) :: parse_error
      character(len=*), intent(in) :: text

      refused = .false.
      if (.not. parse_error%has_error()) return
      refused = index(parse_error%get_message(), text) > 0
   end function refused_naming

   subroutine test_frag_level_named(error)
      !! A silent deck leaves the level unset, and that is not the same as one
      !!
      !! `frag_level` carries a default whether or not the deck names it, which
      !! loses the difference between "the user did not say" and "the user asked
      !! for exactly the default". EFMO needs it: its own default level is two
      !! while the shared `DEFAULT_FRAG_LEVEL` is one, and treating a silent
      !! deck as level one would drop every near pair from an EFMO energy. So
      !! the flag is asserted in both directions, including that asking for
      !! exactly the default still reads as *named*.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "XTB-GFN2"', "Energy", &
                      '"fragmentation": {"method": "MBE"}', &
                      "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%frag_level_set, &
                 "a deck that never wrote the level should not claim it did")
      if (allocated(error)) return
      call check(error, config%frag_level, DEFAULT_FRAG_LEVEL)
      if (allocated(error)) return

      ! And the value the shared default already holds, written out, still
      ! counts as named -- which is the case a `value /= default` test would get
      ! wrong.
      call write_deck('"method": "XTB-GFN2"', "Energy", &
                      '"fragmentation": {"method": "MBE", "level": 1}', &
                      "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%frag_level_set, &
                 "writing the shared default explicitly should still read as named")
      if (allocated(error)) return
      call check(error, config%frag_level, 1)
   end subroutine test_frag_level_named

   subroutine test_detached_atoms(error)
      !! `keywords.fragmentation.detached_atoms` reads as the 0-based list it is
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"fragmentation": {"method": "fmo", "level": 2, '// &
                      '"bond_breaking": "afo", "detached_atoms": [1, 9]}', &
                      "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, allocated(config%detached_atoms), "detached_atoms was not read")
      if (allocated(error)) return
      call check(error, size(config%detached_atoms), 2)
      if (allocated(error)) return
      call check(error, all(config%detached_atoms == [1, 9]), &
                 "detached_atoms should read back as given, 0-based")
   end subroutine test_detached_atoms

   subroutine test_afo_localization(error)
      !! `keywords.fragmentation.afo_localization`: "er" when the deck is
      !! silent, either spelling in any case, and anything else refused at
      !! read time rather than by the backend halfway through a run
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"fragmentation": {"method": "fmo", "level": 2, '// &
                      '"bond_breaking": "afo"}', &
                      "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, trim(config%afo_localization), "er")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"fragmentation": {"method": "fmo", "level": 2, '// &
                      '"bond_breaking": "afo", "afo_localization": "Boys"}', &
                      "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, trim(config%afo_localization), "boys")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"fragmentation": {"method": "fmo", "level": 2, '// &
                      '"bond_breaking": "afo", "afo_localization": "pipek"}', &
                      "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a localization that is neither er nor boys must be refused")
   end subroutine test_afo_localization

   subroutine test_bond_breaking_defaults(error)
      !! A deck that names neither key keeps the behaviour this program had
      !! before they existed: cut bonds refused, and a cap -- when some other
      !! path places one -- exactly where the removed atom was.
      !!
      !! Worth a case of its own rather than trusting the declaration. These two
      !! defaults are what makes adding the keys a no-op for every deck already
      !! written, and `cap_scale` in particular is the difference between the
      !! cap gradient being the whole chain rule and being an approximation.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "XTB-GFN2"', "Energy", &
                      '"fragmentation": {"method": "MBE", "level": 2}', &
                      "", two_atoms())
      call read_deck(config, parse_error)

      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. allocated(config%bond_breaking), &
                 "bond_breaking should be unset when the deck is silent")
      if (allocated(error)) return
      call check(error, abs(config%cap_scale - 1.0_dp) < 1.0e-12_dp, &
                 "cap_scale should default to placing the cap at the removed atom")
   end subroutine test_bond_breaking_defaults

   subroutine test_df_without_aux(error)
      !! A density-fitted SCF with no auxiliary basis is refused, not defaulted
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      ! density_fitting on, no model.aux_basis -> must fail
      call write_deck('"method": "HF", "basis": "6-31g"', "Energy", &
                      '"scf": {"density_fitting": true}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "density_fitting with no aux basis should be refused")
      if (allocated(error)) return

      ! the same deck naming an aux basis is accepted
      call write_deck('"method": "HF", "basis": "6-31g", "aux_basis": "def2-universal-jkfit"', &
                      "Energy", '"scf": {"density_fitting": true}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
   end subroutine test_df_without_aux

   subroutine test_relativistic(error)
      !! `model.relativistic`: read and lowered, and what is not implemented refused
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error
      character(len=16), parameter :: refused(7) = [character(len=16) :: &
                                                    "x2c", "dkh2", "zora", "bogus", "", &
                                                    "SF-X2C-1E", "sfx2c"]
      integer :: i

      ! Absent: unallocated, which the adapter leaves as "none".
      call write_deck('"method": "HF", "basis": "sto-3g"', "Energy", "", "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. allocated(config%relativistic), "absent means unset")
      if (allocated(error)) return

      ! Any case: stored lowered, the spelling the backend compares against.
      call write_deck('"method": "HF", "basis": "sto-3g", "relativistic": "SFX2C1E"', &
                      "Energy", "", "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, allocated(config%relativistic), "read")
      if (allocated(error)) return
      call check(error, config%relativistic == "sfx2c1e", "lowered: "//config%relativistic)
      if (allocated(error)) return

      ! The other Hamiltonians, a misspelling and an alias are refused.
      do i = 1, size(refused)
         call write_deck('"method": "HF", "basis": "sto-3g", "relativistic": "'// &
                         trim(refused(i))//'"', "Energy", "", "", two_atoms())
         call read_deck(config, parse_error)
         call check(error, parse_error%has_error(), "'"//trim(refused(i))// &
                    "' should be refused")
         if (allocated(error)) return
         call parse_error%clear()
      end do

      ! With an effective core potential, and on a path that builds its own
      ! molecules, it would be dropped or doubled: refused.
      call write_deck('"method": "HF", "basis": "def2-svp", "ecp": "def2-ecp", '// &
                      '"relativistic": "sfx2c1e"', "Energy", "", "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, index(parse_error%get_message(), "relativistic") > 0, &
                 "X2C with an ECP should be refused by name: "//parse_error%get_message())
      if (allocated(error)) return
      call parse_error%clear()
      call write_deck('"method": "gfn2", "relativistic": "sfx2c1e"', "Energy", "", "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error, index(parse_error%get_message(), "relativistic") > 0, &
                 "X2C with xTB should be refused by name: "//parse_error%get_message())
      if (allocated(error)) return
      call parse_error%clear()
      call write_deck('"method": "HF", "basis": "sto-3g", "relativistic": "sfx2c1e"', &
                      "Energy", '"fragmentation": {"method": "fmo", "level": 2}', "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error, index(parse_error%get_message(), "relativistic") > 0, &
                 "X2C with FMO should be refused by name: "//parse_error%get_message())
      if (allocated(error)) return
      call parse_error%clear()

      ! Every other path that builds its own molecules, and every spelling of
      ! one, is refused by name: these ran non-relativistic without a word.
      call expect_x2c_refused('"method": "HF", "basis": "sto-3g", "relativistic": "sfx2c1e"', &
                              "Energy", '"fragmentation": {"method": "EE-MBE", "level": 2}', &
                              "EE-MBE")
      if (allocated(error)) return
      call expect_x2c_refused('"method": "HF", "basis": "sto-3g", "relativistic": "sfx2c1e"', &
                              "Energy", '"fragmentation": {"method": "eembe", "level": 2}', &
                              "eembe")
      if (allocated(error)) return
      call expect_x2c_refused('"method": "HF", "basis": "sto-3g", "relativistic": "sfx2c1e"', &
                              "Energy", '"fragmentation": {"method": "EFMO", "level": 2}', &
                              "EFMO")
      if (allocated(error)) return
      call expect_x2c_refused('"method": "HF", "basis": "sto-3g", "relativistic": "sfx2c1e"', &
                              "Energy", '"neo": {"quantum_nuclei": ["H"]}', "NEO")
      if (allocated(error)) return
      call expect_x2c_refused('"method": "xtb-gfn2", "relativistic": "sfx2c1e"', "Energy", "", &
                              "xtb-gfn2")
      if (allocated(error)) return
      call expect_x2c_refused('"method": "GFN1-xTB", "relativistic": "sfx2c1e"', "Energy", "", &
                              "GFN1-xTB")
      if (allocated(error)) return
      call expect_x2c_refused('"method": "casscf", "basis": "sto-3g", "relativistic": "sfx2c1e"', &
                              "Energy", "", "CASSCF")
      if (allocated(error)) return
      call expect_x2c_refused('"method": "sapt0", "basis": "sto-3g", "relativistic": "sfx2c1e"', &
                              "Energy", "", "SAPT0")
      if (allocated(error)) return
      call expect_x2c_refused('"method": "HF", "basis": "sto-3g", "relativistic": "sfx2c1e"', &
                              "MakeFP", "", "MakeFP")
      if (allocated(error)) return

      ! A many-body expansion does carry it.
      call write_deck('"method": "HF", "basis": "sto-3g", "relativistic": "sfx2c1e"', &
                      "Energy", '"fragmentation": {"method": "mbe", "level": 2}', "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), &
                 "X2C with MBE should be read: "//parse_error%get_message())

   contains

      subroutine expect_x2c_refused(model, driver, keywords, label)
         character(len=*), intent(in) :: model, driver, keywords, label

         call parse_error%clear()
         call write_deck(model, driver, keywords, "", two_atoms())
         call read_deck(config, parse_error)
         call check(error, index(parse_error%get_message(), "relativistic") > 0, &
                    "X2C with "//label//" should be refused by name: "// &
                    parse_error%get_message())
         call parse_error%clear()
      end subroutine expect_x2c_refused
   end subroutine test_relativistic

   subroutine test_fmo_scf_keywords(error)
      !! FMO's inner per-fragment SCF controls reach the config from the deck
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "XTB-GFN2"', "Energy", &
                      '"fragmentation": {"method": "fmo", "level": 2, '// &
                      '"scf_max_iter": 250, '// &
                      '"scf_energy_tolerance": 1.0e-10, '// &
                      '"scf_density_tolerance": 1.0e-8}', "", two_atoms())
      call read_deck(config, parse_error)

      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%fmo_scf_max_iter, 250)
      if (allocated(error)) return
      call check(error, close_enough(config%fmo_scf_energy_tol, 1.0e-10_dp))
      if (allocated(error)) return
      call check(error, close_enough(config%fmo_scf_density_tol, 1.0e-8_dp))
      if (allocated(error)) return

      ! Absent keys leave the defaults untouched.
      call write_deck('"method": "XTB-GFN2"', "Energy", &
                      '"fragmentation": {"method": "fmo", "level": 2}', &
                      "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%fmo_scf_max_iter, 100)
      if (allocated(error)) return
      call check(error, close_enough(config%fmo_scf_energy_tol, 1.0e-9_dp))
   end subroutine test_fmo_scf_keywords

   subroutine test_efmo_keywords(error)
      !! EFMO's two settings reach the config, and their defaults survive silence
      !!
      !! They come from two blocks on purpose: `rcut` decides which pairs get a
      !! quantum dimer, which is a property of the partition and so sits in
      !! `keywords.fragmentation` beside FMO's `resppc`; `charge_transfer` says
      !! what EFMO does with the far pairs and sits in `keywords.efmo`. A case
      !! rather than trust, because a key added to the wrong allow-list is
      !! refused by the schema and a key read from the wrong path is silently
      !! ignored.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "HF", "basis": "6-31g"', "Energy", &
                      '"fragmentation": {"method": "efmo", "level": 2, '// &
                      '"rcut": 1.25}, "efmo": {"charge_transfer": false, '// &
                      '"induction_damping": 0.6}', &
                      "", two_atoms())
      call read_deck(config, parse_error)

      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%frag_method, "efmo")
      if (allocated(error)) return
      call check(error, close_enough(config%efmo_rcut, 1.25_dp))
      if (allocated(error)) return
      call check(error,.not. config%efmo_charge_transfer, &
                 "charge_transfer: false should switch the far-pair CT term off")
      if (allocated(error)) return
      call check(error, close_enough(config%efmo_induction_damping, 0.6_dp))
      if (allocated(error)) return

      ! Silence leaves the paper's defaults: R_cut = 2.0, charge transfer on as
      ! GAMESS's EFMO has it.
      call write_deck('"method": "HF", "basis": "6-31g"', "Energy", &
                      '"fragmentation": {"method": "efmo", "level": 2}', &
                      "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, close_enough(config%efmo_rcut, 2.0_dp))
      if (allocated(error)) return
      call check(error, config%efmo_charge_transfer, &
                 "charge transfer should default to on")
      if (allocated(error)) return
      ! The induction damping is the one EFMO key whose default is *not* what
      ! GAMESS runs: zero, undamped, because that is what every reference in
      ! this repository was pinned with.
      call check(error, close_enough(config%efmo_induction_damping, 0.0_dp))
      if (allocated(error)) return

      ! A negative exponent would be a factor that grows with separation.
      call write_deck('"method": "HF", "basis": "6-31g"', "Energy", &
                      '"fragmentation": {"method": "efmo", "level": 2}, '// &
                      '"efmo": {"induction_damping": -0.6}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a negative induction_damping should be refused")
   end subroutine test_efmo_keywords

   subroutine test_fmo_resdim(error)
      !! `resdim` reaches the config, silence leaves it unset, and a negative
      !! one is refused
      !!
      !! Unset rather than 2.0, because the default depends on the method and
      !! the level -- GAMESS's 2.0 for FMO2, zero otherwise -- and the driver
      !! is where both are known. Zero is a value a deck can write, meaning
      !! every pair is solved, so "unset" is spelt as a negative the reader
      !! never lets through from a deck.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "HF", "basis": "sto-3g"', "Energy", &
                      '"fragmentation": {"method": "fmo", "level": 2, '// &
                      '"resdim": 2.5}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, close_enough(config%fmo_resdim, 2.5_dp))
      if (allocated(error)) return

      call write_deck('"method": "HF", "basis": "sto-3g"', "Energy", &
                      '"fragmentation": {"method": "fmo", "level": 2, '// &
                      '"resdim": 0}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, close_enough(config%fmo_resdim, 0.0_dp))
      if (allocated(error)) return

      call write_deck('"method": "HF", "basis": "sto-3g"', "Energy", &
                      '"fragmentation": {"method": "fmo", "level": 2}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%fmo_resdim < 0.0_dp, "silence should leave resdim unset")
      if (allocated(error)) return

      call write_deck('"method": "HF", "basis": "sto-3g"', "Energy", &
                      '"fragmentation": {"method": "fmo", "level": 2, '// &
                      '"resdim": -1.0}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "a negative resdim should be refused")
   end subroutine test_fmo_resdim

   subroutine test_fmo_pieda(error)
      !! `pieda` defaults false, `pieda_hl` defaults unset ("gamess" is the
      !! driver's own default) and `pieda_dispersion` defaults to "none"; all
      !! three are read when given, and an unknown `pieda_hl` or
      !! `pieda_dispersion` spelling is refused by name
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "HF", "basis": "sto-3g"', "Energy", &
                      '"fragmentation": {"method": "fmo", "level": 2}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%fmo_pieda, "pieda should default to off")
      if (allocated(error)) return
      call check(error,.not. allocated(config%fmo_pieda_hl), &
                 "silence should leave pieda_hl unset")
      if (allocated(error)) return
      call check(error, config%fmo_pieda_dispersion == "none", &
                 "pieda_dispersion should default to none")
      if (allocated(error)) return

      call write_deck('"method": "HF", "basis": "sto-3g"', "Energy", &
                      '"fragmentation": {"method": "fmo", "level": 2, "pieda": true}', &
                      "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%fmo_pieda, "pieda: true should reach the config")
      if (allocated(error)) return

      call write_deck('"method": "HF", "basis": "sto-3g"', "Energy", &
                      '"fragmentation": {"method": "fmo", "level": 2, "pieda": true, '// &
                      '"pieda_hl": "projected"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, allocated(config%fmo_pieda_hl), "pieda_hl should be read")
      if (allocated(error)) return
      call check(error, config%fmo_pieda_hl == "projected", &
                 "pieda_hl: projected should reach the config")
      if (allocated(error)) return

      call write_deck('"method": "HF", "basis": "sto-3g"', "Energy", &
                      '"fragmentation": {"method": "fmo", "level": 2, "pieda": true, '// &
                      '"pieda_hl": "wibble"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "an unknown pieda_hl should be refused")
      if (allocated(error)) return
      call check(error, index(parse_error%get_message(), "pieda_hl") > 0, &
                 "the refusal should name the key")
      if (allocated(error)) return

      ! `pieda_dispersion`: spelling only here -- whether `pieda` itself is on
      ! and whether the build has the library are `check_pieda_support`'s
      ! (test_mqc_config_adapter.f90), not the reader's.
      call write_deck('"method": "HF", "basis": "sto-3g"', "Energy", &
                      '"fragmentation": {"method": "fmo", "level": 2, "pieda": true, '// &
                      '"pieda_dispersion": "d4"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%fmo_pieda_dispersion == "d4", &
                 "pieda_dispersion: d4 should reach the config")
      if (allocated(error)) return

      call write_deck('"method": "HF", "basis": "sto-3g"', "Energy", &
                      '"fragmentation": {"method": "fmo", "level": 2, "pieda": true, '// &
                      '"pieda_dispersion": "d3bj"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%fmo_pieda_dispersion == "d3bj", &
                 "pieda_dispersion: d3bj should reach the config")
      if (allocated(error)) return

      call write_deck('"method": "HF", "basis": "sto-3g"', "Energy", &
                      '"fragmentation": {"method": "fmo", "level": 2, "pieda": true, '// &
                      '"pieda_dispersion": "wibble"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "an unknown pieda_dispersion should be refused")
      if (allocated(error)) return
      call check(error, index(parse_error%get_message(), "pieda_dispersion") > 0, &
                 "the refusal should name the key")
   end subroutine test_fmo_pieda

   subroutine test_efmo_rcut_refused(error)
      !! `rcut` at or below zero is refused rather than run
      !!
      !! It is a ratio of a separation to a van der Waals contact, so unlike
      !! FMO's `resppc` -- where negative means "no approximation" -- there is
      !! no reading under which a non-positive value is a request. It would put
      !! every pair in the effective list, which is EFP with in-vacuo monomers
      !! and a different method from the one the deck named.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "HF", "basis": "6-31g"', "Energy", &
                      '"fragmentation": {"method": "efmo", "level": 2, '// &
                      '"rcut": 0.0}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "rcut: 0.0 should be refused")
      if (allocated(error)) return

      call write_deck('"method": "HF", "basis": "6-31g"', "Energy", &
                      '"fragmentation": {"method": "efmo", "level": 2, '// &
                      '"rcut": -1.0}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "a negative rcut should be refused")
   end subroutine test_efmo_rcut_refused

   subroutine test_cutoffs(error)
      !! Named and numeric n-mer keys both land at the right level
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "XTB-GFN2"', "Energy", &
                      '"fragmentation": {"method": "MBE", "level": 3, '// &
                      '"cutoffs": {"dimer": 10.0, "trimer": 8.0}}', "", two_atoms())
      call read_deck(config, parse_error)

      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, allocated(config%fragment_cutoffs), "cutoffs should be allocated")
      if (allocated(error)) return
      call check(error, close_enough(config%fragment_cutoffs(2), 10.0_dp))
      if (allocated(error)) return
      call check(error, close_enough(config%fragment_cutoffs(3), 8.0_dp))
      if (allocated(error)) return
      ! A level nobody gave keeps the sentinel, which downstream reads as
      ! "no cutoff here" -- a zero would screen every tetramer out instead.
      call check(error, config%fragment_cutoffs(4) < 0.0_dp, &
                 "an unspecified level keeps the negative sentinel")
      if (allocated(error)) return

      ! The numeric spelling means the same thing.
      call write_deck('"method": "XTB-GFN2"', "Energy", &
                      '"fragmentation": {"method": "MBE", "level": 3, '// &
                      '"cutoffs": {"2": 10.0, "3": 8.0}}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, close_enough(config%fragment_cutoffs(3), 8.0_dp), &
                 "numeric cutoff keys should reach the same level")
   end subroutine test_cutoffs

   subroutine test_cutoffs_monotonic(error)
      !! A trimer cutoff above the dimer one screens in more trimers than
      !! dimers, which cannot be intended
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "XTB-GFN2"', "Energy", &
                      '"fragmentation": {"method": "MBE", "level": 3, '// &
                      '"cutoffs": {"dimer": 4.0, "trimer": 9.0}}', "", two_atoms())
      call read_deck(config, parse_error)

      call check(error, parse_error%has_error(), &
                 "cutoffs that increase with level should be rejected")
   end subroutine test_cutoffs_monotonic

   subroutine test_global_groups(error)
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "XTB-GFN2"', "Energy", &
                      '"fragmentation": {"method": "MBE", "global_groups": 3}', &
                      "", two_atoms())
      call read_deck(config, parse_error)

      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%global_groups, 3)
   end subroutine test_global_groups

   subroutine test_nodes_per_group(error)
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "XTB-GFN2"', "Energy", &
                      '"fragmentation": {"method": "MBE", "nodes_per_group": 4}', &
                      "", two_atoms())
      call read_deck(config, parse_error)

      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%nodes_per_group, 4)
   end subroutine test_nodes_per_group

   subroutine test_backend_keyword(error)
      !! The root-level `backend` key, and that an unknown one is refused
      !!
      !! Refused rather than defaulted, because a typo that fell back to "auto"
      !! would be a deck asking for one backend and silently getting another --
      !! and the two are independent implementations, so that is a provenance
      !! error, not a preference ignored.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error
      integer :: kind

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, trim(config%backend) == "auto", "the default backend is auto")
      if (allocated(error)) return

      call parse_backend_name("gpu", kind, parse_error)
      call check(error, kind == BACKEND_CUEST, "'gpu' must mean cuEST")
      if (allocated(error)) return
      call parse_backend_name("cpu", kind, parse_error)
      call check(error, kind == BACKEND_CZT, "'cpu' must mean libcint")
      if (allocated(error)) return
      call parse_backend_name("", kind, parse_error)
      call check(error, kind == BACKEND_AUTO, "an empty name must mean auto")
      if (allocated(error)) return

      call parse_error%clear()
      call parse_backend_name("cuda", kind, parse_error)
      call check(error, parse_error%has_error(), &
                 "an unknown backend name must be refused, not defaulted")
   end subroutine test_backend_keyword

   subroutine test_gpu_keyword(error)
      !! `system.gpu`, and that a GPU this build cannot give is refused at read time
      !!
      !! The refusal has to happen while the deck is still a deck. Left to the
      !! calculation it would arrive once per fragment, after fragmentation, from
      !! a bridge that computes nothing -- which is a much longer way round to
      !! the same sentence.
      !!
      !! Written to hold on either build. Whether a GPU can be had is a property
      !! of what linked, so the test asks the same question the reader does
      !! rather than assuming an answer.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      ! Absent: the backend request is left alone.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%gpu_set, "an absent system.gpu must not be 'seen'")
      if (allocated(error)) return
      call check(error, trim(config%backend) == "auto", "an absent system.gpu leaves auto")
      if (allocated(error)) return

      ! False: the CPU, named, on any build.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", &
                      '"gpu": false', two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, trim(config%backend) == "libcint", &
                 "system.gpu false must pin the CPU backend")
      if (allocated(error)) return

      ! True: honoured where cuEST is built, refused where it is not.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", &
                      '"gpu": true', two_atoms())
      call read_deck(config, parse_error)
      if (cuest_backend_available()) then
         call check(error,.not. parse_error%has_error(), parse_error%get_message())
         if (allocated(error)) return
         call check(error, trim(config%backend) == "cuest", &
                    "system.gpu true must ask for cuEST")
      else
         call check(error, parse_error%has_error(), &
                    "system.gpu true must be refused on a build without cuEST")
      end if
      if (allocated(error)) return

      ! A method with no GPU implementation is refused too. On a build without
      ! cuEST the missing backend is what stops it first; either way the deck
      ! does not run, which is the property being fixed here.
      call write_deck('"method": "gfn2"', "Energy", "", '"gpu": true', two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "system.gpu true must be refused for a method cuEST cannot run")
   end subroutine test_gpu_keyword

   subroutine test_gpu_conflict(error)
      !! `system.gpu` and `backend` naming different things is refused
      !!
      !! Refused rather than given a precedence rule: they are two spellings of
      !! one choice, and a deck that says both while meaning opposite things has
      !! no reading that is not a guess. Agreeing is fine -- redundant, not
      !! contradictory.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", &
                      '"gpu": true', two_atoms(), root='"backend": "cpu"')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "system.gpu true beside backend 'cpu' must be refused")
      if (allocated(error)) return

      ! The other direction, and on a build without cuEST it must still be the
      ! disagreement that is reported rather than the missing backend.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", &
                      '"gpu": false', two_atoms(), root='"backend": "gpu"')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "system.gpu false beside backend 'gpu' must be refused")
      if (allocated(error)) return
      call check(error, index(parse_error%get_message(), "disagree") > 0, &
                 "the message must name the disagreement: "//parse_error%get_message())
      if (allocated(error)) return

      ! Agreeing is not a conflict.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", &
                      '"gpu": false', two_atoms(), root='"backend": "cpu"')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
   end subroutine test_gpu_conflict

   subroutine test_cuest_methods(error)
      !! Which methods cuEST is allowed to be asked for
      !!
      !! An allow-list, so a method added later is CPU-only until someone writes
      !! it on the GPU. Checked here because it is the half of the GPU gate a
      !! build without cuEST cannot exercise through a deck -- the missing
      !! backend stops those decks first.
      type(error_type), allocatable, intent(out) :: error

      call check(error, method_runs_on_cuest(METHOD_TYPE_HF), "cuEST runs Hartree-Fock")
      if (allocated(error)) return
      call check(error, method_runs_on_cuest(METHOD_TYPE_DFT), "cuEST runs Kohn-Sham")
      if (allocated(error)) return
      call check(error,.not. method_runs_on_cuest(METHOD_TYPE_MP2), &
                 "MP2 has no cuEST implementation")
      if (allocated(error)) return
      call check(error,.not. method_runs_on_cuest(METHOD_TYPE_CCSD_T), &
                 "CCSD(T) has no cuEST implementation")
      if (allocated(error)) return
      call check(error,.not. method_runs_on_cuest(METHOD_TYPE_GFN2), &
                 "the semi-empirical methods never reach cuEST")
   end subroutine test_cuest_methods

   subroutine test_pcm_keywords(error)
      !! keywords.pcm, and that the block's presence is what switches it on
      !!
      !! There is no `enabled` flag inside the block on purpose: a deck that names
      !! a dielectric wants solvent, and a separate switch would let the two
      !! disagree. So an absent block must leave the calculation in the gas phase
      !! and a present one must turn the continuum on, which is the pair below.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "dft", "functional": "pbe0", "basis": "sto-3g"', &
                      "Energy", '"pcm": {"dielectric": 78.39, "angular_points": 302, '// &
                      '"radii_scale": 1.1, "max_iter": 50}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%pcm_enabled, "naming the block must enable the continuum")
      if (allocated(error)) return
      call check(error, abs(config%pcm_dielectric - 78.39_dp) < 1.0e-10_dp)
      if (allocated(error)) return
      call check(error, config%pcm_angular_points, 302)
      if (allocated(error)) return
      call check(error, abs(config%pcm_radii_scale - 1.1_dp) < 1.0e-10_dp)
      if (allocated(error)) return
      call check(error, config%pcm_max_iter, 50)
      if (allocated(error)) return
      ! Untouched keys keep their defaults rather than being zeroed.
      call check(error, abs(config%pcm_zeta - 2.0_dp) < 1.0e-10_dp, &
                 "an unmentioned key must keep its default")
      if (allocated(error)) return

      ! And no block at all is the gas phase.
      call write_deck('"method": "dft", "functional": "pbe0", "basis": "sto-3g"', &
                      "Energy", '"dft": {"grid_level": 3}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%pcm_enabled, &
                 "without the block the calculation must stay in the gas phase")
   end subroutine test_pcm_keywords

   subroutine test_intrinsic_orbitals(error)
      !! properties.intrinsic_orbitals: the object is the request, the
      !! exponent defaults to four, and only two and four are functionals
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"intrinsic_orbitals": {}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%intrinsic_orbitals, "naming the object must request them")
      if (allocated(error)) return
      call check(error, config%intrinsic_exponent, 4)
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"intrinsic_orbitals": {"exponent": 2}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%intrinsic_exponent, 2)
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"intrinsic_orbitals": {"exponent": 3}}')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "an exponent of three must be refused")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%intrinsic_orbitals, "absent, it must stay off")
   end subroutine test_intrinsic_orbitals

   subroutine test_natural_orbitals(error)
      !! properties.natural_orbitals: the object is the request
      !!
      !! It takes no settings, so presence switches it on, absence leaves it
      !! off, and a key inside it is a typo the schema must stop.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"natural_orbitals": {}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%natural_orbitals, "naming the object must request them")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%natural_orbitals, "absent, it must stay off")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"natural_orbitals": {"threshold": 0.02}}')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "an unknown key inside it must be refused")
      if (allocated(error)) return

      ! `properties.density`: which density the charges and bond orders use.
      call write_deck('"method": "ri-mp2", "basis": "sto-3g", "aux_basis": "cc-pvdz-rifit"', &
                      "Energy", "", "", two_atoms(), &
                      '"properties": {"density": "Relaxed", "charges": {}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, trim(config%properties_density), "relaxed")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"charges": {}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, trim(config%properties_density), "scf", &
                 "unnamed, the reference density must stay the default")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"density": "unrelaxed", "charges": {}}')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "an unknown density must be refused")
   end subroutine test_natural_orbitals

   subroutine test_pcm_correlation(error)
      !! keywords.pcm.correlation: read, case-folded, defaulted, and refused
      !!
      !! The scheme decides which density the solvent answers, so a spelling
      !! the reader does not know must stop the deck rather than fall back to
      !! one of the two energies.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "ri-mp2", "basis": "sto-3g", "aux_basis": "cc-pvdz-rifit"', &
                      "Energy", '"pcm": {"dielectric": 78.39, "correlation": "PTD"}', "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, trim(config%pcm_correlation), "ptd")
      if (allocated(error)) return

      call write_deck('"method": "ri-mp2", "basis": "sto-3g", "aux_basis": "cc-pvdz-rifit"', &
                      "Energy", '"pcm": {"dielectric": 78.39, "correlation": "pte"}', "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, trim(config%pcm_correlation), "pte")
      if (allocated(error)) return

      ! Unnamed, it is "none": the combination stays refused downstream.
      call write_deck('"method": "ri-mp2", "basis": "sto-3g", "aux_basis": "cc-pvdz-rifit"', &
                      "Energy", '"pcm": {"dielectric": 78.39}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, trim(config%pcm_correlation), "none")
      if (allocated(error)) return

      call write_deck('"method": "ri-mp2", "basis": "sto-3g", "aux_basis": "cc-pvdz-rifit"', &
                      "Energy", '"pcm": {"dielectric": 78.39, "correlation": "pted"}', "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a scheme that is not implemented must be refused by the reader")
   end subroutine test_pcm_correlation

   subroutine test_local_correlation(error)
      !! keywords.correlation.local: the named sets, and a value beside one
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      character(len=*), parameter :: MODEL = &
                                     '"method": "DLPNO-MP2", "basis": "sto-3g", '// &
                                     '"aux_basis": "cc-pvdz-rifit"'

      ! The method name is enough, and brings the default thresholds.
      call write_deck(MODEL, "Energy", "", "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%corr_local%enabled, "dlpno-mp2 should turn the local treatment on")
      if (allocated(error)) return
      call check(error, config%corr_density_fitting, "dlpno-mp2 should fit its integrals")
      if (allocated(error)) return
      call check(error, config%corr_local%pno_threshold, 1.0e-8_dp)
      if (allocated(error)) return
      call check(error, trim(config%corr_local%localization), "boys")
      if (allocated(error)) return

      call write_deck(MODEL, "Energy", '"correlation": {"local": {"accuracy": "Tight", '// &
                      '"localization": "IBO", "domain_threshold": 0.25, "pair_threshold": 0.5, '// &
                      '"pair_overlap_threshold": 0.75, "fitting_threshold": 0.125, '// &
                      '"fock_threshold": 0.0625, "integral_threshold": 0.03125, '// &
                      '"convergence": 0.015625, "max_iter": 17}}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      associate (local => config%corr_local)
         call check(error, local%pno_threshold, 1.0e-9_dp, "the named set should fill the rest")
         if (allocated(error)) return
         call check(error, trim(local%localization), "ibo")
         if (allocated(error)) return
         call check(error, local%domain_threshold, 0.25_dp)
         if (allocated(error)) return
         call check(error, local%pair_threshold, 0.5_dp)
         if (allocated(error)) return
         call check(error, local%pair_overlap_threshold, 0.75_dp)
         if (allocated(error)) return
         call check(error, local%fitting_threshold, 0.125_dp)
         if (allocated(error)) return
         call check(error, local%fock_threshold, 0.0625_dp)
         if (allocated(error)) return
         call check(error, local%integral_threshold, 0.03125_dp)
         if (allocated(error)) return
         call check(error, local%convergence, 0.015625_dp)
         if (allocated(error)) return
         call check(error, local%max_iter, 17)
         if (allocated(error)) return
      end associate

      ! A density functional has no local spelling; the block is the request.
      call write_deck('"method": "dft", "functional": "b2plyp", "basis": "sto-3g", '// &
                      '"aux_basis": "cc-pvdz-rifit"', "Energy", '"correlation": {"local": {}}', &
                      "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%corr_local%enabled, "the block should turn it on for a functional")
   end subroutine test_local_correlation

   subroutine test_local_refusals(error)
      !! A local block that cannot mean what it says stops the deck, by key
      type(error_type), allocatable, intent(out) :: error

      call refused('"method": "ri-mp2"', '{"local": {}}', "dlpno-mp2")
      if (allocated(error)) return
      call refused('"method": "dlpno-mp2"', '{"density_fitting": false}', "density_fitting")
      if (allocated(error)) return
      call refused('"method": "dlpno-mp2"', '{"local": {"accuracy": "good"}}', "accuracy")
      if (allocated(error)) return
      call refused('"method": "dlpno-mp2"', '{"local": {"localization": "pipek-mezey"}}', &
                   "localization")
      if (allocated(error)) return
      call refused('"method": "dlpno-mp2"', '{"local": {"localization": "er"}}', "localization")
      if (allocated(error)) return
      call refused('"method": "dlpno-mp2"', '{"local": {"pno_threshold": -1e-8}}', &
                   "pno_threshold")
      if (allocated(error)) return
      ! A null arrives as NaN, which compares false with everything.
      call refused('"method": "dlpno-mp2"', '{"local": {"pno_threshold": null}}', &
                   "pno_threshold")
      if (allocated(error)) return
      call refused('"method": "dlpno-mp2"', '{"local": {"max_iter": 0}}', "max_iter")
      if (allocated(error)) return
      call refused('"method": "dlpno-mp2"', '{"local": {"tcutpno": 1e-8}}', "tcutpno")
      if (allocated(error)) return
      ! Presence is the request, so a scalar would be read as one.
      call refused('"method": "dlpno-mp2"', '{"local": "tight"}', "must be an object")
      if (allocated(error)) return
      call refused('"method": "dft", "functional": "b2plyp"', '{"local": false}', &
                   "must be an object")

   contains

      subroutine refused(method, block, says)
         !! The deck is refused, and the message names what was wrong
         character(len=*), intent(in) :: method, block, says

         type(mqc_config_t) :: config
         type(error_t) :: parse_error

         call write_deck(method//', "basis": "sto-3g", "aux_basis": "cc-pvdz-rifit"', "Energy", &
                         '"correlation": '//block, "", two_atoms())
         call read_deck(config, parse_error)
         call check(error, parse_error%has_error(), method//" with "//block//" should be refused")
         if (allocated(error)) return
         call check(error, index(parse_error%get_message(), says) > 0, &
                    "the refusal should name "//says//": "//parse_error%get_message())
      end subroutine refused

   end subroutine test_local_refusals

   subroutine test_correlation_basis(error)
      !! keywords.correlation.aux_basis: its own set, refused where none fits with it
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "ri-mp2", "basis": "sto-3g", '// &
                      '"aux_basis": "def2-universal-jkfit"', "Energy", &
                      '"scf": {"density_fitting": true}, '// &
                      '"correlation": {"aux_basis": "cc-pvdz-rifit"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%corr_aux_basis, "cc-pvdz-rifit")
      if (allocated(error)) return
      call check(error, config%aux_basis, "def2-universal-jkfit")
      if (allocated(error)) return

      call write_deck('"method": "mp2", "basis": "sto-3g"', "Energy", &
                      '"correlation": {"aux_basis": "cc-pvdz-rifit"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a fitting set for a calculation that fits nothing should be refused")
   end subroutine test_correlation_basis

   subroutine test_spin_scaling(error)
      !! keywords.correlation.scs brings its factors, whatever the method is called
      type(error_type), allocatable, intent(out) :: error

      call factors('"scs": true', 1.0_dp/3.0_dp, 1.2_dp, "the key alone")
      if (allocated(error)) return
      call factors('"scs": true, "scs_ss": 0.0, "scs_os": 1.3', 0.0_dp, 1.3_dp, &
                   "the factors given")

   contains

      subroutine factors(block, ss, os, what)
         !! The two factors a `ri-mp2` deck ends up with
         character(len=*), intent(in) :: block, what
         real(dp), intent(in) :: ss, os

         type(mqc_config_t) :: config
         type(error_t) :: parse_error

         call write_deck('"method": "ri-mp2", "basis": "sto-3g", "aux_basis": "cc-pvdz-rifit"', &
                         "Energy", '"correlation": {'//block//'}', "", two_atoms())
         call read_deck(config, parse_error)
         call check(error,.not. parse_error%has_error(), parse_error%get_message())
         if (allocated(error)) return
         call check(error, config%corr_scs, what//": scaling should be on")
         if (allocated(error)) return
         call check(error, config%corr_scs_ss, ss, what//": same-spin factor")
         if (allocated(error)) return
         call check(error, config%corr_scs_os, os, what//": opposite-spin factor")
      end subroutine factors

   end subroutine test_spin_scaling

   subroutine test_terco_keeps_pcm(error)
      !! A continuum asked of terco reaches the driver
      !!
      !! The terco driver forwards `keywords.pcm` with the CPU backend's own
      !! cavity radii. The only refusal left for a terco deck is the build's
      !! own, so a binary without terco may still turn the deck down, but never
      !! for the continuum. The same deck on the CPU must read as well.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "dft", "functional": "pbe0", "basis": "sto-3g"', &
                      "Energy", '"pcm": {"dielectric": 78.39}', "", two_atoms(), &
                      root='"backend": "terco"')
      call read_deck(config, parse_error)
      if (parse_error%has_error()) then
         call check(error, index(parse_error%get_message(), "keywords.pcm") == 0, &
                    "terco with keywords.pcm must not be refused for the continuum: "// &
                    parse_error%get_message())
         if (allocated(error)) return
      else
         call check(error, config%pcm_enabled, "terco must keep the continuum")
         if (allocated(error)) return
      end if

      call write_deck('"method": "dft", "functional": "pbe0", "basis": "sto-3g"', &
                      "Energy", '"pcm": {"dielectric": 78.39}', "", two_atoms(), &
                      root='"backend": "cpu"')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%pcm_enabled, "the CPU backend must keep the continuum")
   end subroutine test_terco_keeps_pcm

   subroutine test_dft_keywords(error)
      !! keywords.dft, and that explicit counts take the level out of charge
      !!
      !! The two ways of asking for a grid are exclusive: a level picks per-element
      !! counts from the standard tables, and explicit counts override it for every
      !! atom. Supplying counts has to switch the level off, or a run would report
      !! one grid and integrate on another -- which is what it used to do.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "dft", "functional": "b3lyp", "basis": "sto-3g"', &
                      "Energy", '"dft": {"grid_level": 5}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%dft_grid_level, 5)
      if (allocated(error)) return
      ! Absent counts stay negative, which is how the adapter knows the level is
      ! the thing that was asked for.
      call check(error, config%dft_radial_points < 0, "absent radial_points stays unset")
      if (allocated(error)) return

      call write_deck('"method": "dft", "functional": "pbe", "basis": "sto-3g"', &
                      "Energy", '"dft": {"radial_points": 99, "angular_points": 590}', &
                      "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%dft_radial_points, 99)
      if (allocated(error)) return
      call check(error, config%dft_angular_points, 590)
      if (allocated(error)) return

      ! Off when absent, as in PySCF, and an explicit value read as given.
      call check(error, config%dft_small_rho_cutoff == 0.0_dp, &
                 "small_rho_cutoff defaults to off, as PySCF's does")
      if (allocated(error)) return
      call write_deck('"method": "dft", "functional": "pbe", "basis": "sto-3g"', &
                      "Energy", '"dft": {"small_rho_cutoff": 1.0e-7}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, abs(config%dft_small_rho_cutoff - 1.0e-7_dp) < 1.0e-20_dp, &
                 "an explicit cutoff is read as given")
   end subroutine test_dft_keywords

   subroutine test_dft_dispersion(error)
      !! `keywords.dft.dispersion`: the name, the boolean off, and the refusals
      !!
      !! The key was unreachable from a deck until this: `dft_config_t` carried
      !! the two fields and the schema's allow-list did not carry the key, so
      !! every deck naming it was rejected by the validator before the reader
      !! saw it. The first case here is what makes that not true again.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "dft", "functional": "b3lyp", "basis": "sto-3g"', &
                      "Energy", '"dft": {"dispersion": "d3bj"}', "", two_atoms())
      call read_deck(config, parse_error)
      if (dispersion_available()) then
         call check(error,.not. parse_error%has_error(), parse_error%get_message())
         if (allocated(error)) return
         call check(error, config%dft_dispersion, "naming a correction must switch it on")
         if (allocated(error)) return
         call check(error, trim(config%dft_dispersion_type), "d3bj")
         if (allocated(error)) return
      else
         ! A build with no dispersion library refuses the deck here, before a
         ! basis or a geometry is built, and names the flag that would fix it.
         call check(error, parse_error%has_error(), &
                    "a build without s-dftd3 must refuse the keyword, not ignore it")
         if (allocated(error)) return
         call check(error, index(parse_error%get_message(), "MQC_ENABLE_DFTD3") > 0, &
                    "the refusal must name the option that would fix it")
         if (allocated(error)) return
      end if

      ! Absent is off, which is what every existing DFT deck relies on.
      call write_deck('"method": "dft", "functional": "b3lyp", "basis": "sto-3g"', &
                      "Energy", '"dft": {"grid_level": 3}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%dft_dispersion, &
                 "a deck that does not name dispersion must not get any")
      if (allocated(error)) return

      ! The boolean form, which is the natural way to write "none".
      call write_deck('"method": "dft", "functional": "b3lyp", "basis": "sto-3g"', &
                      "Energy", '"dft": {"dispersion": false}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%dft_dispersion, "`false` must switch it off")
      if (allocated(error)) return

      ! `true` is refused rather than defaulted: D3(BJ) and D3(0) are different
      ! numbers for the same functional, and nothing downstream could tell which
      ! was meant.
      call write_deck('"method": "dft", "functional": "b3lyp", "basis": "sto-3g"', &
                      "Energy", '"dft": {"dispersion": true}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "`true` does not name a correction and must be refused")
      if (allocated(error)) return

      call write_deck('"method": "dft", "functional": "b3lyp", "basis": "sto-3g"', &
                      "Energy", '"dft": {"dispersion": "d3"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "an unwired correction must be refused, not silently accepted")
      if (allocated(error)) return

      ! "d4" is a second correction from a second library behind a second
      ! option, so the same deck is accepted or refused by a different fact
      ! about the build than "d3bj" is -- and the refusal has to name the D4
      ! option, not the D3 one.
      call write_deck('"method": "dft", "functional": "b3lyp", "basis": "sto-3g"', &
                      "Energy", '"dft": {"dispersion": "d4"}', "", two_atoms())
      call read_deck(config, parse_error)
      if (dispersion_d4_available()) then
         call check(error,.not. parse_error%has_error(), parse_error%get_message())
         if (allocated(error)) return
         call check(error, config%dft_dispersion, "naming a correction must switch it on")
         if (allocated(error)) return
         call check(error, trim(config%dft_dispersion_type), "d4")
      else
         call check(error, parse_error%has_error(), &
                    "a build without dftd4 must refuse the keyword, not ignore it")
         if (allocated(error)) return
         call check(error, index(parse_error%get_message(), "MQC_ENABLE_DFTD4") > 0, &
                    "a refused D4 deck must name MQC_ENABLE_DFTD4 and not MQC_ENABLE_DFTD3")
      end if
   end subroutine test_dft_dispersion

   subroutine test_cc_spin_adapted(error)
      !! `keywords.cc.spin_adapted`, and that its default is on
      !!
      !! The default is the whole point of the case. Both formulations are exact
      !! for the closed-shell reference coupled cluster supports and agree to
      !! machine precision, so nothing in a deck's output would reveal which one
      !! ran -- only the time and the memory would move. A default flipped by
      !! accident is therefore a silent change of what every CCSD deck does.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      ! Absent: spin-adapted, which is the faster and smaller of the two.
      call write_deck('"method": "ccsd", "basis": "sto-3g"', "Energy", "", "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%cc_spin_adapted, &
                 "coupled cluster must default to the spin-adapted formulation")
      if (allocated(error)) return

      ! Named false: the spin-orbital path, which is what a doubtful number is
      ! checked against.
      call write_deck('"method": "ccsd", "basis": "sto-3g"', "Energy", &
                      '"cc": {"spin_adapted": false}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%cc_spin_adapted, &
                 "keywords.cc.spin_adapted false was not read")
      if (allocated(error)) return

      ! And the allow-list is what let it through, not a validator that is off.
      call write_deck('"method": "ccsd", "basis": "sto-3g"', "Energy", &
                      '"cc": {"spin_adapated": false}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a misspelled cc key was accepted")
   end subroutine test_cc_spin_adapted

   subroutine test_cc_keywords(error)
      !! keywords.cc, and that "triples" records whether it was named
      !!
      !! The presence flag is the part worth testing. The triples default comes
      !! from the method name rather than from the field's initialiser -- "ccsd"
      !! and "ccsd(t)" being separate method types -- so a deck writing
      !! `"triples": false` has to be distinguishable from one that said nothing,
      !! or the name could never be overridden downward.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "ccsd(t)", "basis": "sto-3g"', "Energy", &
                      '"cc": {"maxiter": 40, "tolerance": 1.0e-10, '// &
                      '"triples": false, "diis": false, "diis_size": 4}', &
                      "", two_atoms())
      call read_deck(config, parse_error)

      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%cc_maxiter, 40)
      if (allocated(error)) return
      call check(error, close_enough(config%cc_tolerance, 1.0e-10_dp))
      if (allocated(error)) return
      call check(error, config%cc_diis, .false., "cc.diis should be settable")
      if (allocated(error)) return
      call check(error, config%cc_diis_size, 4)
      if (allocated(error)) return
      call check(error, config%cc_triples, .false., "an explicit triples:false is read")
      if (allocated(error)) return
      call check(error, config%cc_triples_set, .true., &
                 "naming triples must be recorded as named")
      if (allocated(error)) return

      ! Absent, so the method name decides and the adapter must not be overridden.
      call write_deck('"method": "ccsd(t)", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%cc_triples_set, .false., &
                 "an absent triples key must not read as named")
      if (allocated(error)) return
      call check(error, config%cc_maxiter, 100, "cc.maxiter keeps its default")
   end subroutine test_cc_keywords

   subroutine test_excited_states(error)
      !! `keywords.excited_states`: every key, the defaults, and the two refusals
      !!
      !! The absent-block case is the one that matters most. Layer 1 is
      !! plumbing with no physics behind it, and its whole contract is that a
      !! deck saying nothing runs exactly the calculation it ran before -- which
      !! here means `n_states` staying at zero, because that is the flag every
      !! layer above tests.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      ! Every key named at once, none of them at its default.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"excited_states": {"n_states": 6, "method": "TDA", '// &
                      '"spin": "Both", "tolerance": 1.0e-7, "max_iter": 40, '// &
                      '"max_subspace": 120, "batch": 5, "spin_orbit": "SOMF"}', "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%excited_n_states, 6)
      if (allocated(error)) return
      ! Stored lowercased, so a downstream `select case` needs no second table.
      call check(error, trim(config%excited_method) == "tda", &
                 "excited_states.method must be stored lowercased")
      if (allocated(error)) return
      call check(error, trim(config%excited_spin) == "both", &
                 "excited_states.spin must be stored lowercased")
      if (allocated(error)) return
      call check(error, config%excited_spin_set, "a deck that wrote the spin key "// &
                 "must be recorded as having written it")
      if (allocated(error)) return
      call check(error, close_enough(config%excited_tolerance, 1.0e-7_dp))
      if (allocated(error)) return
      call check(error, config%excited_max_iter, 40)
      if (allocated(error)) return
      call check(error, config%excited_max_subspace, 120)
      if (allocated(error)) return
      call check(error, config%excited_batch, 5)
      if (allocated(error)) return
      call check(error, trim(config%excited_spin_orbit) == "somf", &
                 "excited_states.spin_orbit must be stored lowercased")
      if (allocated(error)) return

      ! A key not named keeps its default rather than whatever the previous
      ! deck left behind: `optional_*` writes only where the key exists.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"excited_states": {"n_states": 3}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%excited_n_states, 3)
      if (allocated(error)) return
      call check(error, trim(config%excited_method) == "rpa", &
                 "the full response problem is the default")
      if (allocated(error)) return
      call check(error, trim(config%excited_spin) == "singlet", &
                 "singlets are the default")
      if (allocated(error)) return
      ! The default and an explicit `"spin": "singlet"` are the same word and
      ! not the same request: an unrestricted reference refuses the second and
      ! answers the first, and this flag is the only thing that tells them
      ! apart once the reader has run.
      call check(error,.not. config%excited_spin_set, "a deck that named no spin "// &
                 "must not be recorded as having named one")
      if (allocated(error)) return
      call check(error, close_enough(config%excited_tolerance, DEFAULT_EXCITED_TOL))
      if (allocated(error)) return
      call check(error, config%excited_max_iter, DEFAULT_EXCITED_MAX_ITER)
      if (allocated(error)) return
      call check(error, config%excited_max_subspace, 0, &
                 "zero is how the deck leaves the subspace to the solver")
      if (allocated(error)) return
      call check(error, config%excited_batch, DEFAULT_RESPONSE_BATCH)
      if (allocated(error)) return
      call check(error, trim(config%excited_spin_orbit) == "none", &
                 "no spin-orbit coupling is the default")
      if (allocated(error)) return

      ! The block absent entirely: off, which is what leaves every existing
      ! calculation unchanged.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%excited_n_states, 0, &
                 "a deck with no excited_states block must ask for no roots")
      if (allocated(error)) return

      ! A misspelled method is refused rather than resolved, for the reason
      ! `read_efp_response` gives: TDA and RPA are different numbers.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"excited_states": {"n_states": 3, "method": "casida"}', "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "an unknown excited_states.method was accepted")
      if (allocated(error)) return

      ! An operator that does not exist is refused, not replaced by the
      ! mean field: the three give couplings tens of percent apart.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"excited_states": {"n_states": 3, "method": "tda", '// &
                      '"spin": "both", "spin_orbit": "breit-pauli"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "an unknown excited_states.spin_orbit was accepted")
      if (allocated(error)) return

      ! A coupling between excited states with no excited states asked for:
      ! the block would not run, and the deck would finish without couplings.
      call parse_error%clear()
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"excited_states": {"spin_orbit": "somf"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, index(parse_error%get_message(), "n_states") > 0, &
                 "spin_orbit without n_states should be refused by name: "// &
                 parse_error%get_message())
      if (allocated(error)) return
      call parse_error%clear()

      ! Spin-flip is a third method. Its roots are not chosen by spin, so
      ! the unset `spin` must not keep the word that means a closed shell's
      ! singlets: it is what the log and the output section print.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"excited_states": {"n_states": 3, "method": "SF-TDA"}', "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, trim(config%excited_method) == "sf-tda", &
                 "excited_states.method 'sf-tda' was not read, or not lowercased")
      if (allocated(error)) return
      call check(error, trim(config%excited_spin) == "spin-flip" &
                 .and. .not. config%excited_spin_set, &
                 "a spin-flip request kept 'singlet' as its spin")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"excited_states": {"n_states": 3, "spin": "quintet"}', "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "an unknown excited_states.spin was accepted")
      if (allocated(error)) return

      ! And the tolerance floor. Refused rather than clamped: a run reporting
      ! convergence at a threshold the deck never asked for is worse than one
      ! that stops.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"excited_states": {"n_states": 3, "tolerance": 1.0e-12}', "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a tolerance below the floor was accepted")
      if (allocated(error)) return

      ! The three integer keys are refused outside their range too. They were
      ! read straight through, so a batch of zero or a negative iteration
      ! count validated here and went to the backend to be discovered there,
      ! or not at all.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"excited_states": {"n_states": 3, "max_iter": 0}', "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "an excited_states.max_iter of zero was accepted")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"excited_states": {"n_states": 3, "max_subspace": -1}', "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a negative excited_states.max_subspace was accepted")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"excited_states": {"n_states": 3, "batch": 0}', "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "an excited_states.batch of zero was accepted")
      if (allocated(error)) return

      ! Zero max_subspace is the documented "take the solver's rule", so it
      ! stays allowed -- the refusal above is strictly negative.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"excited_states": {"n_states": 3, "max_subspace": 0}', "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return

      ! The floor itself is allowed; the refusal is strictly below it.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"excited_states": {"n_states": 3, "tolerance": 1.0e-8}', "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return

      ! A negative root count is not "off"; zero is. Refused so the two cannot
      ! be confused by a deck generator that subtracts.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"excited_states": {"n_states": -1}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a negative root count was accepted")
   end subroutine test_excited_states

   subroutine test_excited_states_run_gate(error)
      !! An excited-state block is allowed only where the spectrum is read
      !!
      !! The solve sits on the converged orbitals of an SCF, and every driver
      !! reaches the same SCF. A finite-difference Hessian would run a full
      !! Davidson per displacement and throw every root away, because only the
      !! unfragmented workflow copies a spectrum out of the result; a
      !! fragmented run would do the same once per fragment. Both are refused
      !! by name at read time, so the cost is never paid.
      !!
      !! The energy cases here are the other half of the contract: the gate
      !! must not refuse the one run that does read the roots, and must not
      !! fire at all on a deck asking for no roots.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      ! The case the gate exists for.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Hessian", &
                      '"excited_states": {"n_states": 3, "method": "tda"}', "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error, refused_for_excited_states(parse_error), &
                 "a Hessian deck carrying an excited-state block was accepted")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "sto-3g"', "Gradient", &
                      '"excited_states": {"n_states": 3, "method": "tda"}', "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error, refused_for_excited_states(parse_error), &
                 "a gradient deck carrying an excited-state block was accepted")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "sto-3g"', "Optimize", &
                      '"excited_states": {"n_states": 3, "method": "tda"}', "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error, refused_for_excited_states(parse_error), &
                 "an optimization deck carrying an excited-state block was accepted")
      if (allocated(error)) return

      ! Fragmented: declared fragments and an expansion over them.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"excited_states": {"n_states": 3, "method": "tda"}, '// &
                      '"fragmentation": {"method": "MBE", "level": 2}', "", &
                      '"symbols": ["H", "H", "H", "H"], '// &
                      '"geometry": [0,0,0, 0.7,0,0, 4,0,0, 4.7,0,0], '// &
                      '"molecular_charge": 0, "molecular_multiplicity": 1, '// &
                      '"fragments": [[0, 1], [2, 3]]')
      call read_deck(config, parse_error)
      call check(error, refused_for_excited_states(parse_error), &
                 "a fragmented deck carrying an excited-state block was accepted")
      if (allocated(error)) return

      ! And the run that does read the spectrum.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"excited_states": {"n_states": 3, "method": "tda"}', "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%excited_n_states, 3)
      if (allocated(error)) return

      ! No roots asked for: the gate has nothing to say, whatever the driver.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Hessian", &
                      '"excited_states": {"n_states": 0}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
   end subroutine test_excited_states_run_gate

   logical function refused_for_excited_states(parse_error) result(refused)
      !! Whether the read failed, and failed over `keywords.excited_states`
      !!
      !! The message is checked and not only the flag: a deck written to be
      !! refused for one reason can be refused for another -- a driver the
      !! method does not support, say -- and a test reading `has_error` alone
      !! would pass without the gate it is about existing at all.
      type(error_t), intent(in) :: parse_error

      refused = .false.
      if (.not. parse_error%has_error()) return
      refused = index(parse_error%get_message(), "keywords.excited_states") > 0
   end function refused_for_excited_states

   subroutine test_mcscf_keywords(error)
      !! keywords.mcscf, every key of it
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "casscf", "basis": "cc-pvdz"', "Energy", &
                      '"mcscf": {"n_active_electrons": 6, "n_active_orbitals": 6, '// &
                      '"n_inactive_orbitals": 4, "max_macro_iter": 120, '// &
                      '"orbital_convergence": 1.0e-7, "optimize_orbitals": false}', &
                      "", two_atoms())
      call read_deck(config, parse_error)

      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%mcscf_n_active_electrons, 6)
      if (allocated(error)) return
      call check(error, config%mcscf_n_active_orbitals, 6)
      if (allocated(error)) return
      call check(error, config%mcscf_n_inactive_orbitals, 4)
      if (allocated(error)) return
      call check(error, config%mcscf_max_macro_iter, 120)
      if (allocated(error)) return
      call check(error, close_enough(config%mcscf_orbital_convergence, 1.0e-7_dp))
      if (allocated(error)) return
      call check(error, config%mcscf_orbital_convergence_set, &
                 "a named orbital_convergence should be marked as the deck's own")
      if (allocated(error)) return
      ! The keyword must beat the method name, which said "casscf".
      call check(error, config%mcscf_optimize_orbitals, .false., &
                 "an explicit optimize_orbitals:false must override the method name")
      if (allocated(error)) return

      ! Absent, so every field keeps its default and the name decides again.
      call write_deck('"method": "casscf", "basis": "cc-pvdz"', "Energy", "", "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%mcscf_n_active_electrons, 0, &
                 "an unset active space stays unset rather than being guessed")
      if (allocated(error)) return
      call check(error, config%mcscf_n_inactive_orbitals, -1, &
                 "n_inactive_orbitals defaults to 'derive it'")
      if (allocated(error)) return
      call check(error, config%mcscf_max_macro_iter, 100)
      if (allocated(error)) return
      call check(error,.not. config%mcscf_orbital_convergence_set, &
                 "an absent orbital_convergence is not the deck's own")
      if (allocated(error)) return
      call check(error, config%mcscf_optimize_orbitals, .true., &
                 "casscf without the keyword optimises orbitals")
   end subroutine test_mcscf_keywords

   subroutine test_f12(error)
      !! `ri-mp2-f12`, its two keywords, and what stands beside it unsupported
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: MODEL = '"basis": "cc-pvdz-f12", "aux_basis": "aug-cc-pvtz-rifit"'
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "ri-mp2-f12", '//MODEL, "Energy", "", "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%corr_density_fitting, "the method is density fitted")
      if (allocated(error)) return
      call check(error,.not. allocated(config%corr_cabs_basis), "no CABS was named")
      if (allocated(error)) return
      call check(error, close_enough(config%corr_f12_exponent, 1.0_dp), "the default exponent")
      if (allocated(error)) return

      call write_deck('"method": "ri-mp2-f12", '//MODEL, "Energy", &
                      '"correlation": {"cabs_basis": "cc-pvtz-f12-optri", "f12_exponent": 0.9}', &
                      "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%corr_cabs_basis, "cc-pvtz-f12-optri")
      if (allocated(error)) return
      call check(error, close_enough(config%corr_f12_exponent, 0.9_dp), "the named exponent")
      if (allocated(error)) return

      call write_deck('"method": "ri-ccsd(t)-f12", '//MODEL, "Energy", &
                      '"correlation": {"f12_exponent": 0.9}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, close_enough(config%corr_f12_exponent, 0.9_dp), "coupled cluster's too")
      if (allocated(error)) return
      call check(error, trim(config%cc_f12_variant), "(2)")
      if (allocated(error)) return

      call spelled("F12a", "f12a")
      if (allocated(error)) return
      call spelled("f12b", "f12b")
      if (allocated(error)) return
      call spelled("(F12*)", "f12c")
      if (allocated(error)) return
      call spelled("f12c", "f12c")
      if (allocated(error)) return
      call refused('"method": "ri-ccsd-f12", '//MODEL, '"cc": {"f12_variant": "f12d"}', "f12d")
      if (allocated(error)) return
      call refused('"method": "ri-ccsd-f12", '//MODEL, '"cc": {"f12_variant": ["f12a"]}', "a string")
      if (allocated(error)) return
      call refused('"method": "ri-mp2-f12", '//MODEL, '"cc": {"f12_variant": "f12b"}', "'ri-mp2-f12'")
      if (allocated(error)) return

      call refused('"method": "mp2-f12", '//MODEL, "", "ri-mp2-f12")
      if (allocated(error)) return
      call refused('"method": "ccsd(t)-f12", '//MODEL, "", "ri-ccsd(t)-f12")
      if (allocated(error)) return
      call refused('"method": "ri-mp2-f12", "basis": "cc-pvdz-f12"', "", "aux_basis")
      if (allocated(error)) return
      ! The correlation step's own fitting set is enough.
      call write_deck('"method": "ri-mp2-f12", "basis": "cc-pvdz-f12"', "Energy", &
                      '"correlation": {"aux_basis": "aug-cc-pvtz-rifit"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call refused('"method": "ri-mp2-f12", '//MODEL, '"correlation": {"f12_exponent": 0.0}', &
                   "positive")
      if (allocated(error)) return
      call refused('"method": "ri-mp2-f12", '//MODEL, '"correlation": {"scs": true}', "scs")
      if (allocated(error)) return
      call refused('"method": "ri-mp2-f12", '//MODEL, '"correlation": {"scs": true}', "'ri-mp2-f12'")
      if (allocated(error)) return
      call refused('"method": "ri-mp2-f12", '//MODEL, '"correlation": {"density_fitting": false}', &
                   "density_fitting")
      if (allocated(error)) return
      call refused('"method": "ri-mp2", '//MODEL, '"correlation": {"f12_exponent": 0.9}', &
                   "f12_exponent")

   contains

      subroutine refused(model_text, keywords, says)
         !! The deck is refused, by a message that names `says`
         character(len=*), intent(in) :: model_text, keywords, says

         call write_deck(model_text, "Energy", keywords, "", two_atoms())
         call read_deck(config, parse_error)
         call check(error, parse_error%has_error(), "should be refused: "//model_text//keywords)
         if (allocated(error)) return
         call check(error, index(parse_error%get_message(), says) > 0, &
                    "the refusal should name '"//says//"': "//parse_error%get_message())
      end subroutine refused

      subroutine spelled(name, variant)
         !! `keywords.cc.f12_variant` of `name` is read as `variant`
         character(len=*), intent(in) :: name, variant

         call write_deck('"method": "ri-ccsd(t)-f12", '//MODEL, "Energy", &
                         '"cc": {"f12_variant": "'//name//'"}', "", two_atoms())
         call read_deck(config, parse_error)
         call check(error,.not. parse_error%has_error(), parse_error%get_message())
         if (allocated(error)) return
         call check(error, trim(config%cc_f12_variant), variant)
      end subroutine spelled

   end subroutine test_f12

   subroutine test_mcscf_pt2(error)
      !! keywords.mcscf.pt2: NEVPT2 read, every other correction refused by name
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error
      character(len=10), parameter :: REFUSED(6) = &
                                      ["caspt2    ", "rs2       ", "ms-caspt2 ", &
                                       "xms-caspt2", "pc-nevpt2 ", "qd-nevpt2 "]
      integer :: k

      ! Absent: no correction.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"n_active_electrons": 2, "n_active_orbitals": 2}', &
                      "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%mcscf_nevpt2, "pt2 should default to none")
      if (allocated(error)) return

      ! "nevpt2" and its long name, in any case, turn it on.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"n_active_electrons": 2, "n_active_orbitals": 2, '// &
                      '"pt2": "NEVPT2"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%mcscf_nevpt2, "pt2 'NEVPT2' should be read")
      if (allocated(error)) return

      call write_deck('"method": "casci", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"n_active_electrons": 2, "n_active_orbitals": 2, '// &
                      '"pt2": "sc-nevpt2"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%mcscf_nevpt2, "pt2 'sc-nevpt2' should be read")
      if (allocated(error)) return

      ! "none" is explicit off.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"n_active_electrons": 2, "n_active_orbitals": 2, '// &
                      '"pt2": "none"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%mcscf_nevpt2, "pt2 'none' should leave it off")
      if (allocated(error)) return

      ! The corrections that exist elsewhere but not here are refused by name,
      ! never read as SC-NEVPT2: each gives a different number.
      do k = 1, size(REFUSED)
         call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                         '"mcscf": {"n_active_electrons": 2, "n_active_orbitals": 2, '// &
                         '"pt2": "'//trim(REFUSED(k))//'"}', "", two_atoms())
         call read_deck(config, parse_error)
         call check(error, parse_error%has_error(), &
                    "pt2 '"//trim(REFUSED(k))//"' must be refused")
         if (allocated(error)) return
         call check(error, index(parse_error%get_message(), "not implemented") > 0, &
                    "the refusal should say it is not implemented: "// &
                    parse_error%get_message())
         if (allocated(error)) return
      end do

      ! A value nobody knows is refused too.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"n_active_electrons": 2, "n_active_orbitals": 2, '// &
                      '"pt2": "mp2"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "pt2 'mp2' must be refused")
   end subroutine test_mcscf_pt2

   subroutine test_mcscf_state_averaging(error)
      !! keywords.mcscf.n_states and .weights
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      ! Explicit, valid weights.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"n_active_electrons": 2, "n_active_orbitals": 2, '// &
                      '"n_states": 2, "weights": [0.5, 0.5]}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%mcscf_n_states, 2)
      if (allocated(error)) return
      call check(error, allocated(config%mcscf_state_weights), &
                 "explicit weights should be read")
      if (allocated(error)) return
      call check(error, size(config%mcscf_state_weights), 2)
      if (allocated(error)) return
      call check(error, close_enough(config%mcscf_state_weights(1), 0.5_dp))
      if (allocated(error)) return
      call check(error, close_enough(config%mcscf_state_weights(2), 0.5_dp))
      if (allocated(error)) return

      ! n_states without weights defaults to an equal average.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"n_active_electrons": 2, "n_active_orbitals": 2, '// &
                      '"n_states": 4}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, allocated(config%mcscf_state_weights), &
                 "an absent weights key should still default once n_states > 1")
      if (allocated(error)) return
      call check(error, size(config%mcscf_state_weights), 4)
      if (allocated(error)) return
      call check(error, close_enough(config%mcscf_state_weights(3), 0.25_dp))
      if (allocated(error)) return

      ! Absent altogether: n_states = 1, no weights at all -- nothing
      ! downstream reads a single-state weight.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"n_active_electrons": 2, "n_active_orbitals": 2}', &
                      "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%mcscf_n_states, 1)
      if (allocated(error)) return
      call check(error,.not. allocated(config%mcscf_state_weights), &
                 "n_states=1 should leave weights unallocated")
      if (allocated(error)) return

      ! n_states < 1 is refused.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"n_active_electrons": 2, "n_active_orbitals": 2, '// &
                      '"n_states": 0}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "n_states must be at least one")
      if (allocated(error)) return

      ! Wrong number of weights is refused.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"n_active_electrons": 2, "n_active_orbitals": 2, '// &
                      '"n_states": 2, "weights": [0.5, 0.3, 0.2]}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a weights list of the wrong length must be refused")
      if (allocated(error)) return

      ! Weights that do not sum to one are refused.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"n_active_electrons": 2, "n_active_orbitals": 2, '// &
                      '"n_states": 2, "weights": [0.5, 0.4]}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "weights that do not sum to one must be refused")
      if (allocated(error)) return

      ! A negative weight is refused.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"n_active_electrons": 2, "n_active_orbitals": 2, '// &
                      '"n_states": 2, "weights": [1.5, -0.5]}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a negative weight must be refused")
      if (allocated(error)) return

      ! Fragmented: each fragment would average over its own lowest roots,
      ! and a fragment worker does not carry the per-state energies back, so
      ! the combination is refused by name at read time.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"n_active_electrons": 2, "n_active_orbitals": 2, '// &
                      '"n_states": 2}, '// &
                      '"fragmentation": {"method": "MBE", "level": 2}', "", &
                      '"symbols": ["H", "H", "H", "H"], '// &
                      '"geometry": [0,0,0, 0.7,0,0, 4,0,0, 4.7,0,0], '// &
                      '"molecular_charge": 0, "molecular_multiplicity": 1, '// &
                      '"fragments": [[0, 1], [2, 3]]')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a fragmented deck asking for a state average was accepted")
      if (allocated(error)) return
      call check(error, index(parse_error%get_message(), "fragmented") > 0, &
                 "refused, but not for being fragmented: "//parse_error%get_message())
      if (allocated(error)) return

      ! The same fragmented deck with one state is an ordinary CASSCF: the
      ! gate must not fire on it.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"n_active_electrons": 2, "n_active_orbitals": 2, '// &
                      '"n_states": 1}, '// &
                      '"fragmentation": {"method": "MBE", "level": 2}', "", &
                      '"symbols": ["H", "H", "H", "H"], '// &
                      '"geometry": [0,0,0, 0.7,0,0, 4,0,0, 4.7,0,0], '// &
                      '"molecular_charge": 0, "molecular_multiplicity": 1, '// &
                      '"fragments": [[0, 1], [2, 3]]')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return

      ! A Hessian driver is refused at read time: several ranks would
      ! difference the state-averaged gradient where one rank is refused, so
      ! the answer would depend on the launch.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Hessian", &
                      '"mcscf": {"n_active_electrons": 2, "n_active_orbitals": 2, '// &
                      '"n_states": 2}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a state-averaged Hessian deck was accepted")
      if (allocated(error)) return
      call check(error, index(parse_error%get_message(), "Hessian") > 0, &
                 "refused, but not for the driver: "//parse_error%get_message())
      if (allocated(error)) return

      ! The same deck asking for a gradient is the supported path.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Gradient", &
                      '"mcscf": {"n_active_electrons": 2, "n_active_orbitals": 2, '// &
                      '"n_states": 2}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
   end subroutine test_mcscf_state_averaging

   subroutine test_mcscf_gradient_roots(error)
      !! keywords.mcscf.gradient_roots: "all", an explicit list, or absent
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      ! Absent: unallocated, meaning every state.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"n_active_electrons": 2, "n_active_orbitals": 2, '// &
                      '"n_states": 3}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. allocated(config%mcscf_gradient_roots), &
                 "an absent gradient_roots key should stay unallocated")
      if (allocated(error)) return

      ! The string "all" resolves the same way as absent.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"n_active_electrons": 2, "n_active_orbitals": 2, '// &
                      '"n_states": 3, "gradient_roots": "all"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. allocated(config%mcscf_gradient_roots), &
                 "'all' should resolve to unallocated, same as absent")
      if (allocated(error)) return

      ! An explicit list of 1-based roots.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"n_active_electrons": 2, "n_active_orbitals": 2, '// &
                      '"n_states": 3, "gradient_roots": [1, 3]}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, allocated(config%mcscf_gradient_roots), &
                 "an explicit gradient_roots list should be read")
      if (allocated(error)) return
      call check(error, size(config%mcscf_gradient_roots), 2)
      if (allocated(error)) return
      call check(error, config%mcscf_gradient_roots(1), 1)
      if (allocated(error)) return
      call check(error, config%mcscf_gradient_roots(2), 3)
      if (allocated(error)) return

      ! Any other string is refused.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"n_active_electrons": 2, "n_active_orbitals": 2, '// &
                      '"n_states": 3, "gradient_roots": "none"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a string other than 'all' must be refused")
      if (allocated(error)) return

      ! A root outside 1..n_states is refused.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"n_active_electrons": 2, "n_active_orbitals": 2, '// &
                      '"n_states": 3, "gradient_roots": [0, 2]}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "root 0 is out of range (roots are 1-based)")
      if (allocated(error)) return

      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"n_active_electrons": 2, "n_active_orbitals": 2, '// &
                      '"n_states": 3, "gradient_roots": [1, 4]}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "root 4 is out of range when only 3 states are averaged")
      if (allocated(error)) return

      ! A duplicated root is refused.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"n_active_electrons": 2, "n_active_orbitals": 2, '// &
                      '"n_states": 3, "gradient_roots": [1, 1]}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a duplicated root must be refused")
      if (allocated(error)) return

      ! An empty list is refused.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"n_active_electrons": 2, "n_active_orbitals": 2, '// &
                      '"n_states": 3, "gradient_roots": []}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "an empty gradient_roots list must be refused")
   end subroutine test_mcscf_gradient_roots

   subroutine test_mcscf_nac_pairs(error)
      !! keywords.mcscf.nac_pairs: absent, a list of [i, j] pairs, and the
      !! malformed cases the reader refuses
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error
      character(len=*), parameter :: METHOD = '"method": "casscf", "basis": "sto-3g"'
      character(len=*), parameter :: ACTIVE = '"mcscf": {"n_active_electrons": 2, '// &
                                     '"n_active_orbitals": 2, "n_states": 3'

      ! Absent: unallocated, no coupling requested.
      call write_deck(METHOD, "Gradient", ACTIVE//'}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. allocated(config%mcscf_nac_pairs), &
                 "an absent nac_pairs key should stay unallocated")
      if (allocated(error)) return

      ! Two pairs, stored (2, n_pairs).
      call write_deck(METHOD, "Gradient", ACTIVE//', "nac_pairs": [[1, 2], [2, 3]]}', "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, allocated(config%mcscf_nac_pairs), "nac_pairs should be read")
      if (allocated(error)) return
      call check(error, size(config%mcscf_nac_pairs, 2), 2)
      if (allocated(error)) return
      call check(error, config%mcscf_nac_pairs(1, 2), 2)
      if (allocated(error)) return
      call check(error, config%mcscf_nac_pairs(2, 2), 3)
      if (allocated(error)) return

      ! A state outside 1..n_states is refused.
      call write_deck(METHOD, "Gradient", ACTIVE//', "nac_pairs": [[1, 4]]}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "a pair naming state 4 of 3 should be refused")
      if (allocated(error)) return

      ! A state paired with itself is refused.
      call write_deck(METHOD, "Gradient", ACTIVE//', "nac_pairs": [[2, 2]]}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "a pair [2, 2] should be refused")
      if (allocated(error)) return

      ! A pair that is not two numbers is refused.
      call write_deck(METHOD, "Gradient", ACTIVE//', "nac_pairs": [[1, 2, 3]]}', "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "a three-element pair should be refused")
   end subroutine test_mcscf_nac_pairs

   subroutine test_casci_spelling(error)
      !! "casci" and "casscf" are one method type and differ by this boolean
      !!
      !! `parse_method_string` maps both to METHOD_TYPE_MCSCF, so the spelling
      !! is the only place the distinction survives the parse -- the same
      !! situation the "ri-" prefix is in. If this default were lost there would
      !! be no way to ask for a CASCI at all except by writing the keyword.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "casci", "basis": "cc-pvdz"', "Energy", &
                      '"mcscf": {"n_active_electrons": 4, "n_active_orbitals": 4}', &
                      "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%method, METHOD_TYPE_MCSCF, &
                 "casci must parse to the MCSCF method type")
      if (allocated(error)) return
      call check(error, config%mcscf_optimize_orbitals, .false., &
                 "the casci spelling must leave the orbitals fixed")
      if (allocated(error)) return

      ! And the keyword still wins over the name in the other direction.
      call write_deck('"method": "casci", "basis": "cc-pvdz"', "Energy", &
                      '"mcscf": {"n_active_electrons": 4, "n_active_orbitals": 4, '// &
                      '"optimize_orbitals": true}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%mcscf_optimize_orbitals, .true., &
                 "an explicit optimize_orbitals:true must override the casci spelling")
   end subroutine test_casci_spelling

   subroutine test_solvation(error)
      !! Every xTB solvation knob, including the two only .mqc could reach
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "XTB-GFN2"', "Energy", &
                      '"xtb": {"solvent": "water", "solvation_model": "cpcm", '// &
                      '"dielectric": 80.0, "cpcm_nang": 230, "cpcm_rscale": 1.2, '// &
                      '"use_cds": false, "use_shift": false}', "", two_atoms())
      call read_deck(config, parse_error)

      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%solvent, "water")
      if (allocated(error)) return
      call check(error, config%solvation_model, "cpcm")
      if (allocated(error)) return
      call check(error, close_enough(config%dielectric, 80.0_dp))
      if (allocated(error)) return
      call check(error, config%cpcm_nang, 230)
      if (allocated(error)) return
      call check(error, close_enough(config%cpcm_rscale, 1.2_dp))
      if (allocated(error)) return
      call check(error, config%use_cds, .false., "use_cds should be settable from JSON")
      if (allocated(error)) return
      call check(error, config%use_shift, .false., "use_shift should be settable from JSON")
      if (allocated(error)) return

      ! Both default to on, so a deck that says nothing keeps the terms.
      call write_deck('"method": "XTB-GFN2"', "Energy", &
                      '"xtb": {"solvent": "water"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, config%use_cds, .true., "use_cds defaults to true")
      if (allocated(error)) return
      call check(error, config%use_shift, .true., "use_shift defaults to true")
   end subroutine test_solvation

   subroutine test_inline_geometry(error)
      !! symbols + a flat coordinate list, the alternative to an xyz reference
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "XTB-GFN2"', "Energy", "", "", &
                      '"symbols": ["O", "H", "H"], '// &
                      '"geometry": [0.0, 0.0, 0.117, 0.0, 0.757, -0.469, '// &
                      '0.0, -0.757, -0.469], '// &
                      '"molecular_charge": 0, "molecular_multiplicity": 1')
      call read_deck(config, parse_error)

      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%geometry%natoms, 3)
      if (allocated(error)) return
      call check(error, trim(config%geometry%elements(1)), "O")
      if (allocated(error)) return
      call check(error, close_enough(config%geometry%coords(3, 1), 0.117_dp))
      if (allocated(error)) return
      call check(error, close_enough(config%geometry%coords(2, 3), -0.757_dp))
      if (allocated(error)) return

      ! A coordinate list that does not match the symbol count is an error,
      ! not a silently truncated molecule.
      call write_deck('"method": "XTB-GFN2"', "Energy", "", "", &
                      '"symbols": ["O", "H", "H"], "geometry": [0.0, 0.0, 0.1], '// &
                      '"molecular_charge": 0, "molecular_multiplicity": 1')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a short geometry list should be rejected")
   end subroutine test_inline_geometry

   subroutine test_missing_schema(error)
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error
      integer :: unit

      open (newunit=unit, file=DECK, status="replace", action="write")
      write (unit, "(A)") "{"
      write (unit, "(A)") '  "model": {"method": "XTB-GFN2"},'
      write (unit, "(A)") '  "driver": "Energy",'
      write (unit, "(A)") '  "molecules": [{'//two_atoms()//'}]'
      write (unit, "(A)") "}"
      close (unit)

      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "a deck without schema should fail")
   end subroutine test_missing_schema

   subroutine test_missing_molecules(error)
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error
      integer :: unit

      open (newunit=unit, file=DECK, status="replace", action="write")
      write (unit, "(A)") "{"
      write (unit, "(A)") '  "schema": {"name": "mqc-frag", "version": "1.0"},'
      write (unit, "(A)") '  "model": {"method": "XTB-GFN2"},'
      write (unit, "(A)") '  "driver": "Energy"'
      write (unit, "(A)") "}"
      close (unit)

      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "a deck without molecules should fail")
   end subroutine test_missing_molecules

   subroutine test_fragment_potentials(error)
      !! One potential per fragment, and a fragment left quantum by omitting one
      !!
      !! The list is parallel to `fragments`, like the charges and multiplicities
      !! beside it. An entry that is absent or empty leaves that fragment without a
      !! potential, which is not an error: it is how a mixed QM/EFP system is written,
      !! and there is deliberately no second way to declare a fragment.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "XTB-GFN1"', "Energy", "", "", &
                      '"symbols": ["O", "H", "H", "O", "H", "H"], '// &
                      '"geometry": [0,0,0, 0.7,0,0, -0.7,0,0, '// &
                      '3,0,0, 3.7,0,0, 2.3,0,0], '// &
                      '"molecular_charge": 0, "molecular_multiplicity": 1, '// &
                      '"fragments": [[0, 1, 2], [3, 4, 5]], '// &
                      '"fragment_potentials": ["water.efp", ""]')
      call read_deck(config, parse_error)

      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%nfrag, 2)
      if (allocated(error)) return
      call check(error, allocated(config%fragments(1)%potential), &
                 "the first fragment should carry a potential")
      if (allocated(error)) return
      ! Resolved against the deck's own directory, exactly as `xyz` is, so a deck
      ! names the potential beside it and runs from anywhere. The test deck lives in
      ! the working directory, hence the "./".
      call check(error, config%fragments(1)%potential, "./water.efp")
      if (allocated(error)) return
      call check(error,.not. allocated(config%fragments(2)%potential), &
                 "an empty entry should leave the fragment quantum")
   end subroutine test_fragment_potentials

   subroutine test_uniform_system(error)
      !! `uniform_system` lets one potential stand for every fragment
      !!
      !! The point of it is a cluster with thousands of identical fragments, where a
      !! parallel list would be one filename repeated and nothing else. What is checked
      !! here is that the single string reaches every fragment, not just the first.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "XTB-GFN1"', "Energy", "", "", &
                      '"symbols": ["O", "H", "H", "O", "H", "H"], '// &
                      '"geometry": [0,0,0, 0.7,0,0, -0.7,0,0, '// &
                      '3,0,0, 3.7,0,0, 2.3,0,0], '// &
                      '"molecular_charge": 0, "molecular_multiplicity": 1, '// &
                      '"fragments": [[0, 1, 2], [3, 4, 5]], '// &
                      '"uniform_system": true, '// &
                      '"fragment_potentials": "water.efp"')
      call read_deck(config, parse_error)

      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%uniform_system, "uniform_system should be set")
      if (allocated(error)) return
      ! Both resolved against the deck, not just the first -- broadcasting must not
      ! bypass the path handling.
      call check(error, config%fragments(1)%potential, "./water.efp")
      if (allocated(error)) return
      call check(error, config%fragments(2)%potential, "./water.efp")
   end subroutine test_uniform_system

   subroutine test_uniform_rejected(error)
      !! A deck that claims uniformity and does not have it is refused
      !!
      !! `uniform_system` is an assertion about the system, not just a spelling
      !! convenience, so it is checked rather than believed. Fragments of different
      !! sizes cannot all be the same species, and the failure this prevents is the
      !! quiet one: every fragment handed a potential describing a different molecule,
      !! producing an energy rather than an error.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "XTB-GFN1"', "Energy", "", "", &
                      '"symbols": ["O", "H", "H", "O", "H"], '// &
                      '"geometry": [0,0,0, 0.7,0,0, -0.7,0,0, 3,0,0, 3.7,0,0], '// &
                      '"molecular_charge": 0, "molecular_multiplicity": 1, '// &
                      '"fragments": [[0, 1, 2], [3, 4]], '// &
                      '"uniform_system": true, '// &
                      '"fragment_potentials": "water.efp"')
      call read_deck(config, parse_error)

      call check(error, parse_error%has_error(), &
                 "fragments of different sizes cannot be a uniform system")
   end subroutine test_uniform_rejected

   subroutine test_charges_property(error)
      !! `properties.charges`, and that the object is the request
      !!
      !! The shape matters more than the value read. `scheme` is not what asks
      !! for charges -- the object is -- so a deck naming no scheme still gets
      !! them, and a deck with no `charges` object gets none however else it is
      !! configured. Defaulting the scheme downstream instead would leave the
      !! config unable to say which partition a run used, and the report and
      !! the JSON both quote it.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      ! Absent object: no charges, and nothing to echo.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), "")
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. allocated(config%charges_scheme), &
                 "no charges object means no charges")
      if (allocated(error)) return

      ! Empty object: charges, at the documented default.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"charges": {}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, allocated(config%charges_scheme), &
                 "the object alone should ask for charges")
      if (allocated(error)) return
      call check(error, trim(config%charges_scheme), "mulliken", &
                 "and should default to the scheme the schema documents")
      if (allocated(error)) return

      ! Named scheme: taken as written.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"charges": {"scheme": "chelpg"}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, trim(config%charges_scheme), "chelpg", &
                 "a named scheme should be what the deck asked for")
      if (allocated(error)) return

      ! An unknown key inside the object is refused, like every other object.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"charges": {"schema": "chelpg"}}')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a misspelled key inside properties.charges should be refused")
   end subroutine test_charges_property

   subroutine test_property_objects(error)
      !! A `properties` request written as anything but an object is refused
      !!
      !! The reader takes the key's presence as the request, so
      !! `"charges": "mbis"` used to compute Mulliken charges, and
      !! `"nmr": false` used to compute the shieldings it was turning off.
      type(error_type), allocatable, intent(out) :: error

      character(len=18), parameter :: NAMES(10) = [character(len=18) :: &
                                                   "charges", "fukui", "bond_orders", &
                                                   "natural_orbitals", "intrinsic_orbitals", &
                                                   "bonding_analysis", "raman", "nmr", &
                                                   "spin_spin_coupling", "polarizability"]
      character(len=8), parameter :: VALUES(6) = [character(len=8) :: &
                                                  '"mbis"', "true", "false", "null", "4", &
                                                  '["mbis"]']
      character(len=8), parameter :: NOT_STRINGS(5) = [character(len=8) :: &
                                                       "{}", "true", "null", "4", '["scf"]']
      type(mqc_config_t) :: config
      type(error_t) :: parse_error
      character(len=:), allocatable :: request
      integer :: iname, ivalue

      do iname = 1, size(NAMES)
         do ivalue = 1, size(VALUES)
            request = '"'//trim(NAMES(iname))//'": '//trim(VALUES(ivalue))
            call write_deck('"method": "hf", "basis": "sto-3g"', "Hessian", "", "", &
                            two_atoms(), '"properties": {'//request//'}')
            call read_deck(config, parse_error)
            call check(error, parse_error%has_error(), request//" should be refused")
            if (allocated(error)) return
            ! By name, and showing the form that works.
            call check(error, index(parse_error%get_message(), &
                                    "properties."//trim(NAMES(iname))//" must be an object") > 0 &
                       .and. index(parse_error%get_message(), &
                                   '{"'//trim(NAMES(iname))//'": {') > 0, &
                       request//" was refused with: "//parse_error%get_message())
            if (allocated(error)) return
         end do
      end do

      ! The same bare values one level up, which used to run and compute
      ! nothing.
      do ivalue = 1, size(VALUES)
         request = '"properties": '//trim(VALUES(ivalue))
         call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                         two_atoms(), request)
         call read_deck(config, parse_error)
         call check(error, parse_error%has_error(), request//" should be refused")
         if (allocated(error)) return
         call check(error, index(parse_error%get_message(), &
                                 "properties must be an object") > 0, &
                    request//" was refused with: "//parse_error%get_message())
         if (allocated(error)) return
      end do

      ! No properties at all is still a deck.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return

      ! `density` is the other way round: a string, and nothing else.
      do ivalue = 1, size(NOT_STRINGS)
         request = '"density": '//trim(NOT_STRINGS(ivalue))
         call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                         two_atoms(), '"properties": {'//request//', "charges": {}}')
         call read_deck(config, parse_error)
         call check(error, parse_error%has_error(), request//" should be refused")
         if (allocated(error)) return
         call check(error, index(parse_error%get_message(), &
                                 "properties.density is a string") > 0, &
                    request//" was refused with: "//parse_error%get_message())
         if (allocated(error)) return
      end do
   end subroutine test_property_objects

   subroutine test_property_names(error)
      !! The names a property request takes: any case, and unknown ones refused
      !!
      !! The backends compare the lowercase spelling after the SCF and only warn
      !! when nothing matches, so a capital used to cost the whole run its
      !! charges.
      type(error_type), allocatable, intent(out) :: error

      character(len=9), parameter :: SCHEMES(5) = [character(len=9) :: &
                                                   "Mulliken", "LOWDIN", "ChElPG", &
                                                   "Hirshfeld", "MBIS"]
      character(len=9), parameter :: LOWER_SCHEMES(5) = [character(len=9) :: &
                                                         "mulliken", "lowdin", "chelpg", &
                                                         "hirshfeld", "mbis"]
      character(len=9), parameter :: POPULATIONS(3) = [character(len=9) :: &
                                                       "CHELPG", "Mulliken", "Hirshfeld"]
      character(len=9), parameter :: LOWER_POPULATIONS(3) = [character(len=9) :: &
                                                             "chelpg", "mulliken", "hirshfeld"]
      type(mqc_config_t) :: config
      type(error_t) :: parse_error
      integer :: i

      do i = 1, size(SCHEMES)
         call read_request('"charges": {"scheme": "'//trim(SCHEMES(i))//'"}')
         call check(error,.not. parse_error%has_error(), parse_error%get_message())
         if (allocated(error)) return
         call check(error, config%charges_scheme, trim(LOWER_SCHEMES(i)))
         if (allocated(error)) return
      end do

      do i = 1, size(POPULATIONS)
         call read_request('"fukui": {"population": "'//trim(POPULATIONS(i))//'"}')
         call check(error,.not. parse_error%has_error(), parse_error%get_message())
         if (allocated(error)) return
         call check(error, config%fukui_population, trim(LOWER_POPULATIONS(i)))
         if (allocated(error)) return
      end do

      ! These two were already accepted in any case and then stored as written.
      call read_request('"fukui": {"guess": "Independent"}, "bond_orders": {"scheme": "Mayer"}')
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%fukui_guess, "independent")
      if (allocated(error)) return
      call check(error, config%bond_order_scheme, "mayer")
      if (allocated(error)) return

      ! And these were refused for a capital.
      call read_request('"raman": {"method": "Displacements"}', driver="Hessian")
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%raman_method, RAMAN_METHOD_DISPLACEMENTS)
      if (allocated(error)) return
      call read_request('"bonding_analysis": {"type": "GMS_QUAO", "no_sharing_ci": "Resolve"}')
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%bonding_analysis, "gms_quao")
      if (allocated(error)) return
      call check(error, config%bonding_no_sharing_ci, "resolve")
      if (allocated(error)) return
      call expect_refused('"raman": {"method": "resp"}', "properties.raman.method is 'resp'")
      if (allocated(error)) return

      ! The field gradient is a request by its presence and takes no settings.
      call read_request('"nmr": {}')
      call check(error,.not. parse_error%has_error() .and. &
                 .not. config%electric_field_gradient, &
                 "the field gradient must be off unless asked for")
      if (allocated(error)) return
      call read_request('"electric_field_gradient": {}')
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%electric_field_gradient, &
                 "properties.electric_field_gradient was not read")
      if (allocated(error)) return
      call expect_refused('"electric_field_gradient": {"isotope": "2H"}', "isotope")
      if (allocated(error)) return
      call expect_refused('"electric_field_gradient": true', "electric_field_gradient")
      if (allocated(error)) return
      ! Only an Energy or a Gradient deck writes it, and only a
      ! self-consistent density has it.
      call read_request('"electric_field_gradient": {}', driver="Gradient")
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call read_request('"electric_field_gradient": {}', driver="Hessian")
      call check(error, parse_error%has_error() .and. &
                 index(parse_error%get_message(), &
                       "properties.electric_field_gradient needs driver") > 0, &
                 "a field gradient on a Hessian deck was not refused: "// &
                 parse_error%get_message())
      if (allocated(error)) return
      call write_deck('"method": "mp2", "basis": "sto-3g"', "Energy", "", "", two_atoms(), &
                      '"properties": {"electric_field_gradient": {}}')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error() .and. &
                 index(parse_error%get_message(), "not for method") > 0, &
                 "a field gradient with MP2 was not refused: "//parse_error%get_message())
      if (allocated(error)) return

      ! Points to take the shielding at: kept as written, in angstrom, a
      ! column per point, and a point that is not three numbers is refused.
      call read_request('"nmr": {}')
      call check(error,.not. parse_error%has_error() .and. config%nmr_shielding &
                 .and. .not. allocated(config%nmr_probes), &
                 "shieldings with no probes must leave the probes unallocated")
      if (allocated(error)) return
      call read_request('"nmr": {"probes": [[0.0, 0.0, 1.0], [0.5, -2, 3.25]]}')
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, allocated(config%nmr_probes), "the probes were not read")
      if (allocated(error)) return
      call check(error, all(shape(config%nmr_probes) == [3, 2]), &
                 "two probes must be two columns of three")
      if (allocated(error)) return
      call check(error, maxval(abs(config%nmr_probes(:, 2) - [0.5_dp, -2.0_dp, 3.25_dp])) &
                 < 1.0e-14_dp .and. abs(config%nmr_probes(3, 1) - 1.0_dp) < 1.0e-14_dp, &
                 "the probes are not the numbers the deck wrote")
      if (allocated(error)) return
      call expect_refused('"nmr": {"probes": [[0.0, 0.0, 1.0], [0.5, 2.0]]}', &
                          "entry 2 is not three numbers")
      if (allocated(error)) return
      call expect_refused('"nmr": {"probes": [0.0, 0.0, 1.0]}', "is not three numbers")
      if (allocated(error)) return
      call expect_refused('"nmr": {"probes": []}', "is a list of points")
      if (allocated(error)) return
      call expect_refused('"nmr": {"probe": [[0.0, 0.0, 1.0]]}', "Unknown key")
      if (allocated(error)) return
      ! What is not a number is not read as one: json-fortran would make a
      ! null NaN, a logical one or zero, and a string whatever it parses to.
      call expect_refused('"nmr": {"probes": [[null, 0.0, 1.0]]}', "entry 1 is not three numbers")
      if (allocated(error)) return
      call expect_refused('"nmr": {"probes": [[0, 0, 1], [true, false, 1.0]]}', &
                          "entry 2 is not three numbers")
      if (allocated(error)) return
      call expect_refused('"nmr": {"probes": [["1.5", 0.0, 1.0]]}', "is not three numbers")
      if (allocated(error)) return
      call expect_refused('"nmr": {"probes": [[[0.0], 0.0, 1.0]]}', "is not three numbers")
      if (allocated(error)) return
      ! The points stay where they are while an optimizer moves the atoms.
      call read_request('"nmr": {"probes": [[0.0, 0.0, 1.0]]}', driver="Optimize")
      call check(error, parse_error%has_error() .and. &
                 index(parse_error%get_message(), "properties.nmr.probes needs driver") > 0, &
                 "probes on an optimization were not refused: "//parse_error%get_message())
      if (allocated(error)) return
      call read_request('"nmr": {"probes": [[0.0, 0.0, 1.0]]}', driver="Hessian")
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return

      ! The terms of a coupling: all four unless named, by either spelling
      ! and in any case, and a name that is not one is refused.
      call read_request('"spin_spin_coupling": {}')
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%spin_spin_coupling .and. all(config%spin_spin_terms) &
                 .and. .not. config%spin_spin_terms_named, &
                 "a coupling with no terms named must compute all four, and say none was named")
      if (allocated(error)) return
      call read_request('"spin_spin_coupling": {"terms": ["FC", "paramagnetic_spin_orbit"]}')
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%spin_spin_terms_named, "naming terms was not recorded")
      if (allocated(error)) return
      call check(error, config%spin_spin_terms(COUPLING_FC) .and. &
                 config%spin_spin_terms(COUPLING_PSO) .and. &
                 .not. config%spin_spin_terms(COUPLING_SD) .and. &
                 .not. config%spin_spin_terms(COUPLING_DSO), &
                 "the terms named are not the terms kept")
      if (allocated(error)) return
      call read_request('"spin_spin_coupling": {"terms": ["sd", "dso"]}')
      call check(error,.not. parse_error%has_error() .and. &
                 count(config%spin_spin_terms) == 2 .and. config%spin_spin_terms(COUPLING_SD) &
                 .and. config%spin_spin_terms(COUPLING_DSO), "the short names were not read")
      if (allocated(error)) return
      call expect_refused('"spin_spin_coupling": {"terms": ["fc", "contact"]}', "names 'contact'")
      if (allocated(error)) return
      call expect_refused('"spin_spin_coupling": {"terms": []}', "is a list of one or more")
      if (allocated(error)) return
      call expect_refused('"spin_spin_coupling": {"terms": "fc"}', "is a list of one or more")
      if (allocated(error)) return
      call expect_refused('"spin_spin_coupling": {"term": ["fc"]}', "Unknown key")
      if (allocated(error)) return

      call expect_refused('"charges": {"scheme": "resp"}', "properties.charges.scheme 'resp'")
      if (allocated(error)) return
      call expect_refused('"charges": {"scheme": ""}', "properties.charges.scheme")
      if (allocated(error)) return
      call expect_refused('"charges": {"scheme": 5}', "properties.charges.scheme")
      if (allocated(error)) return
      call expect_refused('"charges": {"scheme": {}}', "properties.charges.scheme")
      if (allocated(error)) return
      call expect_refused('"fukui": {"population": "resp"}', "properties.fukui.population 'resp'")
      if (allocated(error)) return
      call expect_refused('"fukui": {"population": {}}', "properties.fukui.population")
      if (allocated(error)) return
      ! Charges this code has and the indices do not take.
      call expect_refused('"fukui": {"population": "lowdin"}', "properties.fukui.population")
      if (allocated(error)) return
      call expect_refused('"fukui": {"population": "MBIS"}', "share a partition")

   contains

      subroutine read_request(properties, driver)
         character(len=*), intent(in) :: properties
         character(len=*), intent(in), optional :: driver  !! "Energy" when absent

         character(len=:), allocatable :: driver_name

         driver_name = "Energy"
         if (present(driver)) driver_name = driver
         call write_deck('"method": "hf", "basis": "sto-3g"', driver_name, "", "", &
                         two_atoms(), '"properties": {'//properties//'}')
         call read_deck(config, parse_error)
      end subroutine read_request

      subroutine expect_refused(properties, named)
         character(len=*), intent(in) :: properties
         character(len=*), intent(in) :: named  !! What the message must contain

         call read_request(properties)
         call check(error, parse_error%has_error(), properties//" should be refused")
         if (allocated(error)) return
         call check(error, index(parse_error%get_message(), named) > 0, &
                    properties//" was refused with: "//parse_error%get_message())
      end subroutine expect_refused

   end subroutine test_property_names

   subroutine test_bond_orders_property(error)
      !! `properties.bond_orders`, shaped like `charges` and refusing a
      !! plausible wrong answer
      !!
      !! The object is the request and `scheme` only says which definition, so
      !! an empty object still asks for orders. The last case is the one that
      !! matters: "wiberg" is a real bond order that this is not, and a deck
      !! asking for it is asking a different question rather than misspelling
      !! this one, so it is refused by name instead of being run as Mayer.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      ! Absent object: no bond orders.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), "")
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. allocated(config%bond_order_scheme), &
                 "no bond_orders object means no bond orders")
      if (allocated(error)) return

      ! Empty object: bond orders, at the documented default.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bond_orders": {}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, allocated(config%bond_order_scheme), &
                 "the object alone should ask for bond orders")
      if (allocated(error)) return
      call check(error, trim(config%bond_order_scheme), "mayer", &
                 "and should default to the scheme the schema documents")
      if (allocated(error)) return

      ! Named scheme: taken as written.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bond_orders": {"scheme": "mayer"}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, trim(config%bond_order_scheme), "mayer", &
                 "a named scheme should be what the deck asked for")
      if (allocated(error)) return

      ! An unknown key inside the object is refused, like every other object.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bond_orders": {"type": "mayer"}}')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a misspelled key inside properties.bond_orders should be refused")
      if (allocated(error)) return

      ! The Wiberg index in Lowdin's orthonormal basis is its own scheme,
      ! stored under its own name -- never as Mayer.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), &
                      '"properties": {"bond_orders": {"scheme": "wiberg_lowdin"}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, trim(config%bond_order_scheme), "wiberg_lowdin")
      if (allocated(error)) return

      ! The bare word is refused, and the refusal names the scheme to ask
      ! for. "Wiberg" is quoted from natural atomic orbitals, from Lowdin's
      ! basis and from semi-empirical minimal ones, three different numbers;
      ! accepting it would hand a reader comparing against an NBO output a
      ! value that looks wrong and is merely something else.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bond_orders": {"scheme": "wiberg"}}')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error() .and. &
                 index(parse_error%get_message(), "wiberg_lowdin") > 0, &
                 "the bare scheme 'wiberg' must be refused and point at 'wiberg_lowdin'")
      if (allocated(error)) return

      ! And a scheme nobody implements.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bond_orders": {"scheme": "nalewajski"}}')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "an unknown bond order scheme must be refused, not run as Mayer")
   end subroutine test_bond_orders_property

   subroutine test_bonding_analysis(error)
      !! `properties.bonding_analysis`, and that an unknown one is refused
      !!
      !! `properties` sits beside `keywords` rather than inside it, and the
      !! distinction is the reason this test exists at all: `keywords` change
      !! the number that comes out, `properties` ask for something further to be
      !! done with a wave function that is already determined. So a bonding
      !! analysis leaves `driver` as "energy" and changes no energy.
      !!
      !! The refusal is the more important half. A deck naming an analysis
      !! nobody implements would otherwise run a perfectly good energy and print
      !! nothing, which reads as the analysis having found nothing to say rather
      !! than as never having run.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bonding_analysis": '// &
                      '{"type": "gms_quao", "energy_threshold": 2.5}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, allocated(config%bonding_analysis), &
                 "the analysis name should have been read")
      if (allocated(error)) return
      call check(error, trim(config%bonding_analysis), "gms_quao", &
                 "and should be what the deck asked for")
      if (allocated(error)) return
      call check(error, abs(config%bonding_threshold - 2.5_dp) < 1.0e-12_dp, &
                 "the reporting threshold should have been read")
      if (allocated(error)) return
      call check(error, config%bonding_max_sweeps == 2000, &
                 "the orientation sweep limit should default to 2000")
      if (allocated(error)) return

      call check(error, config%bonding_no_sharing .eqv. .false., &
                 "the no-sharing analysis should be off unless asked for")
      if (allocated(error)) return
      call check(error, config%bonding_energy .eqv. .false., &
                 "the energy decomposition should be off unless asked for")
      if (allocated(error)) return

      ! Opt-in because it needs the dense two-electron integrals, which the
      ! bonding tables on their own do not.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bonding_analysis": '// &
                      '{"type": "gms_quao", "energy_decomposition": true}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%bonding_energy, &
                 "the deck asked for the energy decomposition")
      if (allocated(error)) return

      ! The no-sharing analysis is opt-in because it costs a full valence CI,
      ! so the deck asking for it and the deck not mentioning it must differ.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bonding_analysis": '// &
                      '{"type": "gms_quao", "no_sharing": true}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%bonding_no_sharing, &
                 "the deck asked for the no-sharing analysis")
      if (allocated(error)) return
      call check(error,.not. allocated(config%bonding_no_sharing_ci), &
                 "an unmentioned CI route should be left for the default to fill")
      if (allocated(error)) return

      ! How that CI is obtained is a separate choice from whether to run it. The
      ! two routes describe the same wave function, so this picks how a number
      ! is computed rather than which number it is.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bonding_analysis": '// &
                      '{"type": "gms_quao", "no_sharing": true, '// &
                      '"no_sharing_ci": "resolve"}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, allocated(config%bonding_no_sharing_ci), &
                 "the deck named a CI route")
      if (allocated(error)) return
      call check(error, trim(config%bonding_no_sharing_ci), "resolve", &
                 "the CI route did not survive the parse")
      if (allocated(error)) return

      ! Which free-atom minimal basis the analysis projects on is a file stem,
      ! left unallocated when the deck does not say so that the default -- the
      ! table transcribed from GAMESS -- stays in one place.
      call check(error,.not. allocated(config%bonding_minimal_basis), &
                 "an unmentioned minimal basis should be left for the default to fill")
      if (allocated(error)) return
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bonding_analysis": '// &
                      '{"type": "gms_quao", "minimal_basis": "AAMBS-X2C"}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, allocated(config%bonding_minimal_basis), &
                 "the deck named a minimal basis")
      if (allocated(error)) return
      call check(error, trim(config%bonding_minimal_basis), "aambs-x2c", &
                 "the minimal basis should come back lower-cased")
      if (allocated(error)) return

      ! A name that could not be a file stem is refused by the schema, before
      ! anything looks for the file.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bonding_analysis": '// &
                      '{"type": "gms_quao", "minimal_basis": "../sto-3g"}}')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a minimal basis that is a path should be refused")
      if (allocated(error)) return
      call check(error, index(parse_error%get_message(), "minimal_basis") > 0, &
                 "the refusal should name the key: "//parse_error%get_message())
      if (allocated(error)) return
      call parse_error%clear()

      ! And so is a value that is not a string. A number and a null used to be
      ! read as the names "5" and "null", which then looked like sets that had
      ! gone missing from basis_sets/aambs/.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bonding_analysis": '// &
                      '{"type": "gms_quao", "minimal_basis": 5}}')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a minimal basis that is a number should be refused")
      if (allocated(error)) return
      call check(error, index(parse_error%get_message(), "minimal_basis is a string") > 0, &
                 "the refusal should say it takes a string: "//parse_error%get_message())
      if (allocated(error)) return
      call parse_error%clear()
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bonding_analysis": '// &
                      '{"type": "gms_quao", "minimal_basis": null}}')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a minimal basis that is null should be refused")
      if (allocated(error)) return
      call check(error, index(parse_error%get_message(), "minimal_basis is a string") > 0, &
                 "the refusal should say it takes a string: "//parse_error%get_message())
      if (allocated(error)) return
      call parse_error%clear()

      ! Constraining the localization is a separate opt-in, and off by default,
      ! because it changes the orbitals rather than only how they are reached.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bonding_analysis": '// &
                      '{"type": "gms_quao", "no_sharing": true, '// &
                      '"restrict_localization": true}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%bonding_restrict_localization, &
                 "the deck asked to constrain the localization")
      if (allocated(error)) return

      ! The adaptation split is its own opt-in: off unless asked for, and the
      ! reader records what the deck said and nothing it implies -- that the
      ! split needs the no-sharing analysis is the adapter's to act on.
      call check(error, config%bonding_adaptation_split .eqv. .false., &
                 "the adaptation split should be off unless asked for")
      if (allocated(error)) return
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bonding_analysis": '// &
                      '{"type": "gms_quao", "adaptation_split": true}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%bonding_adaptation_split, &
                 "the deck asked for the adaptation split")
      if (allocated(error)) return
      call check(error, config%bonding_no_sharing .eqv. .false., &
                 "the reader should not switch on what the split implies")
      if (allocated(error)) return

      ! Which free atom the split measures against: the default's to fill when
      ! absent, one of three names, and refused where nothing would read it.
      call check(error,.not. allocated(config%bonding_free_atom), &
                 "an unmentioned free atom should be left for the default to fill")
      if (allocated(error)) return
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bonding_analysis": '// &
                      '{"type": "gms_quao", "adaptation_split": true, '// &
                      '"free_atom": "MCSCF_Cartesian"}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, allocated(config%bonding_free_atom), "the deck named a free atom")
      if (allocated(error)) return
      call check(error, config%bonding_free_atom, "mcscf_cartesian", &
                 "the free atom should come back lower-cased")
      if (allocated(error)) return
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bonding_analysis": '// &
                      '{"type": "gms_quao", "adaptation_split": true, '// &
                      '"free_atom": "rohf"}}')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "an unknown free atom should be refused")
      if (allocated(error)) return
      call check(error, index(parse_error%get_message(), "free_atom") > 0, &
                 "the refusal should name the key: "//parse_error%get_message())
      if (allocated(error)) return
      call parse_error%clear()
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bonding_analysis": '// &
                      '{"type": "gms_quao", "energy_decomposition": true, '// &
                      '"free_atom": "mcscf"}}')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a free atom without the split should be refused")
      if (allocated(error)) return
      call check(error, index(parse_error%get_message(), "adaptation_split") > 0, &
                 "the refusal should name what reads it: "//parse_error%get_message())
      if (allocated(error)) return
      call parse_error%clear()

      ! Which atoms carry a molecule's charge: a list of integers, unset when
      ! absent, and refused where neither table would read it.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bonding_analysis": '// &
                      '{"type": "gms_quao", "adaptation_split": true, '// &
                      '"atom_charges": [0, 1]}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, allocated(config%bonding_atom_charges), "the deck gave two charges")
      if (allocated(error)) return
      call check(error, size(config%bonding_atom_charges) == 2, "one charge an atom")
      if (allocated(error)) return
      call check(error, all(config%bonding_atom_charges == [0, 1]), "the charges as given")
      if (allocated(error)) return
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bonding_analysis": '// &
                      '{"type": "gms_quao", "energy_decomposition": true, '// &
                      '"atom_charges": [0, 1]}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), &
                 "energy_decomposition measures from free atoms too: "// &
                 parse_error%get_message())
      if (allocated(error)) return
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bonding_analysis": '// &
                      '{"type": "gms_quao", "no_sharing": true, '// &
                      '"atom_charges": [0, 0.5]}}')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "half a charge should be refused")
      if (allocated(error)) return
      call check(error, index(parse_error%get_message(), "atom_charges") > 0, &
                 "the refusal should name the key: "//parse_error%get_message())
      if (allocated(error)) return
      call parse_error%clear()
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bonding_analysis": '// &
                      '{"type": "gms_quao", "atom_charges": [0, 1]}}')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "charges that no table reads should be refused")
      if (allocated(error)) return
      call parse_error%clear()

      ! A route nobody implements is refused with both spellings named, rather
      ! than falling back to the default and computing something the deck did
      ! not ask for.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bonding_analysis": '// &
                      '{"type": "gms_quao", "no_sharing": true, '// &
                      '"no_sharing_ci": "davidson"}}')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "an unknown no-sharing CI route should be refused")
      if (allocated(error)) return

      ! Naming the analysis and nothing else keeps the default threshold.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bonding_analysis": '// &
                      '{"type": "gms_quao"}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, abs(config%bonding_threshold - 1.0_dp) < 1.0e-12_dp, &
                 "an unmentioned threshold should keep its default")
      if (allocated(error)) return
      call check(error, config%bonding_no_sharing .eqv. .false., &
                 "an unmentioned no-sharing flag should keep its default")
      if (allocated(error)) return

      ! Absent leaves it unset, which is what "no analysis" looks like.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      if (allocated(config%bonding_analysis)) then
         call check(error, trim(config%bonding_analysis), "none", &
                    "an absent properties block must not request an analysis")
         if (allocated(error)) return
      end if

      ! The orientation's sweep limit, raised for a stubborn coupled pair.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bonding_analysis": '// &
                      '{"type": "gms_quao", "orientation_max_sweeps": 5000}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%bonding_max_sweeps == 5000, &
                 "the orientation sweep limit should have been read")
      if (allocated(error)) return

      ! And refused below one: zero sweeps is an orientation that never ran.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bonding_analysis": '// &
                      '{"type": "gms_quao", "orientation_max_sweeps": 0}}')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "an orientation sweep limit of zero should be refused")
      if (allocated(error)) return

      ! An analysis nobody implements is refused, by name, with the list.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bonding_analysis": '// &
                      '{"type": "nbo"}}')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "an unknown bonding analysis should be refused rather than "// &
                 "silently producing no output")
      if (allocated(error)) return

      ! And so is a key inside the block that nothing reads.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bond_analysis": '// &
                      '{"type": "gms_quao"}}')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a misspelled key inside properties should be refused")
      if (allocated(error)) return

      ! A misspelling one level deeper too. This is the case the subgroup was
      ! made for: with a bare string there was nowhere to put a setting, and
      ! nowhere for the validator to catch one that was put wrongly.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bonding_analysis": '// &
                      '{"type": "gms_quao", "threshold": 2.0}}')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a misspelled setting inside the analysis block should be refused")
      if (allocated(error)) return

      ! Naming the block without saying which analysis is a deck that means
      ! nothing, rather than one that means "the default analysis".
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", &
                      two_atoms(), '"properties": {"bonding_analysis": '// &
                      '{"energy_threshold": 2.0}}')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a settings-only analysis block should be refused")
   end subroutine test_bonding_analysis

   subroutine test_bonding_cube(error)
      !! `properties.bonding_analysis.cube`: absent writes nothing, the object
      !! is the request, and what cannot be honoured is refused at read time
      type(error_type), allocatable, intent(out) :: error

      type(mqc_config_t) :: config
      type(error_t) :: parse_error
      character(len=*), parameter :: HEAD = '"properties": {"bonding_analysis": '// &
                                     '{"type": "gms_quao", "cube": '
      character(len=*), parameter :: MODEL = '"method": "hf", "basis": "sto-3g"'

      ! Absent: no cubes, and the grid defaults are still the documented ones.
      call write_deck(MODEL, "Energy", "", "", two_atoms(), &
                      '"properties": {"bonding_analysis": {"type": "gms_quao"}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%bonding_cube%selection == CUBE_NONE, &
                 "a deck without a cube key must not ask for cube files")
      if (allocated(error)) return

      ! An empty object is the request, with every default.
      call write_deck(MODEL, "Energy", "", "", two_atoms(), HEAD//"{}}}")
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%bonding_cube%selection == CUBE_OCCUPIED, &
                 "an empty cube object should select the occupied orbitals")
      if (allocated(error)) return
      call check(error, abs(config%bonding_cube%spacing - 0.2_dp) < 1.0e-12_dp .and. &
                 abs(config%bonding_cube%margin - 4.0_dp) < 1.0e-12_dp .and. &
                 trim(config%bonding_cube%prefix) == "quao", &
                 "the grid and the prefix should keep their defaults")
      if (allocated(error)) return
      call check(error,.not. config%bonding_cube%single_file, &
                 "one file per orbital should be the default")
      if (allocated(error)) return

      ! Everything given.
      call write_deck(MODEL, "Gradient", "", "", two_atoms(), &
                      HEAD//'{"orbitals": "all", "spacing": 0.35, "margin": 2.5, '// &
                      '"prefix": "w2-quao_1", "single_file": true}}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%bonding_cube%selection == CUBE_ALL .and. &
                 abs(config%bonding_cube%spacing - 0.35_dp) < 1.0e-12_dp .and. &
                 abs(config%bonding_cube%margin - 2.5_dp) < 1.0e-12_dp .and. &
                 trim(config%bonding_cube%prefix) == "w2-quao_1" .and. &
                 config%bonding_cube%single_file, &
                 "the cube settings should have been read")
      if (allocated(error)) return

      ! Naming the selection must not leak into the prefix.
      call write_deck(MODEL, "Energy", "", "", two_atoms(), HEAD//'{"orbitals": "all"}}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, trim(config%bonding_cube%prefix) == "quao", &
                 "an unnamed prefix should stay quao, not '"// &
                 trim(config%bonding_cube%prefix)//"'")
      if (allocated(error)) return

      ! A list of 0-based orbitals.
      call write_deck(MODEL, "Energy", "", "", two_atoms(), &
                      HEAD//'{"orbitals": [2, 5, 7]}}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%bonding_cube%selection == CUBE_LISTED, &
                 "a list should select the orbitals it names")
      if (allocated(error)) return
      call check(error, allocated(config%bonding_cube%indices), "the list was dropped")
      if (allocated(error)) return
      call check(error, all(config%bonding_cube%indices == [2, 5, 7]), &
                 "the list should be kept as written, in order")
      if (allocated(error)) return

      ! What makes no grid, no file name, or no orbital is refused.
      call refused(HEAD//'{"spacing": 0}}}', "a zero spacing", error)
      if (allocated(error)) return
      call refused(HEAD//'{"spacing": -0.2}}}', "a negative spacing", error)
      if (allocated(error)) return
      call refused(HEAD//'{"margin": -1.0}}}', "a negative margin", error)
      if (allocated(error)) return
      call refused(HEAD//'{"orbitals": "valence"}}}', "an unknown selection", error)
      if (allocated(error)) return
      call refused(HEAD//'{"orbitals": [2, -2]}}}', "a negative orbital number", error)
      if (allocated(error)) return
      call refused(HEAD//'{"orbitals": [0]}}}', "orbital number zero", error)
      if (allocated(error)) return
      call refused(HEAD//'{"orbitals": []}}}', "an empty list", error)
      if (allocated(error)) return
      call refused(HEAD//'{"orbitals": [0.5]}}}', "a fractional orbital number", error)
      if (allocated(error)) return
      call refused(HEAD//'{"prefix": "a/b"}}}', "a prefix with a slash", error)
      if (allocated(error)) return
      call refused(HEAD//'{"single_file": "yes"}}}', "a single_file that is not a boolean", &
                   error)
      if (allocated(error)) return
      call refused(HEAD//'{"grid": 0.2}}}', "a key nothing reads", error)
      if (allocated(error)) return
      call refused(HEAD//"true}}", "a cube that is not an object", error)
      if (allocated(error)) return

      ! No analysis to take the orbitals from.
      call write_deck(MODEL, "Energy", "", "", two_atoms(), &
                      '"properties": {"bonding_analysis": {"type": "none", "cube": {}}}')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "cube output with no bonding analysis should be refused")
      if (allocated(error)) return

      ! A driver that visits many geometries would overwrite its own files.
      call write_deck(MODEL, "Optimize", "", "", two_atoms(), HEAD//"{}}}")
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "cube output under an optimization should be refused")
      if (allocated(error)) return

      ! Fragmented: no orbital of the whole system exists to write.
      call write_deck(MODEL, "Energy", '"fragmentation": {"method": "MBE", "level": 2}', "", &
                      '"symbols": ["H", "H", "H", "H"], '// &
                      '"geometry": [0,0,0, 0.7,0,0, 4,0,0, 4.7,0,0], '// &
                      '"molecular_charge": 0, "molecular_multiplicity": 1, '// &
                      '"fragments": [[0, 1], [2, 3]]', HEAD//"{}}}")
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "cube output under fragmentation should be refused")
      if (allocated(error)) return
      call check(error, index(parse_error%get_message(), "fragment") > 0, &
                 "refused, but not for being fragmented: "//parse_error%get_message())

   contains

      subroutine refused(properties, what, failure)
         character(len=*), intent(in) :: properties, what
         type(error_type), allocatable, intent(out) :: failure

         type(mqc_config_t) :: refused_config
         type(error_t) :: refused_error

         call write_deck(MODEL, "Energy", "", "", two_atoms(), properties)
         call read_deck(refused_config, refused_error)
         call check(failure, refused_error%has_error(), what//" should be refused")
      end subroutine refused

   end subroutine test_bonding_cube

   subroutine test_bonding_molden(error)
      !! `properties.bonding_analysis.molden`: a logical, false by default, with
      !! the cube key or without, refused where the cubes are -- and `false`
      !! never refused
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error
      character(len=*), parameter :: HEAD = '"properties": {"bonding_analysis": '// &
                                     '{"type": "gms_quao", "molden": '
      character(len=*), parameter :: FRAGMENTS = &
                                     '"symbols": ["H", "H", "H", "H"], '// &
                                     '"geometry": [0,0,0, 0.7,0,0, 4,0,0, 4.7,0,0], '// &
                                     '"molecular_charge": 0, "molecular_multiplicity": 1, '// &
                                     '"fragments": [[0, 1], [2, 3]]'
      character(len=*), parameter :: MODEL = '"method": "hf", "basis": "sto-3g"'
      character(len=*), parameter :: MBE = '"fragmentation": {"method": "MBE", "level": 2}'

      call write_deck(MODEL, "Energy", "", "", two_atoms(), &
                      '"properties": {"bonding_analysis": {"type": "gms_quao"}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error() .and. .not. config%bonding_molden, &
                 "an absent molden key must not ask for a file")
      if (allocated(error)) return

      call write_deck(MODEL, "Energy", "", "", two_atoms(), HEAD//"true}}")
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), "molden true should parse")
      if (allocated(error)) return
      call check(error, config%bonding_molden .and. &
                 config%bonding_cube%selection == CUBE_NONE, &
                 "molden alone asks for the file and no cubes")
      if (allocated(error)) return

      call write_deck(MODEL, "Gradient", "", "", two_atoms(), HEAD//'true, "cube": {}}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error() .and. config%bonding_molden .and. &
                 config%bonding_cube%selection == CUBE_OCCUPIED, &
                 "molden and cube together should both be read")
      if (allocated(error)) return

      call write_deck(MODEL, "Energy", "", "", two_atoms(), HEAD//'"yes"}}')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "a molden that is not a boolean is refused")
      if (allocated(error)) return

      call write_deck(MODEL, "Energy", "", "", two_atoms(), &
                      '"properties": {"bonding_analysis": {"type": "none", "molden": true}}')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a Molden file with no bonding analysis should be refused")
      if (allocated(error)) return

      call write_deck(MODEL, "Optimize", "", "", two_atoms(), HEAD//"true}}")
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a Molden file under an optimization should be refused")
      if (allocated(error)) return

      call write_deck(MODEL, "Energy", MBE, "", FRAGMENTS, HEAD//"true}}")
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a Molden file under fragmentation should be refused")
      if (allocated(error)) return
      call check(error, index(parse_error%get_message(), "molden") > 0 .and. &
                 index(parse_error%get_message(), "fragment") > 0, &
                 "the refusal should name the key and why: "//parse_error%get_message())
      if (allocated(error)) return

      call write_deck(MODEL, "Energy", MBE, "", FRAGMENTS, HEAD//"false}}")
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), &
                 "molden false must never be refused: "//parse_error%get_message())
      if (allocated(error)) return

      call write_deck(MODEL, "Optimize", "", "", two_atoms(), HEAD//"false}}")
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), &
                 "molden false under an optimization must not be refused")
   end subroutine test_bonding_molden

   subroutine test_hess_end(error)
      !! `keywords.optimization.hess_end`, read and defaulted off
      !!
      !! The keyword asks for a Hessian at the converged geometry, so a deck
      !! that never mentions it must come back false -- defaulting the other
      !! way would add a Hessian to every optimization ever run, which is the
      !! expensive direction to be wrong in.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "hf", "basis": "sto-3g"', "Optimize", &
                      '"optimization": {"hess_end": true}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%opt_hess_end, "the request should be read")
      if (allocated(error)) return

      ! Said explicitly, the other way.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Optimize", &
                      '"optimization": {"hess_end": false}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%opt_hess_end, "false should be read as false")
      if (allocated(error)) return

      ! Not mentioned at all. `optional_logical` leaves the default alone, so
      ! this checks the default is the one in the type and not a second copy
      ! written into the reader.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Optimize", &
                      '"optimization": {"max_steps": 50}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%opt_hess_end, &
                 "a deck that never asked should not get a Hessian")
   end subroutine test_hess_end

   subroutine test_opt_target(error)
      !! `keywords.optimization.target`, through the reader and the schema
      !!
      !! The key has to survive three separate gates before it means anything:
      !! the schema allow-list, which refuses what it does not know; the
      !! reader, which puts the string on the config; and the default, which
      !! stays unallocated when nothing asked, so the type's own
      !! `OPT_TARGET_MINIMUM` is what an existing deck still gets. The
      !! vocabulary itself is checked in `test_mqc_optimizer_types`; what is
      !! checked here is that the string arrives at all.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "hf", "basis": "sto-3g"', "Optimize", &
                      '"optimization": {"target": "saddle", "algorithm": "prfo", '// &
                      '"coordinates": "dlc"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, allocated(config%opt_target), "the target should be read")
      if (allocated(error)) return
      call check(error, trim(config%opt_target) == "saddle", &
                 "the target should arrive as it was spelled")
      if (allocated(error)) return

      ! Not mentioned. `optional_string` leaves the component unallocated, and
      ! the adapter only assigns when it is allocated -- which is what keeps
      ! every optimization written before this keyword existed a minimisation.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Optimize", &
                      '"optimization": {"max_steps": 50}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. allocated(config%opt_target), &
                 "a deck that never asked should leave the target to its default")
      if (allocated(error)) return

      ! The schema gate. A misspelled key inside the optimization block is
      ! refused before the reader sees it, so a typo cannot silently become a
      ! minimisation reported as a saddle search.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Optimize", &
                      '"optimization": {"targett": "saddle"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a misspelled optimization key should be refused")
   end subroutine test_opt_target

   subroutine test_conical_keys(error)
      !! The five keys of a conical intersection search, through both gates
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error
      character(len=*), parameter :: MODEL = '"method": "casscf", "basis": "sto-3g"'
      character(len=*), parameter :: ACTIVE = '"mcscf": {"n_active_electrons": 2, '// &
                                     '"n_active_orbitals": 2, "n_states": 2}, '
      character(len=*), parameter :: HEAD = ACTIVE// &
                                     '"optimization": {"target": "conical_intersection"'

      call write_deck(MODEL, "Optimize", HEAD//', "states": [1, 2], '// &
                      '"conical_method": "penalty", "penalty_strength": 12.5, '// &
                      '"penalty_width": 4, "gap_tolerance": 1e-4}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, allocated(config%opt_conical_states), "states should be read")
      if (allocated(error)) return
      call check(error, all(config%opt_conical_states == [1, 2]))
      if (allocated(error)) return
      call check(error, trim(config%opt_conical_method) == "penalty")
      if (allocated(error)) return
      call check(error, config%opt_penalty_strength, 12.5_dp)
      if (allocated(error)) return
      call check(error, config%opt_penalty_width, 4.0_dp)
      if (allocated(error)) return
      call check(error, config%opt_gap_tolerance, 1.0e-4_dp)
      if (allocated(error)) return

      ! Absent: each stays at the value that means "not asked for".
      call write_deck(MODEL, "Optimize", ACTIVE//'"optimization": {"max_steps": 5}', "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. allocated(config%opt_conical_states) .and. &
                 .not. allocated(config%opt_conical_method) .and. &
                 config%opt_penalty_strength < 0.0_dp .and. &
                 config%opt_penalty_width < 0.0_dp .and. config%opt_gap_tolerance < 0.0_dp, &
                 "a deck that never asked should read none of the keys")
      if (allocated(error)) return

      ! Malformed values, refused by the reader.
      call write_deck(MODEL, "Optimize", HEAD//', "states": [1, 2, 3]}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "three states are not a pair")
      if (allocated(error)) return
      ! The JSON library would read either of these as [1, 2].
      call write_deck(MODEL, "Optimize", HEAD//', "states": [1.5, 2]}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "a fractional state should be refused")
      if (allocated(error)) return
      call write_deck(MODEL, "Optimize", HEAD//', "states": ["1", "2"]}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "states given as strings should be refused")
      if (allocated(error)) return
      call write_deck(MODEL, "Optimize", HEAD//', "states": [1, 2], "gap_tolerance": 0}', "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "a gap tolerance of zero can never be met")
   end subroutine test_conical_keys

   subroutine test_full_valence(error)
      !! `keywords.mcscf.full_valence`, and that it is the only space named
      !!
      !! The third way of saying which orbitals are active, beside counts and an
      !! AVAS block. Each of the three describes the whole space, so any two of
      !! them together leave the deck's meaning depending on which the reader
      !! reached first -- refused rather than resolved, as AVAS already is
      !! against counts.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "casci", "basis": "cc-pvdz"', "Energy", &
                      '"mcscf": {"full_valence": true}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%mcscf_full_valence, "the valence request should be read")
      if (allocated(error)) return

      ! Absent leaves it off, and the space has to be named some other way.
      call write_deck('"method": "casci", "basis": "cc-pvdz"', "Energy", &
                      '"mcscf": {"n_active_electrons": 6, "n_active_orbitals": 6}', &
                      "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%mcscf_full_valence, &
                 "no mention should leave it off")
      if (allocated(error)) return

      ! With counts as well.
      call write_deck('"method": "casci", "basis": "cc-pvdz"', "Energy", &
                      '"mcscf": {"full_valence": true, "n_active_electrons": 6, '// &
                      '"n_active_orbitals": 6}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "naming the space twice should be refused")
      if (allocated(error)) return

      ! With AVAS as well.
      call write_deck('"method": "casci", "basis": "cc-pvdz"', "Energy", &
                      '"mcscf": {"full_valence": true, '// &
                      '"avas": {"orbitals": ["N 2p"]}}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "two automatic selections at once should be refused")
      if (allocated(error)) return
   end subroutine test_full_valence

   subroutine test_mcscf_frozen_core(error)
      !! `keywords.mcscf.freeze_core`, off unless asked for, and what it is
      !! refused with
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error
      integer :: k

      character(len=*), parameter :: SPACE = '"n_active_electrons": 6, "n_active_orbitals": 6'
      character(len=8), parameter :: METHOD(5) = [character(len=8) :: "casscf", "casci", &
                                                                                             "casscf", "casscf", "casscf"]
      character(len=8), parameter :: DRIVER(5) = [character(len=8) :: "Energy", "Energy", &
                                                                                           "Energy", "Gradient", "Energy"]
      character(len=96), parameter :: KEYS(5) = [character(len=96) :: &
                                                 SPACE//', "n_frozen_core": 2', &
                                                 SPACE//', "freeze_core": true', &
                                                 SPACE//', "freeze_core": true, "n_states": 2', &
                                                 SPACE//', "freeze_core": true', &
                                                 '"avas": {"orbitals": ["N 2p"]}, "freeze_core": true']
         !! A count and nothing frozen; orbitals that do not move; a state
         !! average; a gradient; orbitals that are nobody's core

      call write_deck('"method": "casscf", "basis": "cc-pvdz"', "Energy", &
                      '"mcscf": {'//SPACE//'}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%mcscf_freeze_core .and. config%mcscf_n_frozen_core == -1, &
                 "the core should move unless a deck holds it")
      if (allocated(error)) return

      call write_deck('"method": "casscf", "basis": "cc-pvdz"', "Energy", &
                      '"mcscf": {'//SPACE//', "freeze_core": true, "n_frozen_core": 3}', "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%mcscf_freeze_core .and. config%mcscf_n_frozen_core == 3, &
                 "the frozen core and its size should be read")
      if (allocated(error)) return

      do k = 1, size(KEYS)
         call write_deck('"method": "'//trim(METHOD(k))//'", "basis": "cc-pvdz"', &
                         trim(DRIVER(k)), '"mcscf": {'//trim(KEYS(k))//'}', "", two_atoms())
         call read_deck(config, parse_error)
         call check(error, parse_error%has_error(), "accepted: "//trim(METHOD(k))//" "// &
                    trim(DRIVER(k))//" "//trim(KEYS(k)))
         if (allocated(error)) return
         call check(error, index(parse_error%get_message(), "keywords.mcscf.freeze_core") > 0, &
                    "refused without naming the key: "//parse_error%get_message())
         if (allocated(error)) return
      end do

      ! An interaction energy is no derivative, and is not refused as one.
      call write_deck('"method": "casscf", "basis": "cc-pvdz"', "InteractionEnergy", &
                      '"mcscf": {'//SPACE//', "freeze_core": true}, '// &
                      '"fragmentation": {"method": "MBE", "level": 2, "reference_fragment": 0}', &
                      "", '"symbols": ["N", "N", "N", "N"], '// &
                      '"geometry": [0,0,0, 1.1,0,0, 5,0,0, 6.1,0,0], '// &
                      '"molecular_charge": 0, "molecular_multiplicity": 1, '// &
                      '"fragments": [[0, 1], [2, 3]]')
      call read_deck(config, parse_error)
      call check(error, index(parse_error%get_message(), "'InteractionEnergy'") > 0 .and. &
                 index(parse_error%get_message(), "derivative") == 0, &
                 "refused for something else: "//parse_error%get_message())
   end subroutine test_mcscf_frozen_core

   subroutine test_mcscf_checkpoint(error)
      !! `keywords.mcscf.checkpoint`, unset unless asked for, and what it is
      !! refused with
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error
      integer :: k

      character(len=*), parameter :: SPACE = '"n_active_electrons": 6, "n_active_orbitals": 6'
      character(len=*), parameter :: PAIRS = '"symbols": ["N", "N", "N", "N"], '// &
                                     '"geometry": [0,0,0, 1.1,0,0, 5,0,0, 6.1,0,0], '// &
                                     '"molecular_charge": 0, "molecular_multiplicity": 1, '// &
                                     '"fragments": [[0, 1], [2, 3]]'

      call write_deck('"method": "casscf", "basis": "cc-pvdz"', "Energy", &
                      '"mcscf": {'//SPACE//'}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. allocated(config%mcscf_checkpoint), &
                 "no file should be written unless a deck names one")
      if (allocated(error)) return
      call write_deck('"method": "casscf", "basis": "cc-pvdz"', "Energy", &
                      '"mcscf": {'//SPACE//', "checkpoint": "n2.orb"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%mcscf_checkpoint, "n2.orb")
      if (allocated(error)) return

      do k = 1, 4
         select case (k)
         case (1)
            call write_deck('"method": "casci", "basis": "cc-pvdz"', "Energy", &
                            '"mcscf": {'//SPACE//', "checkpoint": "n2.orb"}', "", two_atoms())
         case (2)
            call write_deck('"method": "casscf", "basis": "cc-pvdz"', "Gradient", &
                            '"mcscf": {'//SPACE//', "checkpoint": "n2.orb"}', "", two_atoms())
         case (3)
            call write_deck('"method": "casscf", "basis": "cc-pvdz"', "Energy", &
                            '"mcscf": {'//SPACE//', "checkpoint": ""}', "", two_atoms())
         case (4)
            call write_deck('"method": "casscf", "basis": "cc-pvdz"', "Energy", &
                            '"mcscf": {'//SPACE//', "checkpoint": "n2.orb"}, '// &
                            '"fragmentation": {"method": "MBE", "level": 2}', "", PAIRS)
         end select
         call read_deck(config, parse_error)
         call check(error, index(parse_error%get_message(), "keywords.mcscf.checkpoint") > 0, &
                    "accepted, or refused for something else: "//parse_error%get_message())
         if (allocated(error)) return
      end do
   end subroutine test_mcscf_checkpoint

   subroutine test_frozen_core_count(error)
      !! How many core orbitals a deck may ask for: any number, or -1 to have
      !! them counted, and nothing below that, frozen or not
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error
      integer :: k

      character(len=*), parameter :: SPACE = '"n_active_electrons": 6, "n_active_orbitals": 6'
      character(len=96), parameter :: REFUSED(5) = [character(len=96) :: &
                                                    SPACE//', "freeze_core": true, "n_frozen_core": -5', &
                                                    SPACE//', "n_frozen_core": -5', &
                                                    SPACE//', "freeze_core": true, "n_frozen_core": 1.5', &
                                                    SPACE//', "freeze_core": true, "n_frozen_core": "2"', &
                                                    SPACE//', "freeze_core": "yes"']
      character(len=32), parameter :: NAMES(5) = [character(len=32) :: &
                                                  "keywords.mcscf.n_frozen_core is -5", &
                                                  "keywords.mcscf.n_frozen_core is", &
                                                  "keywords.mcscf.n_frozen_core", &
                                                  "keywords.mcscf.n_frozen_core", &
                                                  "keywords.mcscf.freeze_core"]

      call write_deck('"method": "casscf", "basis": "cc-pvdz"', "Energy", &
                      '"mcscf": {'//SPACE//', "freeze_core": true, "n_frozen_core": -1}', "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%mcscf_freeze_core .and. config%mcscf_n_frozen_core == -1, &
                 "-1 should have the core counted")
      if (allocated(error)) return

      do k = 1, size(REFUSED)
         call write_deck('"method": "casscf", "basis": "cc-pvdz"', "Energy", &
                         '"mcscf": {'//trim(REFUSED(k))//'}', "", two_atoms())
         call read_deck(config, parse_error)
         call check(error, parse_error%has_error(), "accepted: "//trim(REFUSED(k)))
         if (allocated(error)) return
         call check(error, index(parse_error%get_message(), trim(NAMES(k))) > 0, &
                    "refused without naming the key: "//parse_error%get_message())
         if (allocated(error)) return
      end do

      call write_deck('"method": "mp2", "basis": "cc-pvdz"', "Energy", &
                      '"correlation": {"n_frozen_core": -5}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, index(parse_error%get_message(), "keywords.correlation.n_frozen_core") > 0, &
                 "a correlated method's core count of -5 should be refused by name")
   end subroutine test_frozen_core_count

   subroutine test_wrong_types(error)
      !! A value of the wrong JSON type is refused by the key's name, wherever
      !! the key is, and an integer where a real belongs is not one
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error
      integer :: k

      character(len=48), parameter :: KEYWORDS(8) = [character(len=48) :: &
                                                     '"scf": {"maxiter": 1.5}', &
                                                     '"scf": {"maxiter": "100"}', &
                                                     '"scf": {"maxiter": null}', &
                                                     '"scf": {"tolerance": "tight"}', &
                                                     '"scf": {"tolerance": true}', &
                                                     '"scf": {"second_order": "yes"}', &
                                                     '"scf": {"second_order": 1}', &
                                                     '"scf": {"accelerator": 3}']
      character(len=32), parameter :: NAMES(8) = [character(len=32) :: &
                                                  "keywords.scf.maxiter", "keywords.scf.maxiter", &
                                                  "keywords.scf.maxiter", "keywords.scf.tolerance", &
                                                  "keywords.scf.tolerance", &
                                                  "keywords.scf.second_order", &
                                                  "keywords.scf.second_order", &
                                                  "keywords.scf.accelerator"]

      do k = 1, size(KEYWORDS)
         call write_deck('"method": "hf", "basis": "6-31g"', "Energy", trim(KEYWORDS(k)), "", &
                         two_atoms())
         call read_deck(config, parse_error)
         call check(error, parse_error%has_error(), "accepted: "//trim(KEYWORDS(k)))
         if (allocated(error)) return
         call check(error, index(parse_error%get_message(), trim(NAMES(k))//" must be") > 0, &
                    "refused without naming the key: "//parse_error%get_message())
         if (allocated(error)) return
      end do

      call write_deck('"method": "hf", "basis": "6-31g", "cartesian": "yes"', "Energy", "", "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error, index(parse_error%get_message(), "model.cartesian must be") > 0, &
                 "a key outside keywords should be held to its type as well")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "6-31g"', "Energy", &
                      '"scf": {"maxiter": 50.0, "level_shift": 1}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%scf_maxiter == 50 .and. &
                 abs(config%scf_level_shift - 1.0_dp) < 1.0e-12_dp, &
                 "50.0 is an integer and 1 is a real")
   end subroutine test_wrong_types

   subroutine test_ormas_keywords(error)
      !! `keywords.mcscf.ormas`, the subspaces and their occupation windows
      !!
      !! Three lists of the same length: where each subspace starts, and the
      !! fewest and most electrons it may hold counting both spins. Lengths that
      !! disagree are a typo in the deck, so they are caught here with the key
      !! names rather than four layers down as a complaint about enumerating
      !! occupation classes.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"n_active_electrons": 6, "n_active_orbitals": 7, '// &
                      '"ormas": {"subspaces": [1, 4], "min_electrons": [4, 0], '// &
                      '"max_electrons": [6, 2]}}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, allocated(config%mcscf_ormas_subspaces), &
                 "the partition should have been read")
      if (allocated(error)) return
      call check(error, size(config%mcscf_ormas_subspaces), 2, "two subspaces")
      if (allocated(error)) return
      call check(error, all(config%mcscf_ormas_subspaces == [1, 4]), "where they start")
      if (allocated(error)) return
      call check(error, all(config%mcscf_ormas_min_electrons == [4, 0]), "the minima")
      if (allocated(error)) return
      call check(error, all(config%mcscf_ormas_max_electrons == [6, 2]), "the maxima")
      if (allocated(error)) return

      ! Absent leaves the arrays unallocated, which is what a complete active
      ! space looks like from here.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"n_active_electrons": 6, "n_active_orbitals": 6}', &
                      "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. allocated(config%mcscf_ormas_subspaces), &
                 "no ormas block should leave the partition unset")
      if (allocated(error)) return

      ! Lists of different lengths.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"n_active_electrons": 6, "n_active_orbitals": 7, '// &
                      '"ormas": {"subspaces": [1, 4], "min_electrons": [4], '// &
                      '"max_electrons": [6, 2]}}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "three lists of different lengths are not a partition")
      if (allocated(error)) return

      ! A window list with no subspaces to go with it.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"n_active_electrons": 6, "n_active_orbitals": 7, '// &
                      '"ormas": {"min_electrons": [4, 0], "max_electrons": [6, 2]}}', &
                      "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a partition with no subspaces should be refused")
      if (allocated(error)) return

      ! The partition the lone pairs make, in place of the lists.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"full_valence": true, '// &
                      '"ormas": {"lone_pair_holes": 1}}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%mcscf_ormas_lone_pair_holes, 1, "the holes allowed")
      if (allocated(error)) return
      call check(error,.not. allocated(config%mcscf_ormas_subspaces), &
                 "the lists are for the molecule to fill in")
      if (allocated(error)) return

      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"full_valence": true, '// &
                      '"ormas": {"lone_pair_holes": 1, "subspaces": [1, 4], '// &
                      '"min_electrons": [4, 0], "max_electrons": [6, 2]}}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "a partition given twice was accepted")
      if (allocated(error)) return

      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"n_active_electrons": 6, "n_active_orbitals": 7, '// &
                      '"ormas": {"lone_pair_holes": 1}}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "lone pairs were to be found in a space that is not the valence shell")
      if (allocated(error)) return

      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"full_valence": true, '// &
                      '"ormas": {"lone_pair_holes": -1}}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "fewer than no holes was accepted")
      if (allocated(error)) return

      ! The lone pairs counted atom by atom, which only means something beside
      ! the holes they are allowed.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"full_valence": true, '// &
                      '"ormas": {"lone_pair_holes": 0, "lone_pairs": [3, 0]}}', "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, allocated(config%mcscf_ormas_lone_pairs), "the count was dropped")
      if (allocated(error)) return
      call check(error, all(config%mcscf_ormas_lone_pairs == [3, 0]), "the lone pairs")
      if (allocated(error)) return

      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"full_valence": true, '// &
                      '"ormas": {"lone_pair_holes": 0, "lone_pairs": [3, -1]}}', "", &
                      two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "a negative count was accepted")
      if (allocated(error)) return

      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"full_valence": true, '// &
                      '"ormas": {"lone_pairs": [3, 0]}}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "lone pairs without holes were accepted")
      if (allocated(error)) return
   end subroutine test_ormas_keywords

   subroutine test_lone_pair_partition(error)
      !! `keywords.mcscf.ormas.lone_pair_partition`, and each refusal by the
      !! name of what it lacks
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error
      character(len=:), allocatable :: method, driver, mcscf, says
      integer :: k

      character(len=*), parameter :: ATOMIC = '"ormas": {"lone_pair_holes": 1, '// &
                                     '"lone_pair_partition": "atomic"}'

      do k = 1, 14
         method = '"method": "casscf", "basis": "sto-3g"'
         driver = "Energy"
         mcscf = '"mcscf": {"full_valence": true, "freeze_core": true, '//ATOMIC//'}'
         says = ""
         select case (k)
         case (1)
            mcscf = '"mcscf": {"full_valence": true, "ormas": {"lone_pair_holes": 1}}'
         case (2)
            mcscf = '"mcscf": {"full_valence": true, "ormas": {"lone_pair_holes": 1, '// &
                    '"lone_pair_partition": "energy"}}'
         case (3)
            ! The option, and all it needs.
         case (4)
            mcscf = '"mcscf": {"full_valence": true, '//ATOMIC//'}'
            says = "freeze_core"
         case (5)
            method = '"method": "casci", "basis": "sto-3g"'
            mcscf = '"mcscf": {"full_valence": true, '//ATOMIC//'}'
            says = "CASCI"
         case (6)
            mcscf = '"mcscf": {"n_active_electrons": 6, "n_active_orbitals": 7, '// &
                    '"freeze_core": true, "ormas": {"subspaces": [1, 4], '// &
                    '"min_electrons": [4, 0], "max_electrons": [6, 2], '// &
                    '"lone_pair_partition": "atomic"}}'
            says = "lone_pair_holes"
         case (7)
            mcscf = '"mcscf": {"full_valence": true, "freeze_core": true, '// &
                    '"ormas": {"lone_pair_holes": 1, "lone_pair_partition": "natural"}}'
            says = "natural"
         case (8)
            mcscf = '"mcscf": {"full_valence": true, "freeze_core": true, '// &
                    '"ormas": {"lone_pair_holes": 1, "lone_pair_partition": true}}'
            says = "lone_pair_partition"
         case (9)
            driver = "Gradient"
            says = "driver 'Energy' only"
         case (10)
            driver = "Hessian"
            mcscf = '"mcscf": {"full_valence": true, '//ATOMIC//'}'
            says = "driver 'Energy' only"
         case (11)
            mcscf = '"mcscf": {"full_valence": true, "freeze_core": true, '// &
                    '"ormas": {"lone_pair_holes": 1, "lone_pair_partition": "atomic", '// &
                    '"coupled_steps": false}}'
         case (12)
            mcscf = '"mcscf": {"full_valence": true, "freeze_core": true, '// &
                    '"ormas": {"lone_pair_holes": 1, "coupled_steps": false}}'
            says = "lone_pair_partition 'atomic'"
         case (13)
            mcscf = '"mcscf": {"full_valence": true, "freeze_core": true, '// &
                    '"ormas": {"lone_pair_holes": 0, "lone_pair_partition": "atomic", '// &
                    '"coupled_steps": false}}'
            says = "lone_pair_holes of one or more"
         case (14)
            mcscf = '"mcscf": {"n_active_electrons": 6, "n_active_orbitals": 7, '// &
                    '"ormas": {"subspaces": [1, 4], "min_electrons": [4, 0], '// &
                    '"max_electrons": [6, 2], "coupled_steps": false}}'
            says = "coupled_steps"
         end select
         call write_deck(method, driver, mcscf, "", two_atoms())
         call read_deck(config, parse_error)
         if (len(says) == 0) then
            call check(error,.not. parse_error%has_error(), parse_error%get_message())
            if (allocated(error)) return
            call check(error, config%mcscf_ormas_atomic_partition .eqv. any(k == [3, 11]), &
                       "lone_pair_partition was not read as written")
            if (allocated(error)) return
            call check(error, config%mcscf_ormas_coupled_steps .neqv. k == 11, &
                       "coupled_steps was not read as written")
         else
            call check(error, parse_error%has_error(), "accepted, and lacks "//says)
            if (allocated(error)) return
            call check(error, index(parse_error%get_message(), says) > 0, &
                       "the refusal does not name "//says//": "//parse_error%get_message())
         end if
         if (allocated(error)) return
      end do
   end subroutine test_lone_pair_partition

   subroutine test_avas_keywords(error)
      !! `keywords.mcscf.avas`, and that it cannot coexist with explicit counts
      !!
      !! An active space can be named two ways -- by counts, or by the atomic
      !! orbitals it should be built from -- and giving both is refused rather
      !! than resolved by precedence. AVAS decides the space from the labels, so
      !! whichever counts a deck also wrote would be silently discarded, and a
      !! deck whose meaning depends on which key the reader reached first is
      !! worse than one that is rejected.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"avas": {"orbitals": ["N 2s", "N 2p"], '// &
                      '"threshold": 0.3}}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, allocated(config%mcscf_avas_orbitals), &
                 "the orbital labels should have been read")
      if (allocated(error)) return
      call check(error, size(config%mcscf_avas_orbitals), 2, "two labels")
      if (allocated(error)) return
      call check(error, trim(config%mcscf_avas_orbitals(1)), "N 2s", "the first label")
      if (allocated(error)) return
      call check(error, trim(config%mcscf_avas_orbitals(2)), "N 2p", "the second")
      if (allocated(error)) return
      call check(error, abs(config%mcscf_avas_threshold - 0.3_dp) < 1.0e-12_dp, &
                 "and the threshold")
      if (allocated(error)) return

      ! Absent leaves the threshold at the published default.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"avas": {"orbitals": ["N 2p"]}}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, abs(config%mcscf_avas_threshold - 0.2_dp) < 1.0e-12_dp, &
                 "an unmentioned threshold should keep the published default")
      if (allocated(error)) return

      ! Both ways of naming a space at once.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"avas": {"orbitals": ["N 2p"]}, '// &
                      '"n_active_electrons": 6, "n_active_orbitals": 6}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "naming the space twice should be refused rather than resolved")
      if (allocated(error)) return

      ! A block that selects on nothing.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"avas": {"orbitals": []}}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "an empty orbital list should be refused")
      if (allocated(error)) return

      ! And a misspelled key inside the block.
      call write_deck('"method": "casscf", "basis": "sto-3g"', "Energy", &
                      '"mcscf": {"avas": {"orbitals": ["N 2p"], "cutoff": 0.2}}', &
                      "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "a misspelled setting inside the avas block should be refused")
   end subroutine test_avas_keywords

   subroutine test_gdm_keywords(error)
      !! `keywords.scf.gdm` and its two knobs
      !!
      !! Off by default, and the defaults of the two thresholds are the shared
      !! constants rather than a second copy in the reader: a deck that names
      !! only `gdm` has to hand over where terco's does.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"scf": {"gdm": true, "gdm_start": 5.0e-2, '// &
                      '"gdm_max_rotation": 0.1}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%scf_gdm, "the request should be read")
      if (allocated(error)) return
      call check(error, close_enough(config%scf_gdm_start, 5.0e-2_dp), &
                 "the handover threshold should be read")
      if (allocated(error)) return
      call check(error, close_enough(config%scf_gdm_max_rotation, 0.1_dp), &
                 "the rotation cap should be read")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"scf": {"maxiter": 50}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%scf_gdm, "direct minimisation defaults off")
      if (allocated(error)) return
      call check(error, close_enough(config%scf_gdm_start, DEFAULT_GDM_START), &
                 "the handover defaults to the shared constant")
      if (allocated(error)) return
      call check(error, close_enough(config%scf_gdm_max_rotation, &
                                     DEFAULT_GDM_MAX_ROTATION), &
                 "the rotation cap defaults to the shared constant")
      if (allocated(error)) return

      ! A misspelling is refused by the schema rather than read as absent.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"scf": {"gdm_begin": 0.1}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "an unknown gdm key should be refused")
   end subroutine test_gdm_keywords

   subroutine test_stability_keywords(error)
      !! `keywords.scf.stability` and the two knobs on the eigensolve
      !!
      !! The keyword asks a question about the reference rather than about the
      !! iteration, so it is off by default and a deck that does not mention it
      !! must not pay for it. That default is the thing worth pinning: the
      !! analysis is one Fock build per Davidson iteration on a calculation
      !! that has already produced its energy.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"scf": {"stability": true, "stability_tolerance": 1.0e-7, '// &
                      '"stability_maxiter": 250}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%scf_stability, "the request should be read")
      if (allocated(error)) return
      call check(error, close_enough(config%scf_stability_tolerance, 1.0e-7_dp), &
                 "the eigensolve tolerance should be read")
      if (allocated(error)) return
      call check(error, config%scf_stability_maxiter == 250, &
                 "the iteration cap should be read")
      if (allocated(error)) return

      ! Never mentioned: the defaults are the ones in the type, not a second
      ! copy written into the reader.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"scf": {"maxiter": 50}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%scf_stability, "the analysis defaults off")
      if (allocated(error)) return
      call check(error, close_enough(config%scf_stability_tolerance, &
                                     DEFAULT_STABILITY_TOL), &
                 "the default tolerance is the one in mqc_calculation_defaults")
      if (allocated(error)) return
      call check(error, config%scf_stability_maxiter == DEFAULT_STABILITY_MAX_ITER, &
                 "the default iteration cap is the one in mqc_calculation_defaults")
   end subroutine test_stability_keywords

   subroutine test_scf_exchange(error)
      !! `keywords.scf.exchange`: "exact" by default, "cosx" on request, and refused
      !! wherever chain-of-spheres exchange is not implemented
      !!
      !! The refusals are the larger half. The keyword selects an approximation
      !! that exists for one kind of run -- a restricted Hartree-Fock or DFT
      !! energy with a fitted Coulomb matrix -- and a deck that asks for it
      !! anywhere else must stop here, by name, and not run with the exact
      !! exchange while reporting nothing.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      character(len=*), parameter :: FITTED = &
                                     '"method": "hf", "basis": "sto-3g", "aux_basis": "def2-universal-jkfit"'
      character(len=*), parameter :: COSX = '"scf": {"density_fitting": true, "exchange": "cosx"}'

      ! Absent: exact.
      call write_deck(FITTED, "Energy", '"scf": {"density_fitting": true}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%scf_cosx, "the exchange should default to exact")
      if (allocated(error)) return

      ! Asked for, where it is implemented.
      call write_deck(FITTED, "Energy", COSX, "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%scf_cosx, "'cosx' should have been read")
      if (allocated(error)) return

      ! Spelled out, and in another case.
      call write_deck(FITTED, "Energy", &
                      '"scf": {"density_fitting": true, "exchange": "Exact"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%scf_cosx, "'Exact' should read as exact")
      if (allocated(error)) return

      ! A value that is neither. The checks from here on also read the
      ! message, so a deck refused for some unrelated reason does not pass.
      call write_deck(FITTED, "Energy", &
                      '"scf": {"density_fitting": true, "exchange": "sometimes"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "an unknown exchange was accepted")
      if (allocated(error)) return

      ! Without the fitted Coulomb matrix it pairs with.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"scf": {"exchange": "cosx"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error() .and. &
                 index(parse_error%get_message(), "cosx") > 0, &
                 "cosx without density fitting was accepted")
      if (allocated(error)) return

      ! A derivative.
      call write_deck(FITTED, "Gradient", COSX, "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error() .and. &
                 index(parse_error%get_message(), "cosx") > 0, &
                 "cosx with a gradient was accepted")
      if (allocated(error)) return

      ! A correlated method.
      call write_deck('"method": "mp2", "basis": "sto-3g", "aux_basis": "def2-universal-jkfit"', &
                      "Energy", COSX, "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error() .and. &
                 index(parse_error%get_message(), "cosx") > 0, &
                 "cosx with MP2 was accepted")
      if (allocated(error)) return

      ! Things that rebuild the exchange their own way.
      call write_deck(FITTED, "Energy", &
                      '"scf": {"density_fitting": true, "exchange": "cosx"}, '// &
                      '"neo": {"quantum_nuclei": [0]}', &
                      "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error() .and. &
                 index(parse_error%get_message(), "cosx") > 0 .and. &
                 index(parse_error%get_message(), "keywords.neo") > 0, &
                 "cosx with quantum nuclei was accepted")
      if (allocated(error)) return

      call write_deck(FITTED, "Energy", &
                      '"scf": {"density_fitting": true, "exchange": "cosx", "second_order": true}', &
                      "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error() .and. &
                 index(parse_error%get_message(), "cosx") > 0, &
                 "cosx with a second-order SCF was accepted")
      if (allocated(error)) return

      call write_deck(FITTED, "Energy", &
                      '"scf": {"density_fitting": true, "exchange": "cosx", "stability": true}', &
                      "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error() .and. &
                 index(parse_error%get_message(), "cosx") > 0, &
                 "cosx with a stability analysis was accepted")
      if (allocated(error)) return

      call write_deck(FITTED//', "unrestricted": true', "Energy", COSX, "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error() .and. &
                 index(parse_error%get_message(), "cosx") > 0, &
                 "cosx with an unrestricted reference was accepted")
      if (allocated(error)) return

      ! The grids. Level 2 with the final grid on is the default, and it has
      ! to be the kernel's own default or a deck that says nothing and a
      ! caller that passes nothing would disagree.
      call write_deck(FITTED, "Energy", COSX, "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%scf_cosx_grid == DEFAULT_COSX_GRID, &
                 "the default exchange grid is not the shared default level")
      if (allocated(error)) return
      call check(error, config%scf_cosx_final_grid, "the final grid should default on")
      if (allocated(error)) return

      call write_deck(FITTED, "Energy", '"scf": {"density_fitting": true, '// &
                      '"exchange": "cosx", "cosx_grid": 3, "cosx_final_grid": false}', &
                      "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%scf_cosx_grid == 3, "cosx_grid should have been read")
      if (allocated(error)) return
      call check(error,.not. config%scf_cosx_final_grid, "cosx_final_grid should have been read")
      if (allocated(error)) return

      call write_deck(FITTED, "Energy", '"scf": {"density_fitting": true, '// &
                      '"exchange": "cosx", "cosx_grid": 4}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "a grid level that does not exist was accepted")
      if (allocated(error)) return

      ! Named without the exchange they configure: read, carried, never used.
      call write_deck(FITTED, "Energy", '"scf": {"density_fitting": true, "cosx_grid": 2}', &
                      "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error() .and. &
                 index(parse_error%get_message(), "cosx") > 0, &
                 "cosx_grid without cosx exchange was accepted")
   end subroutine test_scf_exchange

   subroutine test_second_order_keywords(error)
      !! `keywords.scf.second_order` and `soscf_start`
      !!
      !! Two defaults worth pinning, and each for its own reason.
      !! `second_order` is off because a Newton step costs several Fock builds
      !! and DIIS is cheaper on a well-behaved system. And `soscf_start` is the
      !! threshold that makes the second-order phase robust rather than
      !! divergent, so a deck that never writes it must still get a sensible
      !! one.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"scf": {"second_order": true, "soscf_start": 5.0e-3}', &
                      "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%scf_second_order, "the request should be read")
      if (allocated(error)) return
      call check(error, close_enough(config%scf_soscf_start, 5.0e-3_dp), &
                 "the handover threshold should be read")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"scf": {"maxiter": 50}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%scf_second_order, "the second-order SCF defaults off")
      if (allocated(error)) return
      call check(error, close_enough(config%scf_soscf_start, DEFAULT_SOSCF_START), &
                 "the default handover threshold is the one in "// &
                 "mqc_calculation_defaults")
      if (allocated(error)) return

      ! The other spelling of the same request. The reader carries the name
      ! through as a string and the backend resolves it -- which is where a
      ! misspelling is refused -- so what is pinned here is that the deck key
      ! reaches `scf_accelerator` intact and that naming it does not have to
      ! be paired with `second_order` to mean anything.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"scf": {"accelerator": "soscf"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, allocated(config%scf_accelerator), &
                 "the accelerator name should have been read")
      if (allocated(error)) return
      call check(error, config%scf_accelerator == "soscf", &
                 "'soscf' should reach the config as itself, not be rewritten; it "// &
                 "arrived as '"//config%scf_accelerator//"'")
      if (allocated(error)) return
      call check(error,.not. config%scf_second_order, "naming the accelerator must "// &
                 "not set `second_order` in the config: the two are resolved "// &
                 "together in the backend, where the reference is known and an "// &
                 "unrestricted one can be refused")
   end subroutine test_second_order_keywords

   subroutine test_diis_keywords(error)
      !! `keywords.scf.diis` and `keywords.scf.diis_size`
      !!
      !! Both fields existed all the way down to `scf_config_t` and nothing
      !! read them, so every SCF ever run used a subspace of eight whatever the
      !! deck said -- and a deck that said something got no error either, since
      !! the schema simply did not know the keys. That is the failure this
      !! guards: a keyword that is accepted, plumbed, and ignored.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"scf": {"diis_size": 16}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%scf_diis_size == 16, "the subspace size should be read")
      if (allocated(error)) return
      call check(error, config%scf_use_diis, "DIIS should still be on")
      if (allocated(error)) return

      ! Off, which is a diagnostic rather than a setting.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"scf": {"diis": false}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%scf_use_diis, "false should be read as false")
      if (allocated(error)) return

      ! Never mentioned: the defaults are the ones in the type, not a second
      ! copy written into the reader.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"scf": {"maxiter": 50}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%scf_use_diis, "DIIS defaults on")
      if (allocated(error)) return
      call check(error, config%scf_diis_size == 8, "the default subspace is eight")
   end subroutine test_diis_keywords

   subroutine test_incremental_fock_keyword(error)
      !! `keywords.scf.incremental_fock`
      !!
      !! The switch exists so that "is the incremental build doing this?" can be
      !! answered from a deck rather than by rebuilding the binary. That makes
      !! the default the load-bearing part: an SCF that quietly stopped building
      !! incrementally would lose most of its speed with nothing to say so, and
      !! one that could not be turned off leaves a stalling run with no way to
      !! rule the correction out.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"scf": {"incremental_fock": false}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%scf_incremental_fock, "false should be read as false")
      if (allocated(error)) return

      ! Never mentioned: on, from the default in the type rather than a second
      ! copy written into the reader.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"scf": {"maxiter": 50}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%scf_incremental_fock, "incremental building defaults on")
      if (allocated(error)) return

      ! Spelled true explicitly, which a deck pinning the default would do.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"scf": {"incremental_fock": true}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%scf_incremental_fock, "true should be read as true")
   end subroutine test_incremental_fock_keyword

   subroutine test_fukui_scf_inherit(error)
      !! An absent `properties.fukui.scf` leaves the ions on `keywords.scf`
      !!
      !! This is the whole reason the group replaced three sentinel fields. The
      !! ions are a second SCF beside the neutral, and a deck that says nothing
      !! about them must converge them the way it asked for the neutral -- not
      !! the way the type defaults happen to read.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"scf": {"maxiter": 77, "level_shift": 0.25, "diis_size": 3}', &
                      "", two_atoms(), root='"properties": {"fukui": {"population": "chelpg"}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%fukui_scf%max_iter == 77, "maxiter did not inherit")
      if (allocated(error)) return
      call check(error, config%fukui_scf%level_shift == 0.25_dp, &
                 "level_shift did not inherit")
      if (allocated(error)) return
      call check(error, config%fukui_scf%diis_size == 3, "diis_size did not inherit")
      if (allocated(error)) return
      call check(error, config%fukui_scf%inherit_scf, "inherit_scf defaults true")
   end subroutine test_fukui_scf_inherit

   subroutine test_fukui_population_default(error)
      !! An empty `properties.fukui` condenses by Hirshfeld
      !!
      !! The one scheme whose weights are the same for all three states, so the
      !! default is the one whose indices are a share of the density difference
      !! itself rather than a difference of two separate fits.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", "", "", two_atoms(), &
                      root='"properties": {"fukui": {}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, allocated(config%fukui_population), "the analysis was not requested")
      if (allocated(error)) return
      call check(error, config%fukui_population, "hirshfeld", "the default population")
   end subroutine test_fukui_population_default

   subroutine test_fukui_scf_override(error)
      !! A named key wins; its neighbours still inherit
      !!
      !! The half that a plain extended type could not express. Naming one
      !! setting for the ions must not silently reset the rest to type
      !! defaults, which is what would happen if "unset" were decided by
      !! comparing against a default rather than by seeding first.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"scf": {"maxiter": 77, "level_shift": 0.25, "diis_size": 3}', &
                      "", two_atoms(), &
                      root='"properties": {"fukui": {"population": "chelpg", '// &
                      '"scf": {"maxiter": 250, "accelerator": "ediis"}}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%fukui_scf%max_iter == 250, "the named maxiter must win")
      if (allocated(error)) return
      call check(error, config%fukui_scf%accelerator == "ediis", "accelerator")
      if (allocated(error)) return
      ! Not named, so still the neutral's -- not the 0.0 and 8 of the type.
      call check(error, config%fukui_scf%level_shift == 0.25_dp, &
                 "an unnamed neighbour must keep the inherited value")
      if (allocated(error)) return
      call check(error, config%fukui_scf%diis_size == 3, &
                 "an unnamed neighbour must keep the inherited value")
      if (allocated(error)) return
      ! The neutral is untouched by any of it.
      call check(error, config%scf_maxiter == 77, "the neutral must not move")
   end subroutine test_fukui_scf_override

   subroutine test_fukui_scf_guess_spelling(error)
      !! The ions inherit `keywords.guess.type`, not only `keywords.scf.guess`
      !!
      !! There are two spellings for the neutral's guess -- `keywords.scf.guess`
      !! is superseded and `keywords.guess.type` is current -- and
      !! `config_to_driver` resolves them in that order. Seeding from only the
      !! superseded one left a deck written the current way inheriting twelve
      !! keys and silently not the thirteenth: the ladder came across while the
      !! guess that selects it stayed `auto`.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      ! The current spelling, on its own.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"guess": {"type": "gwh"}', "", two_atoms(), &
                      root='"properties": {"fukui": {"population": "chelpg"}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%fukui_scf%guess == "gwh", &
                 "keywords.guess.type must reach the ions")
      if (allocated(error)) return

      ! The superseded spelling still works.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"scf": {"guess": "core"}', "", two_atoms(), &
                      root='"properties": {"fukui": {"population": "chelpg"}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%fukui_scf%guess == "core", &
                 "keywords.scf.guess must still reach the ions")
      if (allocated(error)) return

      ! And the ions may still name their own, which beats either.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"guess": {"type": "gwh"}', "", two_atoms(), &
                      root='"properties": {"fukui": {"population": "chelpg", '// &
                      '"scf": {"guess": "sad"}}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%fukui_scf%guess == "sad", &
                 "the ions' own guess must win over the inherited one")
   end subroutine test_fukui_scf_guess_spelling

   subroutine test_fukui_scf_no_inherit(error)
      !! `inherit_scf: false` falls back to the defaults, not to the neutral
      !!
      !! For a neutral converged tightly, or with an accelerator chosen for it,
      !! where carrying that onto a charged species is the wrong start. What it
      !! changes is only the fallback: a key the object names still wins.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"scf": {"maxiter": 77, "level_shift": 0.25, "diis_size": 3}', &
                      "", two_atoms(), &
                      root='"properties": {"fukui": {"population": "chelpg", '// &
                      '"scf": {"inherit_scf": false, "level_shift": 0.5}}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%fukui_scf%inherit_scf, "inherit_scf must read false")
      if (allocated(error)) return
      call check(error, config%fukui_scf%max_iter == 100, &
                 "an unnamed key must fall back to the default, not the neutral")
      if (allocated(error)) return
      call check(error, config%fukui_scf%diis_size == 8, &
                 "an unnamed key must fall back to the default, not the neutral")
      if (allocated(error)) return
      call check(error, config%fukui_scf%level_shift == 0.5_dp, &
                 "a named key wins whatever inherit_scf says")
   end subroutine test_fukui_scf_no_inherit

   subroutine test_convergence_metric(error)
      !! `keywords.scf.convergence_metric` reaches the config
      !!
      !! The fifth step AGENTS.md asks for. A key added everywhere but here is
      !! one nothing would notice losing.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"scf": {"convergence_metric": "commutator"}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, allocated(config%scf_convergence_metric), &
                 "the metric must reach the config")
      if (allocated(error)) return
      call check(error, config%scf_convergence_metric == "commutator", "commutator")
      if (allocated(error)) return

      ! Unmentioned stays unallocated, so the default in the method layer is
      ! the single copy rather than one written again here.
      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"scf": {"maxiter": 50}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. allocated(config%scf_convergence_metric), &
                 "an unmentioned metric must not be invented")
   end subroutine test_convergence_metric

   subroutine test_restricted_open(error)
      !! `model.restricted_open` is read, defaults to off, and is refused
      !! beside `model.unrestricted`: the two are different wavefunctions for
      !! one open shell, and a deck naming both has not chosen.
      type(error_type), allocatable, intent(out) :: error

      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "hf", "basis": "6-31g"', "Energy", "", "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%restricted_open, &
                 "restricted_open must default to off")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "6-31g", "restricted_open": true', &
                      "Energy", "", "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%restricted_open, "model.restricted_open was not read")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "6-31g", "restricted_open": true, '// &
                      '"unrestricted": true', "Energy", "", "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error() .and. &
                 index(parse_error%get_message(), "restricted_open") > 0, &
                 "restricted_open beside unrestricted was accepted")
      if (allocated(error)) return

      ! Under the SCF settings it is an unknown key, as `unrestricted` is.
      call write_deck('"method": "hf", "basis": "6-31g"', "Energy", &
                      '"scf": {"restricted_open": true}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "keywords.scf.restricted_open must not be accepted")
   end subroutine test_restricted_open

   subroutine test_nmr_request(error)
      !! `properties.nmr` is a request by its presence, like `charges`: an
      !! empty object asks for shieldings, an absent one does not, and it
      !! takes no settings, so a key inside it is refused rather than ignored.
      type(error_type), allocatable, intent(out) :: error

      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "hf", "basis": "6-31g"', "Energy", "", "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%nmr_shielding, "shieldings must be off by default")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "6-31g"', "Energy", "", "", two_atoms(), &
                      root='"properties": {"nmr": {}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%nmr_shielding, "properties.nmr was not read")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "6-31g"', "Energy", "", "", two_atoms(), &
                      root='"properties": {"nmr": {"gauge": "common"}}')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "an unknown key under properties.nmr was accepted")
      if (allocated(error)) return

      ! The spin-spin couplings are asked for the same way, separately: a
      ! deck may want either without the other.
      call check(error,.not. config%spin_spin_coupling, &
                 "couplings were switched on by a shielding request")
      if (allocated(error)) return
      call write_deck('"method": "hf", "basis": "6-31g"', "Energy", "", "", two_atoms(), &
                      root='"properties": {"spin_spin_coupling": {}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%spin_spin_coupling .and. .not. config%nmr_shielding, &
                 "properties.spin_spin_coupling was not read on its own")
      if (allocated(error)) return
      call write_deck('"method": "hf", "basis": "6-31g"', "Energy", "", "", two_atoms(), &
                      root='"properties": {"spin_spin_coupling": {"terms": "all"}}')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "an unknown key under properties.spin_spin_coupling was accepted")
      if (allocated(error)) return

      ! The polarizability, likewise its own request: the object is the
      ! whole of it, and a key under it is refused.
      call check(error,.not. config%polarizability, &
                 "the polarizability was switched on by another property's request")
      if (allocated(error)) return
      call write_deck('"method": "hf", "basis": "6-31g"', "Energy", "", "", two_atoms(), &
                      root='"properties": {"polarizability": {}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%polarizability .and. .not. config%nmr_shielding &
                 .and. .not. config%spin_spin_coupling, &
                 "properties.polarizability was not read on its own")
      if (allocated(error)) return
      call write_deck('"method": "hf", "basis": "6-31g"', "Energy", "", "", two_atoms(), &
                      root='"properties": {"polarizability": {"frequency": 0.1}}')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), &
                 "an unknown key under properties.polarizability was accepted")
   end subroutine test_nmr_request

   subroutine test_raman_request(error)
      !! `properties.raman` is a request by its presence and belongs to a
      !! Hessian run: the activities are per normal mode, so on any other
      !! driver there is nothing to attach them to and the deck is refused
      !! rather than run without them.
      type(error_type), allocatable, intent(out) :: error

      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "hf", "basis": "6-31g"', "Hessian", "", "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%raman, "Raman must be off by default")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "6-31g"', "Hessian", "", "", two_atoms(), &
                      root='"properties": {"raman": {}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%raman, "properties.raman was not read")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "6-31g"', "Energy", "", "", two_atoms(), &
                      root='"properties": {"raman": {}}')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error() .and. &
                 index(parse_error%get_message(), "Hessian") > 0, &
                 "properties.raman on an energy run was accepted")
      if (allocated(error)) return

      ! The default method is the analytic one, the others are selectable,
      ! and an unknown one is refused with the names in the message.
      call write_deck('"method": "hf", "basis": "6-31g"', "Hessian", "", "", two_atoms(), &
                      root='"properties": {"raman": {}}')
      call read_deck(config, parse_error)
      call check(error, config%raman_method == RAMAN_METHOD_ANALYTIC, &
                 "the Raman method must default to the analytic one")
      if (allocated(error)) return
      call write_deck('"method": "hf", "basis": "6-31g"', "Hessian", "", "", two_atoms(), &
                      root='"properties": {"raman": {"method": "displacements"}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error() &
                 .and. config%raman_method == RAMAN_METHOD_DISPLACEMENTS, &
                 "properties.raman.method was not read")
      if (allocated(error)) return
      call write_deck('"method": "hf", "basis": "6-31g"', "Hessian", "", "", two_atoms(), &
                      root='"properties": {"raman": {"method": "field"}}')
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error() &
                 .and. config%raman_method == RAMAN_METHOD_FIELD, &
                 "properties.raman.method 'field' was not read")
      if (allocated(error)) return
      call write_deck('"method": "hf", "basis": "6-31g"', "Hessian", "", "", two_atoms(), &
                      root='"properties": {"raman": {"method": "numerical"}}')
      call read_deck(config, parse_error)
      call check(error, parse_error%has_error() .and. &
                 index(parse_error%get_message(), "displacements") > 0, &
                 "an unknown Raman method was accepted")
   end subroutine test_raman_request

   subroutine test_maxiter_named(error)
      !! Whether the deck named `keywords.scf.maxiter`, not just its value
      !!
      !! MAKEFP defaults to 200 iterations where the shared default is 100, so
      !! it has to tell "the deck asked for 100" from "the deck said nothing".
      !! Only the flag carries that, and the value alone cannot.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"scf": {"maxiter": 100}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%scf_maxiter_set, &
                 "a deck naming maxiter must set the flag, even at the default value")
      if (allocated(error)) return

      call write_deck('"method": "hf", "basis": "sto-3g"', "Energy", &
                      '"scf": {"tolerance": 1e-8}', "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. config%scf_maxiter_set, &
                 "a deck that never mentions maxiter must not set the flag")
   end subroutine test_maxiter_named

   subroutine test_malformed(error)
      !! Broken JSON is a parse error, not a crash or a half-filled config
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(error_t) :: parse_error
      integer :: unit

      open (newunit=unit, file=DECK, status="replace", action="write")
      write (unit, "(A)") '{"schema": {"name": "mqc-frag",'
      close (unit)

      call read_deck(config, parse_error)
      call check(error, parse_error%has_error(), "malformed JSON should fail cleanly")
   end subroutine test_malformed

   pure function close_enough(a, b) result(same)
      real(dp), intent(in) :: a, b
      logical :: same
      same = abs(a - b) <= 1.0e-10_dp*max(1.0_dp, abs(b))
   end function close_enough

   subroutine remove_deck()
      !! Delete the scratch deck
      !!
      !! Called from the driver rather than from each test, so it runs whether
      !! or not a test returned early. It matters more here than for most
      !! scratch files: one case deliberately writes malformed JSON, and a
      !! leftover copy trips the repository's check-json hook.
      integer :: unit
      logical :: exists

      inquire (file=DECK, exist=exists)
      if (.not. exists) return
      open (newunit=unit, file=DECK, status="old")
      close (unit, status="delete")
   end subroutine remove_deck

   subroutine test_composite_defaults(error)
      !! `driver: "Composite"` with nothing but the method
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(driver_config_t) :: driver_config
      type(error_t) :: parse_error

      call write_deck('"method": "ri-mp2", "unrestricted": true', "Composite", "", "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, config%calc_type, CALC_TYPE_COMPOSITE)
      if (allocated(error)) return
      call check(error, config%basis, "cc-pvtz", "the geometry basis")
      if (allocated(error)) return
      call check(error, config%corr_aux_basis, "cc-pvtz-rifit", "and its fitting set")
      if (allocated(error)) return
      call check(error, config%composite%optimize .and. config%composite%frequencies &
                 .and. config%composite%core_valence, "every step is on by default")
      if (allocated(error)) return
      call check(error, trim(config%composite%cbs_basis(2)), "aug-cc-pvqz")
      if (allocated(error)) return

      call config_to_driver(config, driver_config, error=parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
   end subroutine test_composite_defaults

   subroutine test_composite_block(error)
      !! Every key of `keywords.composite` reaches the driver configuration
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(driver_config_t) :: driver_config
      type(error_t) :: parse_error

      call write_deck('"method": "ri-mp2", "basis": "cc-pvdz", "aux_basis": "cc-pvdz-rifit"', &
                      "Composite", '"composite": {"optimize": false, "frequencies": false, '// &
                      '"frequency_scale": 0.95, "symmetry_number": 2, '// &
                      '"cbs_basis": ["cc-pVDZ", "cc-pVTZ"], "cc_basis": "cc-pVDZ", '// &
                      '"core_valence": false, "core_valence_basis": "cc-pwCVTZ"}', &
                      "", two_atoms())
      call read_deck(config, parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call config_to_driver(config, driver_config, error=parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return

      associate (c => driver_config%composite)
         call check(error,.not. (c%optimize .or. c%frequencies .or. c%core_valence), &
                    "three steps switched off")
         if (allocated(error)) return
         call check(error, c%frequency_scale, 0.95_dp, thr=1.0e-14_dp)
         if (allocated(error)) return
         call check(error, c%symmetry_number, 2)
         if (allocated(error)) return
         call check(error, trim(c%cbs_basis(1)), "cc-pvdz")
         if (allocated(error)) return
         call check(error, trim(c%cbs_basis(2)), "cc-pvtz")
         if (allocated(error)) return
         call check(error, trim(c%cc_basis), "cc-pvdz")
         if (allocated(error)) return
         call check(error, trim(c%core_valence_basis), "cc-pwcvtz")
      end associate
   end subroutine test_composite_block

   subroutine test_composite_refusals(error)
      !! What the recipe cannot honour is refused, with the reason in the message
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: RI_MP2 = '"method": "ri-mp2"'

      call refuse(RI_MP2, "Energy", '"composite": {}', "only read by driver")
      call refuse(RI_MP2, "Composite", '"composite": {"scale": 1.0}', "scale")
      call refuse(RI_MP2, "Composite", '"composite": {"cbs_basis": ["cc-pvtz"]}', "two basis sets")
      call refuse(RI_MP2, "Composite", '"composite": {"cbs_basis": ["cc-pvqz", "cc-pvtz"]}', &
                  "consecutive")
      call refuse('"method": "hf", "basis": "cc-pvdz"', "Composite", "", "ri-mp2")
      call refuse('"method": "mp2", "basis": "cc-pvdz"', "Composite", "", "ri-mp2")
      call refuse('"method": "ri-ccsd(t)", "basis": "cc-pvdz"', "Composite", "", "ri-mp2")
      call refuse(RI_MP2, "Composite", '"correlation": {"freeze_core": false}', "core_valence")
      call refuse(RI_MP2//', "aux_basis": "def2-universal-jkfit"', "Composite", &
                  '"scf": {"density_fitting": true}, "correlation": {"aux_basis": "cc-pvtz-rifit"}', &
                  "exact Hartree-Fock")
      call refuse(RI_MP2//', "restricted_open": true', "Composite", "", "unrestricted reference")

   contains

      subroutine refuse(model, driver, keywords, reason)
         !! The deck is refused by the reader or the adapter, naming `reason`
         character(len=*), intent(in) :: model, driver, keywords, reason
         type(mqc_config_t) :: config
         type(driver_config_t) :: driver_config
         type(error_t) :: refusal

         if (allocated(error)) return
         call write_deck(model, driver, keywords, "", two_atoms())
         call read_deck(config, refusal)
         if (.not. refusal%has_error()) then
            call config_to_driver(config, driver_config, error=refusal)
         end if
         call check(error, refusal%has_error(), "accepted: "//model//" "//keywords)
         if (allocated(error)) return
         call check(error, index(refusal%get_message(), reason) > 0, &
                    "'"//reason//"' is not in: "//refusal%get_message())
      end subroutine refuse

   end subroutine test_composite_refusals

end module test_mqc_json_reader

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_json_reader, only: collect_mqc_json_reader_tests, remove_deck
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0

   testsuites = [ &
                new_testsuite("mqc_json_reader", collect_mqc_json_reader_tests) &
                ]

   do is = 1, size(testsuites)
      write (*, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   call remove_deck()

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if

end program tester
