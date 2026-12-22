module test_mqc_config_adapter
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use mqc_config_types, only: input_fragment_t, mqc_config_t
   use mqc_config_adapter, only: check_fragment_overlap, config_to_driver, driver_config_t, &
                                 check_pieda_support, functional_ignored_warning
   use mqc_optimizer_types, only: OPT_TARGET_MINIMUM, OPT_TARGET_SADDLE, &
                                  OPT_TARGET_CONICAL, CONICAL_METHOD_PENALTY, &
                                  CONICAL_METHOD_PROJECTION
   use mqc_method_types, only: METHOD_TYPE_GFN2, METHOD_TYPE_DFT, METHOD_TYPE_HF, &
                               method_type_from_string
   use mqc_calc_types, only: CALC_TYPE_ENERGY, CALC_TYPE_OPTIMIZE, CALC_TYPE_GRADIENT, &
                             CALC_TYPE_HESSIAN, CALC_TYPE_INTERACTION_ENERGY
   use mqc_dispersion_apply, only: dispersion_kind_available, dispersion_kind_option
   use mqc_error, only: error_t
   use pic_types, only: dp
   implicit none
   private
   public :: collect_mqc_config_adapter_tests

contains

   !! Collect all exported unit tests
   subroutine collect_mqc_config_adapter_tests(testsuite)
      !! Collection of tests
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("no_overlap_detection", test_no_overlap), &
                  new_unittest("overlap_detection", test_overlap_detected), &
                  new_unittest("single_fragment_no_overlap", test_single_fragment), &
                  new_unittest("driver_global_groups", test_driver_global_groups), &
                  new_unittest("driver_nodes_per_group", test_driver_nodes_per_group), &
                  new_unittest("hessian_displacement_reaches_the_method", &
                               test_hessian_displacement), &
                  new_unittest("saddle_target_reaches_driver", test_saddle_target), &
                  new_unittest("saddle_needs_a_saddle_algorithm", test_saddle_algorithm), &
                  new_unittest("unknown_target_refused", test_unknown_target), &
                  new_unittest("conical_search_reaches_driver", test_conical_reaches_driver), &
                  new_unittest("conical_search_refusals", test_conical_refusals), &
                  new_unittest("conical_keys_need_the_target", test_conical_stray_keys), &
                  new_unittest("driver_cartesian", test_driver_cartesian), &
                  new_unittest("driver_cartesian_default", test_driver_cartesian_default), &
                  new_unittest("driver_carries_maxiter_named_flag", test_driver_maxiter_named), &
                  new_unittest("fragmentation_method_selects_the_expansion", test_frag_method), &
                  new_unittest("fragmentation_method_refuses_nonsense", test_frag_method_bad), &
                  new_unittest("local_correlation_reaches_the_method", test_local_correlation), &
                  new_unittest("excited_states_reach_the_method", test_excited_states), &
                  new_unittest("pieda_is_silent_when_off", test_pieda_off_is_silent), &
                  new_unittest("pieda_allowed_under_fmo_energy", test_pieda_allowed), &
                  new_unittest("pieda_allowed_under_fmo_interaction_energy", &
                               test_pieda_allowed_interaction), &
                  new_unittest("pieda_refuses_efmo", test_pieda_refuses_efmo), &
                  new_unittest("pieda_refuses_ee_mbe", test_pieda_refuses_ee_mbe), &
                  new_unittest("pieda_refuses_plain_mbe", test_pieda_refuses_mbe), &
                  new_unittest("pieda_refuses_gradient_and_hessian", &
                               test_pieda_refuses_gradient_hessian), &
                  new_unittest("pieda_dispersion_needs_pieda_itself", &
                               test_pieda_dispersion_needs_pieda), &
                  new_unittest("pieda_dispersion_is_silent_when_none", &
                               test_pieda_dispersion_none_is_silent), &
                  new_unittest("pieda_dispersion_refuses_a_build_without_the_library", &
                               test_pieda_dispersion_refuses_missing_library), &
                  new_unittest("mp2_warns_that_a_functional_is_ignored", test_mp2_functional_warns), &
                  new_unittest("every_mp2_spelling_warns", test_mp2_spellings_warn), &
                  new_unittest("mp2_without_a_functional_is_silent", test_mp2_no_functional_silent), &
                  new_unittest("dft_with_a_double_hybrid_is_silent", test_dft_double_hybrid_silent), &
                  new_unittest("dft_and_hf_do_not_warn", test_other_methods_silent), &
                  new_unittest("coupled_cluster_warns_and_names_the_method", test_cc_functional_warns) &
                  ]
   end subroutine collect_mqc_config_adapter_tests

   subroutine test_no_overlap(error)
      !! Test that non-overlapping fragments pass validation
      type(error_type), allocatable, intent(out) :: error
      type(input_fragment_t), allocatable :: fragments(:)
      type(error_t) :: parse_error

      ! Create two non-overlapping fragments
      allocate (fragments(2))

      ! Fragment 1: atoms 0, 1, 2
      allocate (fragments(1)%indices(3))
      fragments(1)%indices = [0, 1, 2]
      fragments(1)%charge = 0
      fragments(1)%multiplicity = 1

      ! Fragment 2: atoms 3, 4, 5
      allocate (fragments(2)%indices(3))
      fragments(2)%indices = [3, 4, 5]
      fragments(2)%charge = 0
      fragments(2)%multiplicity = 1

      ! Check for overlap - should find none
      call check_fragment_overlap(fragments, 2, parse_error)

      call check(error,.not. parse_error%has_error(), "Non-overlapping fragments should pass validation: "//parse_error%get_full_trace())
      if (allocated(error)) return

      ! Clean up
      call fragments(1)%destroy()
      call fragments(2)%destroy()
      deallocate (fragments)
   end subroutine test_no_overlap

   subroutine test_overlap_detected(error)
      !! Test that overlapping fragments are detected
      type(error_type), allocatable, intent(out) :: error
      type(input_fragment_t), allocatable :: fragments(:)
      type(error_t) :: parse_error

      ! Create two overlapping fragments
      allocate (fragments(2))

      ! Fragment 1: atoms 0, 1, 2
      allocate (fragments(1)%indices(3))
      fragments(1)%indices = [0, 1, 2]
      fragments(1)%charge = 0
      fragments(1)%multiplicity = 1

      ! Fragment 2: atoms 2, 3, 4 (overlaps on atom 2)
      allocate (fragments(2)%indices(3))
      fragments(2)%indices = [2, 3, 4]
      fragments(2)%charge = 0
      fragments(2)%multiplicity = 1

      ! Check for overlap - should detect it
      call check_fragment_overlap(fragments, 2, parse_error)

      call check(error, parse_error%has_error(), "Overlapping fragments should be detected")
      if (allocated(error)) return

      ! Check that error message mentions the overlapping atom
      call check(error, index(parse_error%get_message(), "atom 2") > 0, &
                 "Error message should mention overlapping atom")
      if (allocated(error)) return

      ! Clean up
      call fragments(1)%destroy()
      call fragments(2)%destroy()
      deallocate (fragments)
   end subroutine test_overlap_detected

   subroutine test_single_fragment(error)
      !! Test that a single fragment has no overlap (edge case)
      type(error_type), allocatable, intent(out) :: error
      type(input_fragment_t), allocatable :: fragments(:)
      type(error_t) :: parse_error

      ! Create a single fragment
      allocate (fragments(1))

      ! Fragment 1: atoms 0, 1, 2
      allocate (fragments(1)%indices(3))
      fragments(1)%indices = [0, 1, 2]
      fragments(1)%charge = 0
      fragments(1)%multiplicity = 1

      ! Check for overlap - single fragment should pass
      call check_fragment_overlap(fragments, 1, parse_error)

 call check(error,.not. parse_error%has_error(), "Single fragment should pass validation: "//parse_error%get_full_trace())
      if (allocated(error)) return

      ! Clean up
      call fragments(1)%destroy()
      deallocate (fragments)
   end subroutine test_single_fragment

   subroutine test_driver_global_groups(error)
      !! Test global_groups is copied into driver_config
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(driver_config_t) :: driver_config

      config%method = METHOD_TYPE_GFN2
      config%calc_type = CALC_TYPE_ENERGY
      config%nfrag = 0
      config%global_groups = 2
      config%nodes_per_group = 0

      call config_to_driver(config, driver_config)

      call check(error, driver_config%global_groups, 2, "global_groups should be copied")
      if (allocated(error)) return

      call check(error, driver_config%nodes_per_group, 0, "nodes_per_group should default to 0")
   end subroutine test_driver_global_groups

   subroutine frag_driver(method, driver_config, err)
      !! A fragmented deck naming `method`, through the adapter
      character(len=*), intent(in) :: method
      type(driver_config_t), intent(out) :: driver_config
      type(error_t), intent(inout) :: err

      type(mqc_config_t) :: config

      config%method = METHOD_TYPE_GFN2
      config%calc_type = CALC_TYPE_ENERGY
      config%nfrag = 0
      config%frag_method = method
      call config_to_driver(config, driver_config, error=err)
   end subroutine frag_driver

   subroutine test_frag_method(error)
      !! Each method reaches the two switches the driver actually branches on
      !!
      !! `method` was required, validated for presence and then never read --
      !! the expansion came from `expansion` and `allow_overlapping_fragments`
      !! instead -- two more ways to say the same thing, both now deleted.
      !! Every fragmented deck in the tree said "MBE", including the ones
      !! running FMO. These assert the key now decides, and is the only thing
      !! that does.
      type(error_type), allocatable, intent(out) :: error
      type(driver_config_t) :: dc
      type(error_t) :: err

      call frag_driver("mbe", dc, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, trim(dc%expansion_kind) == "mbe" .and. &
                 .not. dc%allow_overlapping_fragments, "mbe")
      if (allocated(error)) return

      call frag_driver("fmo", dc, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, trim(dc%expansion_kind) == "fmo", "fmo")
      if (allocated(error)) return

      call frag_driver("ee-mbe", dc, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, trim(dc%expansion_kind) == "ee-mbe", "ee-mbe")
      if (allocated(error)) return

      ! GMBE is the overlapping flag with the plain term builder, which is how
      ! the driver has always told the two apart.
      call frag_driver("gmbe", dc, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, dc%allow_overlapping_fragments .and. &
                 trim(dc%expansion_kind) == "mbe", "gmbe")
      if (allocated(error)) return

      ! Case and separator are not significant: decks in this tree write both
      ! "MBE" and "mbe", and the hyphen is the kind of thing typed either way.
      call frag_driver("EE_MBE", dc, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, trim(dc%expansion_kind) == "ee-mbe", "EE_MBE should read as ee-mbe")
   end subroutine test_frag_method

   subroutine test_frag_method_bad(error)
      !! A name with no expansion behind it is refused
      !!
      !! And, beside it, that a name which *does* have one is not: the two
      !! outcomes come from the same table, so a method added to the parser and
      !! forgotten in `fragmentation_method_implemented` fails here.
      type(error_type), allocatable, intent(out) :: error
      type(driver_config_t) :: dc
      type(error_t) :: err

      call frag_driver("wibble", dc, err)
      call check(error, err%has_error(), "an unknown method must be refused")
      if (allocated(error)) return
      call check(error, index(err%get_message(), "wibble") > 0, &
                 "the refusal must name the spelling used")
      if (allocated(error)) return
      call err%clear()

      ! `efmo` used to be refused here as reserved-but-unimplemented, which is
      ! a different fact from "no such method" and was checked as such. Phase 2
      ! built it, so what is asserted now is that it is accepted and that it
      ! resolves to its own expansion rather than falling back to `mbe` -- which
      ! is how a half-wired method would look: accepted, and running something
      ! else.
      call frag_driver("efmo", dc, err)
      call check(error,.not. err%has_error(), "efmo is implemented and must be "// &
                 "accepted: "//err%get_message())
      if (allocated(error)) return
      call check(error, trim(dc%expansion_kind) == "efmo", &
                 "efmo must resolve to its own expansion, not to "// &
                 trim(dc%expansion_kind))
      if (allocated(error)) return
      call check(error,.not. dc%allow_overlapping_fragments, &
                 "efmo fragments do not overlap")
      if (allocated(error)) return
      call err%clear()
   end subroutine test_frag_method_bad

   subroutine test_pieda_off_is_silent(error)
      !! `pieda` false raises nothing, whatever the expansion or driver --
      !! there is nothing for it to conflict with
      type(error_type), allocatable, intent(out) :: error
      type(driver_config_t) :: dc
      type(error_t) :: err, support_error

      call frag_driver("efmo", dc, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      dc%fmo_pieda = .false.
      call check_pieda_support(dc, support_error)
      call check(error,.not. support_error%has_error(), &
                 "pieda off must never be refused: "//support_error%get_message())
   end subroutine test_pieda_off_is_silent

   subroutine test_pieda_allowed(error)
      !! `pieda` under FMO with an energy driver is not refused
      type(error_type), allocatable, intent(out) :: error
      type(driver_config_t) :: dc
      type(error_t) :: err, support_error

      call frag_driver("fmo", dc, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      dc%fmo_pieda = .true.
      dc%calc_type = CALC_TYPE_ENERGY
      call check_pieda_support(dc, support_error)
      call check(error,.not. support_error%has_error(), &
                 "pieda under FMO with driver Energy must be allowed: "// &
                 support_error%get_message())
   end subroutine test_pieda_allowed

   subroutine test_pieda_allowed_interaction(error)
      !! `pieda` under FMO with driver InteractionEnergy is not refused: each
      !! of the reference's pairs is a pair PIEDA decomposes. The level is
      !! `check_interaction_energy_support`'s to hold, not this check's.
      type(error_type), allocatable, intent(out) :: error
      type(driver_config_t) :: dc
      type(error_t) :: err, support_error

      call frag_driver("fmo", dc, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      dc%fmo_pieda = .true.
      dc%calc_type = CALC_TYPE_INTERACTION_ENERGY
      call check_pieda_support(dc, support_error)
      call check(error,.not. support_error%has_error(), &
                 "pieda under FMO with driver InteractionEnergy must be allowed: "// &
                 support_error%get_message())
      if (allocated(error)) return

      ! The expansion is still checked first: EE-MBE's pair term is not one
      ! PIEDA can decompose, whichever driver asks.
      call err%clear()
      call support_error%clear()
      call frag_driver("ee-mbe", dc, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      dc%fmo_pieda = .true.
      dc%calc_type = CALC_TYPE_INTERACTION_ENERGY
      call check_pieda_support(dc, support_error)
      call check(error, support_error%has_error(), &
                 "pieda under EE-MBE must be refused for InteractionEnergy too")
      if (allocated(error)) return
      call check(error, index(support_error%get_message(), "EE-MBE") > 0, &
                 "the refusal should name EE-MBE: "//support_error%get_message())
   end subroutine test_pieda_allowed_interaction

   subroutine test_pieda_refuses_efmo(error)
      !! `pieda` under EFMO is refused by name, as "not yet supported"
      !!
      !! EFMO never reaches `mqc_czt_fmo`'s own refusal (it returns from
      !! `run_calculation` before that expansion is even built), so this
      !! earlier check is the only one that catches it.
      type(error_type), allocatable, intent(out) :: error
      type(driver_config_t) :: dc
      type(error_t) :: err, support_error

      call frag_driver("efmo", dc, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      dc%fmo_pieda = .true.
      dc%calc_type = CALC_TYPE_ENERGY
      call check_pieda_support(dc, support_error)
      call check(error, support_error%has_error(), "pieda under EFMO must be refused")
      if (allocated(error)) return
      call check(error, index(support_error%get_message(), "EFMO") > 0, &
                 "the refusal should name EFMO")
      if (allocated(error)) return
      call check(error, index(support_error%get_message(), "not yet supported") > 0, &
                 "the refusal should say EFMO is not yet supported")
   end subroutine test_pieda_refuses_efmo

   subroutine test_pieda_refuses_ee_mbe(error)
      !! `pieda` under EE-MBE is refused by name: its pair term counts the
      !! I-J point-charge interaction twice
      type(error_type), allocatable, intent(out) :: error
      type(driver_config_t) :: dc
      type(error_t) :: err, support_error

      call frag_driver("ee-mbe", dc, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      dc%fmo_pieda = .true.
      dc%calc_type = CALC_TYPE_ENERGY
      call check_pieda_support(dc, support_error)
      call check(error, support_error%has_error(), "pieda under EE-MBE must be refused")
      if (allocated(error)) return
      call check(error, index(support_error%get_message(), "EE-MBE") > 0, &
                 "the refusal should name EE-MBE")
   end subroutine test_pieda_refuses_ee_mbe

   subroutine test_pieda_refuses_mbe(error)
      !! `pieda` under plain MBE (or GMBE) is refused: neither reaches
      !! `mqc_czt_fmo`, so the flag would otherwise be silently ignored
      type(error_type), allocatable, intent(out) :: error
      type(driver_config_t) :: dc
      type(error_t) :: err, support_error

      call frag_driver("mbe", dc, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      dc%fmo_pieda = .true.
      dc%calc_type = CALC_TYPE_ENERGY
      call check_pieda_support(dc, support_error)
      call check(error, support_error%has_error(), "pieda under plain MBE must be refused")
      if (allocated(error)) return
      call err%clear()
      call support_error%clear()

      call frag_driver("gmbe", dc, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      dc%fmo_pieda = .true.
      dc%calc_type = CALC_TYPE_ENERGY
      call check_pieda_support(dc, support_error)
      call check(error, support_error%has_error(), "pieda under GMBE must be refused")
   end subroutine test_pieda_refuses_mbe

   subroutine test_pieda_refuses_gradient_hessian(error)
      !! `pieda` decomposes an energy term and is refused under Gradient or
      !! Hessian
      type(error_type), allocatable, intent(out) :: error
      type(driver_config_t) :: dc
      type(error_t) :: err, support_error

      call frag_driver("fmo", dc, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      dc%fmo_pieda = .true.
      dc%calc_type = CALC_TYPE_GRADIENT
      call check_pieda_support(dc, support_error)
      call check(error, support_error%has_error(), "pieda under Gradient must be refused")
      if (allocated(error)) return
      call check(error, index(support_error%get_message(), "decomposes an energy term") > 0, &
                 "the Gradient refusal should say why: "//support_error%get_message())
      if (allocated(error)) return
      call err%clear()
      call support_error%clear()

      call frag_driver("fmo", dc, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      dc%fmo_pieda = .true.
      dc%calc_type = CALC_TYPE_HESSIAN
      call check_pieda_support(dc, support_error)
      call check(error, support_error%has_error(), "pieda under Hessian must be refused")
      if (allocated(error)) return
      call err%clear()
      call support_error%clear()

      ! An optimisation runs gradients too, so it is refused the same way.
      call frag_driver("fmo", dc, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      dc%fmo_pieda = .true.
      dc%calc_type = CALC_TYPE_OPTIMIZE
      call check_pieda_support(dc, support_error)
      call check(error, support_error%has_error(), "pieda under Optimize must be refused")
   end subroutine test_pieda_refuses_gradient_hessian

   subroutine test_pieda_dispersion_needs_pieda(error)
      !! `pieda_dispersion` set with `pieda` off is refused, even though
      !! `pieda` off alone never is -- there is no pair term to add Edi to
      type(error_type), allocatable, intent(out) :: error
      type(driver_config_t) :: dc
      type(error_t) :: err, support_error

      call frag_driver("fmo", dc, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      dc%fmo_pieda = .false.
      dc%fmo_pieda_dispersion = "d4"
      call check_pieda_support(dc, support_error)
      call check(error, support_error%has_error(), &
                 "pieda_dispersion with pieda off must be refused")
      if (allocated(error)) return
      call check(error, index(support_error%get_message(), "pieda_dispersion") > 0, &
                 "the refusal should name pieda_dispersion")
   end subroutine test_pieda_dispersion_needs_pieda

   subroutine test_pieda_dispersion_none_is_silent(error)
      !! `pieda_dispersion = "none"` (the default) never triggers the checks
      !! above, on or off `pieda`
      type(error_type), allocatable, intent(out) :: error
      type(driver_config_t) :: dc
      type(error_t) :: err, support_error

      call frag_driver("fmo", dc, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      dc%fmo_pieda = .false.
      dc%fmo_pieda_dispersion = "none"
      call check_pieda_support(dc, support_error)
      call check(error,.not. support_error%has_error(), &
                 "pieda_dispersion 'none' with pieda off must never be refused: "// &
                 support_error%get_message())
   end subroutine test_pieda_dispersion_none_is_silent

   subroutine test_pieda_dispersion_refuses_missing_library(error)
      !! A build without the library `pieda_dispersion` names is refused, and
      !! the refusal names the CMake option that would fix it; a build with it
      !! runs the same request clean, which is checked instead since the two
      !! cannot both be true of one build
      type(error_type), allocatable, intent(out) :: error
      type(driver_config_t) :: dc
      type(error_t) :: err, support_error

      call frag_driver("fmo", dc, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      dc%fmo_pieda = .true.
      dc%calc_type = CALC_TYPE_ENERGY
      dc%fmo_pieda_dispersion = "d4"
      call check_pieda_support(dc, support_error)

      if (.not. dispersion_kind_available("d4")) then
         call check(error, support_error%has_error(), &
                    "a build without dftd4 must refuse pieda_dispersion: 'd4'")
         if (allocated(error)) return
         call check(error, index(support_error%get_message(), &
                                 trim(dispersion_kind_option("d4"))) > 0, &
                    "the refusal should name the CMake option that would fix it")
         return
      end if

      call check(error,.not. support_error%has_error(), &
                 "pieda_dispersion: 'd4' on a build with dftd4 must not be refused: "// &
                 support_error%get_message())
   end subroutine test_pieda_dispersion_refuses_missing_library

   subroutine test_driver_maxiter_named(error)
      !! `keywords.scf.maxiter` and the flag saying the deck named it
      !!
      !! The adapter is the layer the MakeFP tests cannot reach: they call
      !! `make_efp_potential` directly, so removing this copy would leave every
      !! one of them passing while a deck's `maxiter` stopped arriving. That is
      !! the exact silent-drop path the work is meant to close, so the layer
      !! gets its own assertion.
      !!
      !! Both states matter. MAKEFP runs 200 iterations by default, larger than
      !! the shared 100 on purpose, so it needs to tell a deck that asked for
      !! 100 from one that said nothing -- and that distinction is the flag,
      !! not the value.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(driver_config_t) :: driver_config

      config%method = METHOD_TYPE_GFN2
      config%calc_type = CALC_TYPE_ENERGY
      config%nfrag = 0

      ! Named.
      config%scf_maxiter = 137
      config%scf_maxiter_set = .true.
      call config_to_driver(config, driver_config)
      call check(error, driver_config%method_config%scf%max_iter == 137, &
                 "the value must reach the method config")
      if (allocated(error)) return
      call check(error, driver_config%method_config%scf%max_iter_set, &
                 "the named flag must reach the method config")
      if (allocated(error)) return

      ! Silent: the value still travels, but nothing may claim the deck asked.
      config%scf_maxiter_set = .false.
      call config_to_driver(config, driver_config)
      call check(error,.not. driver_config%method_config%scf%max_iter_set, &
                 "an unnamed maxiter must not arrive marked as named")
   end subroutine test_driver_maxiter_named

   subroutine test_driver_cartesian(error)
      !! `model.cartesian` reaches the SCF settings the backend reads
      !!
      !! Worth a test of its own because the consequence of it *not* arriving
      !! is silent: the run succeeds, converges and reports an energy in the
      !! basis the file declared rather than the one the deck asked for. For a
      !! shell above p those are different spaces, so it is a different answer
      !! and not a different spelling of one.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(driver_config_t) :: driver_config

      config%method = METHOD_TYPE_GFN2
      config%calc_type = CALC_TYPE_ENERGY
      config%nfrag = 0
      config%cartesian = .true.

      call config_to_driver(config, driver_config)

      call check(error, driver_config%method_config%scf%cartesian, &
                 "model.cartesian should reach the SCF config")
   end subroutine test_driver_cartesian

   subroutine test_driver_cartesian_default(error)
      !! Absent, it is false, so a deck that says nothing honours the file
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(driver_config_t) :: driver_config

      config%method = METHOD_TYPE_GFN2
      config%calc_type = CALC_TYPE_ENERGY
      config%nfrag = 0

      call config_to_driver(config, driver_config)

      call check(error,.not. driver_config%method_config%scf%cartesian, &
                 "cartesian should default to false")
   end subroutine test_driver_cartesian_default

   subroutine test_driver_nodes_per_group(error)
      !! Test nodes_per_group is copied into driver_config
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(driver_config_t) :: driver_config

      config%method = METHOD_TYPE_GFN2
      config%calc_type = CALC_TYPE_ENERGY
      config%nfrag = 0
      config%global_groups = 0
      config%nodes_per_group = 4

      call config_to_driver(config, driver_config)

      call check(error, driver_config%nodes_per_group, 4, "nodes_per_group should be copied")
      if (allocated(error)) return

      call check(error, driver_config%global_groups, 0, "global_groups should default to 0")
   end subroutine test_driver_nodes_per_group

   subroutine optimize_config(config)
      !! The smallest deck that reaches the optimization vocabulary
      type(mqc_config_t), intent(out) :: config

      config%method = METHOD_TYPE_GFN2
      config%calc_type = CALC_TYPE_OPTIMIZE
      config%nfrag = 0
   end subroutine optimize_config

   subroutine test_local_correlation(error)
      !! The block arrives whole, for an energy, and a gradient of it is refused
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(driver_config_t) :: driver_config
      type(error_t) :: parse_error
      integer :: i

      call optimize_config(config)
      config%calc_type = CALC_TYPE_ENERGY
      config%corr_local%enabled = .true.
      config%corr_local%pno_threshold = 0.125_dp
      config%corr_aux_basis = "cc-pvdz-rifit"
      call config_to_driver(config, driver_config, error=parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, driver_config%method_config%corr%local%enabled, "enabled was dropped")
      if (allocated(error)) return
      call check(error, driver_config%method_config%corr%local%pno_threshold, 0.125_dp)
      if (allocated(error)) return
      call check(error, trim(driver_config%method_config%corr%aux_basis_set), "cc-pvdz-rifit")
      if (allocated(error)) return

      config%calc_type = CALC_TYPE_OPTIMIZE
      call config_to_driver(config, driver_config, error=parse_error)
      call check(error, parse_error%has_error(), "an optimisation needs a gradient there is not")
      if (allocated(error)) return
      call check(error, index(parse_error%get_message(), "DLPNO-MP2") > 0, &
                 parse_error%get_message())
      if (allocated(error)) return

      ! The nuclear-electronic path would read neither key and say nothing.
      call parse_error%clear()
      config%calc_type = CALC_TYPE_ENERGY
      config%neo_active = .true.
      call config_to_driver(config, driver_config, error=parse_error)
      call check(error, index(parse_error%get_message(), "keywords.neo") > 0, &
                 "local MP2 with quantum nuclei should be refused")
      if (allocated(error)) return
      call parse_error%clear()
      config%corr_local%enabled = .false.
      call config_to_driver(config, driver_config, error=parse_error)
      call check(error, index(parse_error%get_message(), "correlation.aux_basis") > 0, &
                 "a fitting set quantum nuclei would ignore should be refused")
      if (allocated(error)) return
      config%corr_local%enabled = .true.
      config%neo_active = .false.

      call parse_error%clear()
      config%calc_type = CALC_TYPE_ENERGY
      config%nfrag = 2
      allocate (config%fragments(2))
      do i = 1, 2
         config%fragments(i)%indices = [i - 1]
      end do
      config%frag_level = 2
      config%frag_method = "mbe"
      call config_to_driver(config, driver_config, error=parse_error)
      call check(error, parse_error%has_error(), "local MP2 fragments should be refused")
      if (allocated(error)) return
      call check(error, index(parse_error%get_message(), "DLPNO-MP2") > 0, &
                 parse_error%get_message())
   end subroutine test_local_correlation

   subroutine test_hessian_displacement(error)
      !! The deck's finite-difference step has to reach the *method*
      !!
      !! `driver_config%hessian%displacement` was already set and already
      !! covered -- `test_mqc_json_reader` asserts the reader picks the value
      !! up. Nothing asserted the next rung, and that is exactly where it was
      !! dropped: `finite_difference_hessian` took no displacement argument at
      !! all, so every finite-difference Hessian ran at `DEFAULT_DISPLACEMENT`
      !! while the log printed that default back as though it had been asked
      !! for. A keyword accepted, validated, read, and then silently ignored.
      !!
      !! Both fields are checked. The driver one is what the vibrational path
      !! reads and the method one is what actually displaces the geometry, and
      !! they are set from the same source in two separate statements -- so one
      !! can be right while the other is not, which is the state this test was
      !! written to end.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(driver_config_t) :: driver_config
      type(error_t) :: parse_error

      call optimize_config(config)
      config%hessian_displacement = 0.0125_dp

      call config_to_driver(config, driver_config, error=parse_error)

      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, abs(driver_config%hessian%displacement - 0.0125_dp) < 1.0e-12_dp, &
                 "the displacement should reach the driver")
      if (allocated(error)) return
      call check(error, &
                 abs(driver_config%method_config%hessian_displacement - 0.0125_dp) < 1.0e-12_dp, &
                 "the displacement should reach the method, which is what displaces")
   end subroutine test_hessian_displacement

   subroutine test_excited_states(error)
      !! `keywords.excited_states` reaches the method config, `enabled` included
      !!
      !! `enabled` is the field worth pinning: it exists nowhere in a deck and
      !! is derived here from the root count, so it is the one that can be
      !! silently wrong. Everything above the adapter branches on it, and an
      !! adapter that set the seven values but left the switch off would give
      !! a deck that asked for ten roots a ground state and no complaint.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(driver_config_t) :: driver_config
      type(error_t) :: parse_error

      call optimize_config(config)
      config%excited_n_states = 7
      config%excited_method = "tda"
      config%excited_spin = "triplet"
      config%excited_tolerance = 2.5e-7_dp
      config%excited_max_iter = 33
      config%excited_max_subspace = 90
      config%excited_batch = 4

      call config_to_driver(config, driver_config, error=parse_error)

      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, driver_config%method_config%excited%enabled, &
                 "a positive root count must turn the block on")
      if (allocated(error)) return
      call check(error, driver_config%method_config%excited%n_states, 7)
      if (allocated(error)) return
      call check(error, trim(driver_config%method_config%excited%method) == "tda", &
                 "the response problem should reach the method")
      if (allocated(error)) return
      call check(error, trim(driver_config%method_config%excited%spin) == "triplet", &
                 "the spin should reach the method")
      if (allocated(error)) return
      call check(error, &
                 abs(driver_config%method_config%excited%tolerance - 2.5e-7_dp) < 1.0e-14_dp, &
                 "the residual threshold should reach the method")
      if (allocated(error)) return
      call check(error, driver_config%method_config%excited%max_iter, 33)
      if (allocated(error)) return
      call check(error, driver_config%method_config%excited%max_subspace, 90)
      if (allocated(error)) return
      call check(error, driver_config%method_config%excited%batch, 4)
      if (allocated(error)) return

      ! And the other way: no roots is off, whatever else the block holds.
      call optimize_config(config)
      call config_to_driver(config, driver_config, error=parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error,.not. driver_config%method_config%excited%enabled, &
                 "no roots asked for must leave the block off")
   end subroutine test_excited_states

   subroutine test_saddle_target(error)
      !! A saddle target with an algorithm that can look for one
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(driver_config_t) :: driver_config
      type(error_t) :: parse_error

      call optimize_config(config)
      config%opt_target = "saddle"
      config%opt_algorithm = "prfo"
      config%opt_coordinates = "dlc"

      call config_to_driver(config, driver_config, error=parse_error)

      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, driver_config%optimization%target, OPT_TARGET_SADDLE, &
                 "the target should reach the driver")
   end subroutine test_saddle_target

   subroutine test_saddle_algorithm(error)
      !! Asked for a saddle, given a downhill optimizer
      !!
      !! Both spellings of the deck: one that names L-BFGS and one that names
      !! no algorithm at all and gets it as the default. The second is the case
      !! worth pinning -- it is the deck a first-time user writes, and it has to
      !! be refused rather than run to a minimum and reported as a saddle.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(driver_config_t) :: driver_config
      type(error_t) :: parse_error

      call optimize_config(config)
      config%opt_target = "saddle"
      config%opt_algorithm = "lbfgs"

      call config_to_driver(config, driver_config, error=parse_error)
      call check(error, parse_error%has_error(), &
                 "a saddle search with a downhill algorithm should be refused")
      if (allocated(error)) return

      call optimize_config(config)
      config%opt_target = "saddle"

      call config_to_driver(config, driver_config, error=parse_error)
      call check(error, parse_error%has_error(), &
                 "a saddle search with the default algorithm should be refused too")
   end subroutine test_saddle_algorithm

   subroutine test_unknown_target(error)
      !! A target nobody recognises, with and without somewhere to report it
      !!
      !! The second half is the point. `error` is optional and the session
      !! omits it, so a parse failure that was written into the driver anyway
      !! would sit there as a sentinel below OPT_TARGET_MINIMUM and read as
      !! "not a saddle" -- a minimisation, run silently, from a deck that asked
      !! for something else.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(driver_config_t) :: driver_config
      type(error_t) :: parse_error

      call optimize_config(config)
      config%opt_target = "banana"

      call config_to_driver(config, driver_config, error=parse_error)
      call check(error, parse_error%has_error(), &
                 "an unrecognised target should be refused by name")
      if (allocated(error)) return

      call optimize_config(config)
      config%opt_target = "banana"

      call config_to_driver(config, driver_config)
      call check(error, driver_config%optimization%target, OPT_TARGET_MINIMUM, &
                 "a target that failed to parse must not reach the driver")
   end subroutine test_unknown_target

   subroutine conical_config(config)
      !! The smallest deck whose conical intersection search can run
      !!
      !! Three states, so that a pair which is not neighbouring exists.
      type(mqc_config_t), intent(out) :: config

      config%method = method_type_from_string("casscf")
      config%calc_type = CALC_TYPE_OPTIMIZE
      config%nfrag = 0
      config%mcscf_n_states = 3
      config%opt_target = "conical_intersection"
      config%opt_conical_states = [1, 2]
   end subroutine conical_config

   subroutine test_conical_reaches_driver(error)
      !! Defaults, then every key of the search set to something else
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(driver_config_t) :: driver_config
      type(error_t) :: parse_error

      call conical_config(config)
      call config_to_driver(config, driver_config, error=parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, driver_config%optimization%target, OPT_TARGET_CONICAL)
      if (allocated(error)) return
      call check(error, all(driver_config%optimization%conical_states == [1, 2]))
      if (allocated(error)) return
      call check(error, driver_config%optimization%conical_method, CONICAL_METHOD_PROJECTION, &
                 "gradient projection is the default: it needs far fewer steps")
      if (allocated(error)) return

      ! Upper state first: the same pair.
      call conical_config(config)
      config%opt_conical_states = [3, 2]
      config%opt_conical_method = "penalty"
      config%opt_penalty_strength = 20.0_dp
      config%opt_penalty_width = 3.0_dp
      config%opt_gap_tolerance = 2.0e-4_dp
      call config_to_driver(config, driver_config, error=parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, all(driver_config%optimization%conical_states == [2, 3]), &
                 "the pair should be stored lower state first")
      if (allocated(error)) return
      call check(error, driver_config%optimization%conical_penalty_strength, 20.0_dp)
      if (allocated(error)) return
      call check(error, driver_config%optimization%conical_penalty_width, 3.0_dp)
      if (allocated(error)) return
      call check(error, driver_config%optimization%conical_gap_tolerance, 2.0e-4_dp)
      if (allocated(error)) return

      call conical_config(config)
      config%opt_conical_method = "penalty"
      call config_to_driver(config, driver_config, error=parse_error)
      call check(error,.not. parse_error%has_error(), parse_error%get_message())
      if (allocated(error)) return
      call check(error, driver_config%optimization%conical_method, CONICAL_METHOD_PENALTY)
   end subroutine test_conical_reaches_driver

   subroutine test_conical_refusals(error)
      !! Everything the search cannot do, each refused by name before any SCF
      !!
      !! The message is checked as well as the refusal: a deck wrong in one way
      !! that is refused for another sends its author to the wrong key.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(driver_config_t) :: driver_config
      type(error_t) :: parse_error
      character(len=:), allocatable :: expected
      integer :: i
      integer, parameter :: N_CASES = 23

      do i = 1, N_CASES
         call conical_config(config)
         select case (i)
         case (1)
            config%mcscf_n_states = 1
            expected = "state-averaged CASSCF"
         case (2)
            config%mcscf_optimize_orbitals = .false.
            expected = "state-averaged CASSCF"
         case (3)
            config%method = METHOD_TYPE_HF
            expected = "state-averaged CASSCF"
         case (4)
            config%mcscf_nevpt2 = .true.
            expected = "NEVPT2"
         case (5)
            config%mcscf_state_weights = [0.7_dp, 0.3_dp, 0.0_dp]
            expected = "equal keywords.mcscf.weights"
         case (6)
            config%mcscf_gradient_roots = [1]
            expected = "gradient_roots"
         case (7)
            deallocate (config%opt_conical_states)
            expected = "needs the pair of states"
         case (8)
            config%opt_conical_states = [3, 4]
            expected = "out of range"
         case (9)
            config%opt_conical_states = [0, 1]
            expected = "out of range"
         case (10)
            config%opt_conical_states = [2, 2]
            expected = "twice"
         case (11)
            config%opt_conical_states = [1, 3]
            expected = "neighbours"
         case (12)
            config%opt_conical_method = "lagrange_newton"
            expected = "not implemented"
         case (13)
            config%opt_conical_method = "banana"
            expected = "Unknown"
         case (14)
            config%opt_algorithm = "prfo"
            expected = "cannot use the algorithm"
         case (15)
            config%opt_saddle_method = "dimer"
            expected = "saddle_method"
         case (16)
            config%opt_zero_modes = 6
            expected = "zero_modes"
         case (17)
            config%opt_hess_end = .true.
            expected = "hess_end"
         case (18)
            config%opt_frozen_atoms = [1]
            expected = "frozen_atoms"
         case (19)
            config%mcscf_nac_pairs = reshape([1, 2], [2, 1])
            expected = "nac_pairs"
         case (20)
            config%opt_endpoint = "product.xyz"
            expected = "endpoint"
         case (21)
            config%opt_constraint_kinds = [1]
            config%opt_constraint_atoms = reshape([1, 2, 0, 0], [4, 1])
            expected = "constraints"
         case (22)
            allocate (config%fragments(2))
            config%nfrag = 2
            config%frag_level = 2
            expected = "fragmented calculation"
         case (23)
            config%opt_connect = .true.
            expected = "target is 'conical_intersection'"
         end select
         call parse_error%clear()
         call config_to_driver(config, driver_config, error=parse_error)
         call check(error, parse_error%has_error(), "should be refused: "//expected)
         if (allocated(error)) return
         call check(error, index(parse_error%get_message(), expected) > 0, &
                    "wrong refusal, wanted '"//expected//"': "//parse_error%get_message())
         if (allocated(error)) return
         call check(error, all(driver_config%optimization%conical_states == 0), &
                    "a refused search must leave no pair for the optimizer: "//expected)
         if (allocated(error)) return
      end do

      ! The penalty's own parameters, given to the other method.
      call conical_config(config)
      config%opt_conical_method = "gradient_projection"
      config%opt_penalty_strength = 10.0_dp
      call parse_error%clear()
      call config_to_driver(config, driver_config, error=parse_error)
      call check(error, parse_error%has_error(), &
                 "penalty_strength should be refused under gradient_projection")
   end subroutine test_conical_refusals

   subroutine test_conical_stray_keys(error)
      !! The search's keys in a deck that is not one
      !!
      !! Silently ignoring `states` would minimise the averaged energy and
      !! report it as though the pair had been used.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(driver_config_t) :: driver_config
      type(error_t) :: parse_error

      call conical_config(config)
      deallocate (config%opt_target)
      call config_to_driver(config, driver_config, error=parse_error)
      call check(error, parse_error%has_error(), "states without the target should be refused")
   end subroutine test_conical_stray_keys

   subroutine test_mp2_functional_warns(error)
      !! MP2 with a plain functional: the warning names it, the method and the alternatives
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      character(len=:), allocatable :: text

      config%method = method_type_from_string("mp2")
      config%functional = "b3lyp"
      text = functional_ignored_warning(config)
      call check(error, index(text, "model.functional 'b3lyp' is ignored") > 0, &
                 "the warning must name the functional: "//text)
      if (allocated(error)) return
      call check(error, index(text, "MP2 runs on a Hartree-Fock reference") > 0, &
                 "the warning must name the method: "//text)
      if (allocated(error)) return
      call check(error, index(text, "does not make sense from the theory perspective") > 0, &
                 "the warning must give the reason: "//text)
      if (allocated(error)) return
      call check(error, index(text, "one of: b2plyp, b2gp-plyp, mpw2plyp") > 0, &
                 "the warning must list the double hybrids: "//text)
   end subroutine test_mp2_functional_warns

   subroutine test_mp2_spellings_warn(error)
      !! Every spelling that parses to the MP2 method type drops the functional
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      character(len=10), parameter :: SPELLINGS(5) = [character(len=10) :: &
                                                      "mp2", "scs-mp2", "sos-mp2", "ri-mp2", "df-mp2"]
      integer :: i

      config%functional = "PBE"
      do i = 1, size(SPELLINGS)
         config%method = method_type_from_string(trim(SPELLINGS(i)))
         call check(error, index(functional_ignored_warning(config), "model.functional 'PBE' is ignored") > 0, &
                    trim(SPELLINGS(i))//" must warn, naming the functional as the deck spelled it")
         if (allocated(error)) return
      end do
   end subroutine test_mp2_spellings_warn

   subroutine test_mp2_no_functional_silent(error)
      !! No functional named, or a blank one: nothing to say
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config

      config%method = method_type_from_string("mp2")
      call check(error, len(functional_ignored_warning(config)) == 0, &
                 "an unallocated functional must not warn")
      if (allocated(error)) return

      config%functional = "   "
      call check(error, len(functional_ignored_warning(config)) == 0, &
                 "a blank functional must not warn")
   end subroutine test_mp2_no_functional_silent

   subroutine test_dft_double_hybrid_silent(error)
      !! A double hybrid under model.method dft is the intended route, not a mistake
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config

      config%method = METHOD_TYPE_DFT
      config%functional = "b2plyp"
      call check(error, len(functional_ignored_warning(config)) == 0, &
                 "a double hybrid under dft must not warn")
   end subroutine test_dft_double_hybrid_silent

   subroutine test_other_methods_silent(error)
      !! A method that uses the functional, or that is not correlated, stays silent
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config

      config%functional = "b3lyp"
      config%method = METHOD_TYPE_DFT
      call check(error, len(functional_ignored_warning(config)) == 0, &
                 "dft with a plain functional must not warn")
      if (allocated(error)) return

      config%method = METHOD_TYPE_HF
      call check(error, len(functional_ignored_warning(config)) == 0, &
                 "hf is outside this warning")
      if (allocated(error)) return
   end subroutine test_other_methods_silent

   subroutine test_cc_functional_warns(error)
      !! Every coupled-cluster spelling drops the functional and says which method it was
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      character(len=12), parameter :: SPELLINGS(6) = [character(len=12) :: &
                                                      "ccsd", "ri-ccsd", "df-ccsd", "ccsd(t)", "ri-ccsd(t)", "df-ccsd(t)"]
      character(len=8), parameter :: NAMES(6) = [character(len=8) :: &
                                                 "CCSD", "CCSD", "CCSD", "CCSD(T)", "CCSD(T)", "CCSD(T)"]
      character(len=:), allocatable :: text
      integer :: i

      config%functional = "b3lyp"
      do i = 1, size(SPELLINGS)
         config%method = method_type_from_string(trim(SPELLINGS(i)))
         text = functional_ignored_warning(config)
         call check(error, index(text, "model.functional 'b3lyp' is ignored: "//trim(NAMES(i))// &
                                 " runs on a Hartree-Fock reference") > 0, &
                    trim(SPELLINGS(i))//" must warn and name "//trim(NAMES(i))//": "//text)
         if (allocated(error)) return
         call check(error, index(text, "one of: b2plyp, b2gp-plyp, mpw2plyp") > 0, &
                    trim(SPELLINGS(i))//" must list the double hybrids: "//text)
         if (allocated(error)) return
      end do

      config%functional = "   "
      call check(error, len(functional_ignored_warning(config)) == 0, &
                 "coupled cluster with a blank functional must not warn")
   end subroutine test_cc_functional_warns

end module test_mqc_config_adapter

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_config_adapter, only: collect_mqc_config_adapter_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0

   testsuites = [ &
                new_testsuite("mqc_config_adapter", collect_mqc_config_adapter_tests) &
                ]

   do is = 1, size(testsuites)
      write (*, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if

end program tester
