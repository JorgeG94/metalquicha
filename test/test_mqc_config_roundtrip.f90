module test_mqc_config_roundtrip
   !! Guards the config plumbing: input file -> mqc_config_t -> method_config_t
   !! -> concrete method options.
   !!
   !! Every setting is copied by hand at each of those hops, and nothing in the
   !! type system notices when a hop is missed. That has silently dropped
   !! settings three times: `basis` and `aux_basis` were parsed and then
   !! discarded by the adapter, and `functional` was not a recognized keyword
   !! at all -- so an input asking for def2-SVP/PBE quietly ran STO-3G with the
   !! default functional.
   !!
   !! The point of these tests is that a value written in an input file must
   !! arrive, unchanged, at the object that acts on it. Every value below is
   !! deliberately NOT the default, so a dropped copy shows up as the default
   !! rather than coincidentally matching.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use mqc_config_types, only: mqc_config_t
   use mqc_json_config_reader, only: read_json_config_file
   use mqc_config_adapter, only: driver_config_t, config_to_driver, &
                                 check_counterpoise_support, check_interaction_energy_support, &
                                 check_efp_support, &
                                 check_property_support, check_raman_support, &
                                 check_bond_order_support, &
                                 check_adaptation_split_support, &
                                 check_bonding_analysis_support
   use mqc_calc_types, only: CALC_TYPE_ENERGY, CALC_TYPE_GRADIENT, CALC_TYPE_HESSIAN, &
                             CALC_TYPE_DYNAMICS, CALC_TYPE_OPTIMIZE, CALC_TYPE_INTERACTION_ENERGY, &
                             CALC_TYPE_CONFORMERS, calc_type_to_string
   use mqc_method_types, only: METHOD_TYPE_HF, METHOD_TYPE_GFN2, METHOD_TYPE_EFP2
   use mqc_method_base, only: qc_method_t
   use mqc_method_factory, only: create_method
   use mqc_method_hf, only: hf_method_t
   use mqc_method_dft, only: dft_method_t
   use mqc_method_mcscf, only: mcscf_method_t
   use mqc_error, only: error_t
   use mqc_cuest_bridge, only: cuest_backend_available
   use mqc_cube_config, only: CUBE_LISTED
   use pic_types, only: dp, int32
   implicit none
   private
   public :: collect_mqc_config_roundtrip_tests

   character(len=*), parameter :: SCRATCH_FILE = "test_roundtrip_scratch.json"

contains

   subroutine collect_mqc_config_roundtrip_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("counterpoise_roundtrip", test_counterpoise_roundtrip), &
                  new_unittest("counterpoise_is_refused_where_it_is_ignored", &
                               test_counterpoise_refusals), &
                  new_unittest("counterpoise_derivatives_are_refused_up_front", &
                               test_counterpoise_derivatives_refused), &
                  new_unittest("counterpoise_is_refused_on_cuest", &
                               test_counterpoise_cuest_refused), &
                  new_unittest("interaction_energy_is_refused_where_it_is_not_defined", &
                               test_interaction_energy_support), &
                  new_unittest("efp_refuses_drivers_it_cannot_answer", test_efp_support), &
                  new_unittest("response_properties_over_fragments", &
                               test_property_support), &
                  new_unittest("raman_over_fragments", test_raman_support), &
                  new_unittest("bond_orders_over_fragments", test_bond_order_support), &
                  new_unittest("adaptation_split_over_fragments", &
                               test_adaptation_split_support), &
                  new_unittest("bonding_tables_need_an_analysis", &
                               test_bonding_tables_need_an_analysis), &
                  new_unittest("bonding_analysis_is_refused_on_cuest", &
                               test_bonding_cuest_refused), &
                  new_unittest("bonding_energy_tables_are_refused_under_pcm_on_terco", &
                               test_bonding_terco_pcm_refused), &
                  new_unittest("correlating_orbitals_are_refused_over_fragments", &
                               test_bonding_correlating_over_fragments), &
                  new_unittest("bonding_settings_reach_the_method_config", &
                               test_bonding_roundtrip), &
                  new_unittest("hf_settings_reach_the_method", test_hf_roundtrip), &
                  new_unittest("dft_settings_reach_the_method", test_dft_roundtrip), &
                  new_unittest("mcscf_active_space_reaches_the_method", test_mcscf_roundtrip), &
                  new_unittest("ormas_partition_reaches_the_method", test_ormas_roundtrip), &
                  new_unittest("pcm_reaches_every_reference", test_pcm_reaches_every_reference), &
                  new_unittest("probes_are_in_the_unit_of_the_geometry", test_probe_units) &
                  ]
   end subroutine collect_mqc_config_roundtrip_tests

   subroutine write_input(method, extra_model)
      !! Write a minimal deck with deliberately non-default settings
      character(len=*), intent(in) :: method
      character(len=*), intent(in) :: extra_model  !! e.g. '"functional": "pbe0"'
      integer :: unit

      open (newunit=unit, file=SCRATCH_FILE, status="replace", action="write")
      write (unit, "(A)") "{"
      write (unit, "(A)") '  "schema": {"name": "roundtrip", "version": "1.0"},'
      write (unit, "(A)") '  "model": {'
      write (unit, "(A)") '    "method": "'//method//'",'
      write (unit, "(A)") '    "basis": "cc-pvdz",'
      if (len_trim(extra_model) > 0) then
         write (unit, "(A)") '    "aux_basis": "def2-universal-jkfit",'
         write (unit, "(A)") "    "//extra_model
      else
         write (unit, "(A)") '    "aux_basis": "def2-universal-jkfit"'
      end if
      write (unit, "(A)") "  },"
      write (unit, "(A)") '  "driver": "Energy",'
      write (unit, "(A)") '  "molecules": [{'
      write (unit, "(A)") '    "symbols": ["He"], "geometry": [0.0, 0.0, 0.0],'
      write (unit, "(A)") '    "molecular_charge": 0, "molecular_multiplicity": 1'
      write (unit, "(A)") "  }]"
      write (unit, "(A)") "}"
      close (unit)
   end subroutine write_input

   subroutine write_counterpoise_input(value)
      !! A deck naming a counterpoise scheme, and nothing else unusual
      character(len=*), intent(in) :: value
      integer :: unit

      open (newunit=unit, file=SCRATCH_FILE, status="replace", action="write")
      write (unit, "(A)") "{"
      write (unit, "(A)") '  "schema": {"name": "roundtrip", "version": "1.0"},'
      write (unit, "(A)") '  "model": {"method": "hf", "basis": "cc-pvdz"},'
      ! The CPU backend by name: on a cuEST build `auto` is the GPU, which
      ! refuses counterpoise.
      write (unit, "(A)") '  "backend": "libcint",'
      write (unit, "(A)") '  "driver": "Energy",'
      write (unit, "(A)") '  "keywords": {"fragmentation": {'
      write (unit, "(A)") '    "method": "MBE", "level": 2,'
      write (unit, "(A)") '    "counterpoise": "'//value//'"'
      write (unit, "(A)") "  }},"
      write (unit, "(A)") '  "molecules": [{'
      write (unit, "(A)") '    "symbols": ["He"], "geometry": [0.0, 0.0, 0.0],'
      write (unit, "(A)") '    "molecular_charge": 0, "molecular_multiplicity": 1'
      write (unit, "(A)") "  }]"
      write (unit, "(A)") "}"
      close (unit)
   end subroutine write_counterpoise_input

   subroutine remove_input()
      integer :: unit
      logical :: exists

      inquire (file=SCRATCH_FILE, exist=exists)
      if (.not. exists) return
      open (newunit=unit, file=SCRATCH_FILE, status="old")
      close (unit, status="delete")
   end subroutine remove_input

   subroutine test_counterpoise_roundtrip(error)
      !! `counterpoise` survives the deck, the config and the adapter
      !!
      !! Three hops, and the middle one is where a keyword usually dies: the
      !! schema validator rejects anything it does not know, so a field added to
      !! the config type but not to the allow-list is refused before the reader
      !! ever sees it.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(driver_config_t) :: driver
      type(error_t) :: parse_error

      call write_counterpoise_input("vmfc")
      call read_json_config_file(SCRATCH_FILE, config, parse_error)
      call remove_input()

      call check(error,.not. parse_error%has_error(), &
                 "a deck naming counterpoise should parse: "//parse_error%get_full_trace())
      if (allocated(error)) return

      call check(error, allocated(config%counterpoise), &
                 "counterpoise must survive parsing")
      if (allocated(error)) return
      call check(error, trim(config%counterpoise), "vmfc", &
                 "the counterpoise value must survive parsing")
      if (allocated(error)) return

      call config_to_driver(config, driver)
      call check(error, trim(driver%counterpoise), "vmfc", &
                 "counterpoise must survive the config adapter")
      if (allocated(error)) return

      ! The full-basis scheme is read the same way, and the spelling it is
      ! given is the one the driver sees.
      call write_counterpoise_input("ssfc")
      call read_json_config_file(SCRATCH_FILE, config, parse_error)
      call remove_input()
      call check(error,.not. parse_error%has_error(), &
                 "a deck naming ssfc should parse: "//parse_error%get_full_trace())
      if (allocated(error)) return
      call config_to_driver(config, driver)
      call check(error, trim(driver%counterpoise), "ssfc", &
                 "ssfc must survive the config adapter")
      if (allocated(error)) return
      call check_counterpoise_support(driver, parse_error)
      call check(error,.not. parse_error%has_error(), &
                 "a parsed ssfc deck over an ab initio method must be allowed: "// &
                 parse_error%get_message())
      if (allocated(error)) return

      ! An unknown spelling parses, because the schema checks keys and not
      ! values, and is refused where the scheme is first needed, by a message
      ! that lists what is accepted.
      call parse_error%clear()
      call write_counterpoise_input("boys-bernardi")
      call read_json_config_file(SCRATCH_FILE, config, parse_error)
      call remove_input()
      call config_to_driver(config, driver)
      call parse_error%clear()
      call check_counterpoise_support(driver, parse_error)
      call check(error, parse_error%has_error(), "an unknown counterpoise value must be refused")
      if (allocated(error)) return
      call check(error, index(parse_error%get_message(), "vmfc, ssfc, or none") > 0, &
                 "the refusal should list the accepted values: "//parse_error%get_message())
      if (allocated(error)) return

      ! And the default is the uncorrected expansion, not an error.
      call parse_error%clear()
      call write_counterpoise_input("none")
      call read_json_config_file(SCRATCH_FILE, config, parse_error)
      call remove_input()
      call config_to_driver(config, driver)
      call check(error, trim(driver%counterpoise), "none", &
                 "a scheme of none should reach the driver as itself")
   end subroutine test_counterpoise_roundtrip

   subroutine test_counterpoise_refusals(error)
      !! Every combination that would silently drop the correction is refused
      !!
      !! This is the failure mode worth a test: none of these crash. GMBE and
      !! the embedded expansions build their own term lists and never see the
      !! setting, so they return a perfectly convergent *uncorrected* energy.
      !! The semi-empirical and EFP paths do worse -- they take the ghost
      !! centres as nuclei and answer a different molecule. Both look like
      !! results.
      type(error_type), allocatable, intent(out) :: error
      type(driver_config_t) :: driver
      type(error_t) :: err

      ! The supported combination, so a guard that refuses everything fails here.
      ! The CPU backend by name: on a cuEST build `auto` is the GPU, refused.
      driver%counterpoise = "vmfc"
      driver%expansion_kind = "mbe"
      driver%allow_overlapping_fragments = .false.
      driver%method_config%method_type = METHOD_TYPE_HF
      driver%method_config%backend = "libcint"
      call check_counterpoise_support(driver, err)
      call check(error,.not. err%has_error(), &
                 "vmfc under plain MBE with an ab initio method must be allowed: "// &
                 err%get_message())
      if (allocated(error)) return

      ! ... and none is always allowed, whatever else is set
      call err%clear()
      driver%counterpoise = "none"
      driver%allow_overlapping_fragments = .true.
      call check_counterpoise_support(driver, err)
      call check(error,.not. err%has_error(), "no counterpoise is never a conflict")
      if (allocated(error)) return

      call must_refuse(error, err, "GMBE", "vmfc", "mbe", .true., METHOD_TYPE_HF)
      if (allocated(error)) return
      call must_refuse(error, err, "EE-MBE", "vmfc", "ee-mbe", .false., METHOD_TYPE_HF)
      if (allocated(error)) return
      call must_refuse(error, err, "FMO", "vmfc", "fmo", .false., METHOD_TYPE_HF)
      if (allocated(error)) return
      call must_refuse(error, err, "GFN2", "vmfc", "mbe", .false., METHOD_TYPE_GFN2)
      if (allocated(error)) return
      call must_refuse(error, err, "EFP2", "vmfc", "mbe", .false., METHOD_TYPE_EFP2)
      if (allocated(error)) return

      ! The full-basis scheme is held to every refusal VMFC is.
      call must_refuse(error, err, "GMBE", "ssfc", "mbe", .true., METHOD_TYPE_HF)
      if (allocated(error)) return
      call must_refuse(error, err, "EE-MBE", "ssfc", "ee-mbe", .false., METHOD_TYPE_HF)
      if (allocated(error)) return
      call must_refuse(error, err, "FMO", "ssfc", "fmo", .false., METHOD_TYPE_HF)
      if (allocated(error)) return
      call must_refuse(error, err, "EFMO", "ssfc", "efmo", .false., METHOD_TYPE_HF)
      if (allocated(error)) return
      call must_refuse(error, err, "GFN2", "ssfc", "mbe", .false., METHOD_TYPE_GFN2)
      if (allocated(error)) return
      call must_refuse(error, err, "EFP2", "ssfc", "mbe", .false., METHOD_TYPE_EFP2)
      if (allocated(error)) return

      ! A scheme this program does not implement must not read as `none`
      call must_refuse(error, err, "an unknown scheme", "boys-bernardi", "mbe", .false., &
                       METHOD_TYPE_HF)
      if (allocated(error)) return

   end subroutine test_counterpoise_refusals

   subroutine test_counterpoise_derivatives_refused(error)
      !! Counterpoise with a derivative is refused before any fragment runs
      !!
      !! Both schemes, every driver that needs a derivative, and the optimizer's
      !! shape of the request -- a gradient over a supplied list -- which has to
      !! be told it asked for a derivative and not that its list was supplied.
      type(error_type), allocatable, intent(out) :: error
      type(driver_config_t) :: driver
      type(error_t) :: err
      character(len=4), parameter :: SCHEMES(2) = ["vmfc", "ssfc"]
      integer, parameter :: DRIVERS(3) = [CALC_TYPE_GRADIENT, CALC_TYPE_HESSIAN, CALC_TYPE_OPTIMIZE]
      integer :: s, d

      driver%expansion_kind = "mbe"
      driver%allow_overlapping_fragments = .false.
      driver%method_config%method_type = METHOD_TYPE_HF
      driver%method_config%backend = "libcint"

      do s = 1, size(SCHEMES)
         driver%counterpoise = SCHEMES(s)

         driver%calc_type = CALC_TYPE_ENERGY
         call err%clear()
         call check_counterpoise_support(driver, err)
         call check(error,.not. err%has_error(), &
                    SCHEMES(s)//" with an energy must be allowed: "//err%get_message())
         if (allocated(error)) return

         do d = 1, size(DRIVERS)
            driver%calc_type = DRIVERS(d)
            call err%clear()
            call check_counterpoise_support(driver, err)
            call check(error, err%has_error(), &
                       SCHEMES(s)//" with a derivative driver must be refused up front")
            if (allocated(error)) return
            call check(error, index(err%get_message(), "energies only") > 0, &
                       "the refusal should name the derivative, not something else: "// &
                       err%get_message())
            if (allocated(error)) return
         end do
      end do

      ! The same derivative without counterpoise is not this check's business.
      driver%counterpoise = "none"
      driver%calc_type = CALC_TYPE_GRADIENT
      call err%clear()
      call check_counterpoise_support(driver, err)
      call check(error,.not. err%has_error(), &
                 "a gradient without counterpoise must still be allowed: "//err%get_message())
   end subroutine test_counterpoise_derivatives_refused

   subroutine test_counterpoise_cuest_refused(error)
      !! Counterpoise on cuEST is refused before any fragment runs; terco runs it
      !!
      !! cuEST cannot place a ghost centre, so it would solve the monomer in the
      !! dimer's basis with a nucleus on every ghost -- a highly charged complex
      !! -- and converge. A valid-looking number that is not a counterpoise
      !! correction. terco takes elements apart from charges and is allowed.
      type(error_type), allocatable, intent(out) :: error
      type(driver_config_t) :: driver
      type(error_t) :: err
      character(len=7), parameter :: REFUSED_NAMES(3) = ["cuest  ", "gpu    ", "CUEST  "]
      character(len=7), parameter :: ALLOWED_NAMES(4) = ["libcint", "cpu    ", "terco  ", "TERCO  "]
      integer :: i

      driver%counterpoise = "vmfc"
      driver%expansion_kind = "mbe"
      driver%allow_overlapping_fragments = .false.
      driver%method_config%method_type = METHOD_TYPE_HF

      do i = 1, size(REFUSED_NAMES)
         driver%method_config%backend = REFUSED_NAMES(i)
         call err%clear()
         call check_counterpoise_support(driver, err)
         call check(error, err%has_error(), &
                    "counterpoise on backend '"//trim(REFUSED_NAMES(i))//"' must be refused")
         if (allocated(error)) return
         call check(error, index(err%get_message(), "cuEST backend") > 0, &
                    "the refusal should name the backend, not something else: "// &
                    err%get_message())
         if (allocated(error)) return
      end do

      do i = 1, size(ALLOWED_NAMES)
         driver%method_config%backend = ALLOWED_NAMES(i)
         call err%clear()
         call check_counterpoise_support(driver, err)
         call check(error,.not. err%has_error(), &
                    "counterpoise on backend '"//trim(ALLOWED_NAMES(i))//"' must be allowed: "// &
                    err%get_message())
         if (allocated(error)) return
      end do

      ! `auto` is the GPU exactly when this build resolves it to cuEST.
      driver%method_config%backend = "auto"
      call err%clear()
      call check_counterpoise_support(driver, err)
      call check(error, err%has_error() .eqv. cuest_backend_available(), &
                 "counterpoise on 'auto' must be refused exactly when 'auto' is cuEST")
      if (allocated(error)) return

      ! A semi-empirical method is refused for its own reason first.
      driver%method_config%method_type = METHOD_TYPE_GFN2
      driver%method_config%backend = "cuest"
      call err%clear()
      call check_counterpoise_support(driver, err)
      call check(error, index(err%get_message(), "basis set to ghost") > 0, &
                 "a semi-empirical method should be told about the method first: "// &
                 err%get_message())
   end subroutine test_counterpoise_cuest_refused

   subroutine must_refuse(error, err, label, scheme, expansion, overlapping, method_type)
      !! This combination must come back as an error rather than as a number
      type(error_type), allocatable, intent(inout) :: error
      type(error_t), intent(inout) :: err
      character(len=*), intent(in) :: label, scheme, expansion
      logical, intent(in) :: overlapping
      integer, intent(in) :: method_type

      type(driver_config_t) :: driver

      call err%clear()
      driver%counterpoise = scheme
      driver%expansion_kind = expansion
      driver%allow_overlapping_fragments = overlapping
      driver%method_config%method_type = method_type
      call check_counterpoise_support(driver, err)
      call check(error, err%has_error(), &
                 "counterpoise with "//label//" must be refused, not ignored")
      call err%clear()
   end subroutine must_refuse

   subroutine test_raman_support(error)
      !! Which fragmentations may carry `properties.raman`, on the type directly
      !!
      !! A many-body expansion over disjoint fragments assembles the
      !! polarizability derivatives. Overlapping fragments do not, and before
      !! this check such a deck ran to the end with the Raman column missing.
      type(error_type), allocatable, intent(out) :: error
      type(driver_config_t) :: driver
      type(error_t) :: err

      driver%method_config%properties%raman = .true.

      driver%nlevel = 0
      call check_raman_support(driver, err)
      call check(error,.not. err%has_error(), "an unfragmented run must pass: "// &
                 err%get_message())
      if (allocated(error)) return

      driver%nlevel = 2
      driver%expansion_kind = "mbe"
      driver%allow_overlapping_fragments = .false.
      call check_raman_support(driver, err)
      call check(error,.not. err%has_error(), "Raman over MBE must pass: "// &
                 err%get_message())
      if (allocated(error)) return

      driver%allow_overlapping_fragments = .true.
      call check_raman_support(driver, err)
      call check(error, err%has_error() .and. &
                 index(err%get_message(), "properties.raman") > 0, &
                 "Raman over overlapping fragments was not refused by name")
      if (allocated(error)) return
      call err%clear()

      ! And without the request the same configuration is none of its business.
      driver%method_config%properties%raman = .false.
      call check_raman_support(driver, err)
      call check(error,.not. err%has_error(), "no Raman request must pass")
   end subroutine test_raman_support

   subroutine test_bond_order_support(error)
      !! Which fragmentations may carry `properties.bond_orders` and
      !! `properties.bonding_analysis`, on the type directly
      !!
      !! A many-body expansion over disjoint fragments assembles both
      !! atom-pair matrices. Overlapping fragments and the embedded schemes do
      !! not, and before this check such a deck finished with neither.
      type(error_type), allocatable, intent(out) :: error
      type(driver_config_t) :: driver
      type(error_t) :: err

      driver%method_config%properties%bond_order_scheme = "mayer"

      driver%nlevel = 0
      call check_bond_order_support(driver, err)
      call check(error,.not. err%has_error(), "an unfragmented run must pass: "// &
                 err%get_message())
      if (allocated(error)) return

      driver%nlevel = 2
      driver%expansion_kind = "mbe"
      driver%allow_overlapping_fragments = .false.
      call check_bond_order_support(driver, err)
      call check(error,.not. err%has_error(), "bond orders over MBE must pass: "// &
                 err%get_message())
      if (allocated(error)) return

      driver%allow_overlapping_fragments = .true.
      call check_bond_order_support(driver, err)
      call check(error, err%has_error() .and. &
                 index(err%get_message(), "properties.bond_orders") > 0, &
                 "bond orders over overlapping fragments were not refused by name")
      if (allocated(error)) return
      call err%clear()

      driver%allow_overlapping_fragments = .false.
      driver%expansion_kind = "fmo"
      deallocate (driver%method_config%properties%bond_order_scheme)
      driver%method_config%properties%bonding_analysis = "gms_quao"
      call check_bond_order_support(driver, err)
      call check(error, err%has_error() .and. &
                 index(err%get_message(), "properties.bonding_analysis") > 0, &
                 "a bonding analysis under FMO was not refused by name")
      if (allocated(error)) return
      call err%clear()

      ! And without either request the same configuration is none of its business.
      driver%method_config%properties%bonding_analysis = "none"
      call check_bond_order_support(driver, err)
      call check(error,.not. err%has_error(), "no bonding request must pass")
   end subroutine test_bond_order_support

   subroutine test_adaptation_split_support(error)
      !! The resolution of the energy of formation is a whole-molecule quantity
      !!
      !! It measures a molecule against its free atoms. A fragment is not the
      !! molecule and a hydrogen cap stands for no free atom, so any
      !! fragmentation is refused -- a many-body expansion over disjoint
      !! fragments included, which assembles the bond index and not this.
      type(error_type), allocatable, intent(out) :: error
      type(driver_config_t) :: driver
      type(error_t) :: err

      driver%method_config%properties%bonding_analysis = "gms_quao"
      driver%method_config%properties%bonding_adaptation_split = .true.

      driver%nlevel = 0
      call check_adaptation_split_support(driver, err)
      call check(error,.not. err%has_error(), "an unfragmented run must pass: "// &
                 err%get_message())
      if (allocated(error)) return

      driver%nlevel = 2
      driver%expansion_kind = "mbe"
      driver%allow_overlapping_fragments = .false.
      call check_adaptation_split_support(driver, err)
      call check(error, err%has_error() .and. &
                 index(err%get_message(), "adaptation_split") > 0, &
                 "the adaptation split over fragments was not refused by name")
      if (allocated(error)) return
      call err%clear()

      ! Without the request the same fragmentation is none of its business.
      driver%method_config%properties%bonding_adaptation_split = .false.
      call check_adaptation_split_support(driver, err)
      call check(error,.not. err%has_error(), "no split requested must pass")
   end subroutine test_adaptation_split_support

   subroutine test_bonding_tables_need_an_analysis(error)
      !! An energy table asked for beside `"type": "none"` is refused by name
      !!
      !! The reader requires `type` in the block, so a deck cannot leave it
      !! out; it can still say `"none"` and ask for a table, and that deck ran
      !! to the end, wrote nothing and said nothing.
      type(error_type), allocatable, intent(out) :: error
      type(driver_config_t) :: driver
      type(error_t) :: err
      character(len=20), parameter :: KEYS(3) = ["energy_decomposition", &
                                                 "no_sharing          ", &
                                                 "adaptation_split    "]
      integer :: k

      do k = 1, size(KEYS)
         driver%method_config%properties%bonding_analysis = "none"
         driver%method_config%properties%bonding_energy = k == 1
         driver%method_config%properties%bonding_no_sharing = k == 2
         driver%method_config%properties%bonding_adaptation_split = k == 3
         call err%clear()
         call check_bonding_analysis_support(driver, err)
         call check(error, err%has_error(), trim(KEYS(k))//" without an analysis "// &
                    "was not refused")
         if (allocated(error)) return
         call check(error, index(err%get_message(), "properties.bonding_analysis."// &
                                 trim(KEYS(k))) > 0 .and. &
                    index(err%get_message(), "properties.bonding_analysis.type") > 0, &
                    "the refusal should name the key and the type: "//err%get_message())
         if (allocated(error)) return

         ! With the analysis named the same request is none of this check's
         ! business on the CPU backend.
         driver%method_config%properties%bonding_analysis = "gms_quao"
         driver%method_config%backend = "libcint"
         call err%clear()
         call check_bonding_analysis_support(driver, err)
         call check(error,.not. err%has_error(), trim(KEYS(k))//" with the analysis "// &
                    "named must pass: "//err%get_message())
         if (allocated(error)) return
      end do

      ! Nothing asked for, nothing to refuse.
      driver%method_config%properties%bonding_analysis = "none"
      driver%method_config%properties%bonding_adaptation_split = .false.
      call err%clear()
      call check_bonding_analysis_support(driver, err)
      call check(error,.not. err%has_error(), "a deck without a bonding analysis "// &
                 "must pass: "//err%get_message())
   end subroutine test_bonding_tables_need_an_analysis

   subroutine test_bonding_cuest_refused(error)
      !! The bonding analysis on cuEST is refused before anything runs; terco runs it
      !!
      !! cuEST never reads the bonding keywords. A deck asking for the analysis
      !! there converged, said nothing and wrote no table, where even
      !! `properties.bond_orders` at least warned. terco hands its orbitals to
      !! the CPU analysis and is allowed.
      type(error_type), allocatable, intent(out) :: error
      type(driver_config_t) :: driver
      type(error_t) :: err
      character(len=7), parameter :: REFUSED_NAMES(3) = ["cuest  ", "gpu    ", "CUEST  "]
      character(len=7), parameter :: ALLOWED_NAMES(4) = ["libcint", "cpu    ", "terco  ", "TERCO  "]
      integer :: i

      driver%method_config%method_type = METHOD_TYPE_HF
      driver%method_config%properties%bonding_analysis = "gms_quao"
      driver%method_config%properties%bonding_minimal_basis = "caambs"

      do i = 1, size(REFUSED_NAMES)
         driver%method_config%backend = REFUSED_NAMES(i)
         call err%clear()
         call check_bonding_analysis_support(driver, err)
         call check(error, err%has_error(), "the bonding analysis on backend '"// &
                    trim(REFUSED_NAMES(i))//"' must be refused")
         if (allocated(error)) return
         call check(error, index(err%get_message(), "properties.bonding_analysis") > 0 &
                    .and. index(err%get_message(), "cuEST backend") > 0, &
                    "the refusal should name the keyword and the backend: "// &
                    err%get_message())
         if (allocated(error)) return
      end do

      do i = 1, size(ALLOWED_NAMES)
         driver%method_config%backend = ALLOWED_NAMES(i)
         call err%clear()
         call check_bonding_analysis_support(driver, err)
         call check(error,.not. err%has_error(), "the bonding analysis on backend '"// &
                    trim(ALLOWED_NAMES(i))//"' must be allowed: "//err%get_message())
         if (allocated(error)) return
      end do

      ! `auto` is the GPU exactly when this build resolves it to cuEST ...
      driver%method_config%backend = "auto"
      call err%clear()
      call check_bonding_analysis_support(driver, err)
      call check(error, err%has_error() .eqv. cuest_backend_available(), &
                 "the bonding analysis on 'auto' must be refused exactly when 'auto' "// &
                 "is cuEST")
      if (allocated(error)) return

      ! ... and never for a relativistic deck, which `auto` hands to the CPU
      ! backend on every build.
      driver%method_config%relativistic = "sfx2c1e"
      call err%clear()
      call check_bonding_analysis_support(driver, err)
      call check(error,.not. err%has_error(), "'auto' with model.relativistic runs "// &
                 "on the CPU backend and must be allowed: "//err%get_message())
      if (allocated(error)) return
      driver%method_config%relativistic = "none"

      ! Without the analysis cuEST is none of this check's business.
      driver%method_config%backend = "cuest"
      driver%method_config%properties%bonding_analysis = "none"
      call err%clear()
      call check_bonding_analysis_support(driver, err)
      call check(error,.not. err%has_error(), "cuEST without a bonding analysis must "// &
                 "pass: "//err%get_message())
   end subroutine test_bonding_cuest_refused

   subroutine test_bonding_terco_pcm_refused(error)
      !! The energy tables under a continuum are refused on terco as on the CPU
      !!
      !! terco converges solvated orbitals and passes them to the CPU
      !! analysis, whose energy resolution is built from gas-phase operators.
      !! The CPU bridge refuses the combination for its own SCF; nothing did
      !! for terco's. The bonding tables themselves are overlaps and run.
      type(error_type), allocatable, intent(out) :: error
      type(driver_config_t) :: driver
      type(error_t) :: err
      character(len=20), parameter :: KEYS(3) = ["energy_decomposition", &
                                                 "no_sharing          ", &
                                                 "adaptation_split    "]
      integer :: k

      driver%method_config%method_type = METHOD_TYPE_HF
      driver%method_config%backend = "terco"
      driver%method_config%properties%bonding_analysis = "gms_quao"
      driver%method_config%pcm%enabled = .true.

      do k = 1, size(KEYS)
         driver%method_config%properties%bonding_energy = k == 1
         driver%method_config%properties%bonding_no_sharing = k == 2
         driver%method_config%properties%bonding_adaptation_split = k == 3
         call err%clear()
         call check_bonding_analysis_support(driver, err)
         call check(error, err%has_error(), trim(KEYS(k))//" under keywords.pcm on "// &
                    "terco was not refused")
         if (allocated(error)) return
         call check(error, index(err%get_message(), "properties.bonding_analysis."// &
                                 trim(KEYS(k))) > 0 .and. &
                    index(err%get_message(), "keywords.pcm") > 0 .and. &
                    index(err%get_message(), "terco") > 0, &
                    "the refusal should name the key, the continuum and the backend: "// &
                    err%get_message())
         if (allocated(error)) return
      end do

      ! The tables alone are overlaps and are allowed under a continuum.
      driver%method_config%properties%bonding_energy = .false.
      driver%method_config%properties%bonding_no_sharing = .false.
      driver%method_config%properties%bonding_adaptation_split = .false.
      call err%clear()
      call check_bonding_analysis_support(driver, err)
      call check(error,.not. err%has_error(), "the bonding tables under keywords.pcm "// &
                 "on terco must be allowed: "//err%get_message())
      if (allocated(error)) return

      ! And without the continuum the energy tables are too.
      driver%method_config%pcm%enabled = .false.
      driver%method_config%properties%bonding_adaptation_split = .true.
      call err%clear()
      call check_bonding_analysis_support(driver, err)
      call check(error,.not. err%has_error(), "the adaptation split on terco in the "// &
                 "gas phase must be allowed: "//err%get_message())
   end subroutine test_bonding_terco_pcm_refused

   subroutine test_bonding_correlating_over_fragments(error)
      !! A fragmented run that would build correlating orbitals is refused by name
      !!
      !! The quasi-atomic correlating orbitals are built whenever the analysis
      !! is handed a correlated density and a minimal basis with correlating
      !! shells. Their counts are on the result and in the output of one
      !! calculation; nothing sums them over terms or sends them between
      !! ranks, so a fragmented run computed them in every term and wrote none.
      type(error_type), allocatable, intent(out) :: error
      type(driver_config_t) :: driver
      type(error_t) :: err

      driver%method_config%method_type = METHOD_TYPE_HF
      driver%method_config%backend = "libcint"
      driver%method_config%properties%bonding_analysis = "gms_quao"
      driver%method_config%properties%bonding_minimal_basis = "caambs"
      driver%method_config%properties%density = "relaxed"
      driver%nlevel = 2
      driver%expansion_kind = "mbe"
      driver%allow_overlapping_fragments = .false.

      call check_bonding_analysis_support(driver, err)
      call check(error, err%has_error(), "correlating orbitals over fragments were "// &
                 "not refused")
      if (allocated(error)) return
      call check(error, index(err%get_message(), &
                              "properties.bonding_analysis.minimal_basis 'caambs'") > 0 &
                 .and. index(err%get_message(), "caambs-correlating") > 0 &
                 .and. index(err%get_message(), "fragments") > 0, &
                 "the refusal should name the set, its correlating basis and the "// &
                 "fragmentation: "//err%get_message())
      if (allocated(error)) return

      ! The same run on a set without correlating shells assembles its bond
      ! index and has nothing to lose.
      driver%method_config%properties%bonding_minimal_basis = "aambs"
      call err%clear()
      call check_bonding_analysis_support(driver, err)
      call check(error,.not. err%has_error(), "a set without correlating shells must "// &
                 "pass over fragments: "//err%get_message())
      if (allocated(error)) return

      ! On the reference's own determinant there is no density outside the
      ! quasi-atomic orbitals to assign, whatever the set.
      driver%method_config%properties%bonding_minimal_basis = "caambs"
      driver%method_config%properties%density = "scf"
      call err%clear()
      call check_bonding_analysis_support(driver, err)
      call check(error,.not. err%has_error(), "a reference determinant builds no "// &
                 "correlating orbitals and must pass: "//err%get_message())
      if (allocated(error)) return

      ! And one calculation writes them, so it is none of this check's business.
      driver%method_config%properties%density = "relaxed"
      driver%nlevel = 0
      call err%clear()
      call check_bonding_analysis_support(driver, err)
      call check(error,.not. err%has_error(), "an unfragmented run must pass: "// &
                 err%get_message())
   end subroutine test_bonding_correlating_over_fragments

   subroutine test_probe_units(error)
      !! Probe points reach the method in Bohr whichever unit the deck is in
      !!
      !! A deck in ångström has its points converted with its geometry. One
      !! that sets `schema.units` to bohr has them taken as they are: a point
      !! one ångström above a ring would otherwise land at 1.89 ångström and
      !! print a plausible shift for the wrong place.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(driver_config_t) :: driver
      real(dp), parameter :: BOHR_PER_ANGSTROM = 1.8897261254578281_dp

      allocate (config%nmr_probes(3, 1))
      config%nmr_probes(:, 1) = [0.0_dp, -0.5_dp, 1.0_dp]
      config%nmr_shielding = .true.
      call config_to_driver(config, driver)
      call check(error, allocated(driver%method_config%properties%nmr_probes), &
                 "the probes did not reach the method")
      if (allocated(error)) return
      call check(error, maxval(abs(driver%method_config%properties%nmr_probes(:, 1) &
                                   - BOHR_PER_ANGSTROM*[0.0_dp, -0.5_dp, 1.0_dp])) &
                 < 1.0e-9_dp, "probes in an angstrom deck were not converted to Bohr")
      if (allocated(error)) return

      config%units = "bohr"
      call config_to_driver(config, driver)
      call check(error, maxval(abs(driver%method_config%properties%nmr_probes(:, 1) &
                                   - [0.0_dp, -0.5_dp, 1.0_dp])) < 1.0e-14_dp, &
                 "probes in a bohr deck were converted as if they were angstrom")
   end subroutine test_probe_units

   subroutine test_property_support(error)
      !! Which fragmentations may carry `properties.nmr` and
      !! `properties.spin_spin_coupling`, checked on the type directly
      !!
      !! A many-body expansion assembles shieldings, over disjoint fragments
      !! or overlapping ones, and nothing else here assembles either property.
      !! Before this check a deck asking for one under FMO ran to the end and
      !! wrote no section, which reads as a finished calculation.
      type(error_type), allocatable, intent(out) :: error
      type(driver_config_t) :: driver
      type(error_t) :: err

      ! Unfragmented: none of this check's business, whatever is asked.
      driver%nlevel = 0
      driver%method_config%properties%nmr_shielding = .true.
      driver%method_config%properties%spin_spin_coupling = .true.
      call check_property_support(driver, err)
      call check(error,.not. err%has_error(), "an unfragmented run must pass: "// &
                 err%get_message())
      if (allocated(error)) return

      ! Shieldings over a plain expansion are the supported fragmented case.
      driver%nlevel = 2
      driver%expansion_kind = "mbe"
      driver%allow_overlapping_fragments = .false.
      driver%method_config%properties%spin_spin_coupling = .false.
      call check_property_support(driver, err)
      call check(error,.not. err%has_error(), "shieldings over MBE must pass: "// &
                 err%get_message())
      if (allocated(error)) return

      ! Couplings are refused there, by their own name.
      driver%method_config%properties%spin_spin_coupling = .true.
      call check_property_support(driver, err)
      call check(error, err%has_error() .and. &
                 index(err%get_message(), "properties.spin_spin_coupling") > 0, &
                 "couplings over fragments were not refused by name")
      if (allocated(error)) return
      call err%clear()
      driver%method_config%properties%spin_spin_coupling = .false.

      ! Shieldings under a field are refused; over overlapping fragments the
      ! inclusion-exclusion terms assemble them and the deck passes.
      driver%expansion_kind = "fmo"
      call check_property_support(driver, err)
      call check(error, err%has_error() .and. index(err%get_message(), "properties.nmr") > 0, &
                 "shieldings under FMO were not refused by name")
      if (allocated(error)) return
      call err%clear()
      driver%expansion_kind = "mbe"
      driver%allow_overlapping_fragments = .true.
      call check_property_support(driver, err)
      call check(error,.not. err%has_error(), "shieldings over overlapping fragments "// &
                 "must pass: "//err%get_message())
      if (allocated(error)) return

      ! A fragmented Hessian is differenced from displaced gradients, which
      ! carry no shieldings: the deck ran to the end and wrote none.
      driver%allow_overlapping_fragments = .false.
      driver%calc_type = CALC_TYPE_HESSIAN
      call check_property_support(driver, err)
      call check(error, err%has_error() .and. index(err%get_message(), "Hessian") > 0, &
                 "shieldings on a fragmented Hessian run were not refused by name")
      if (allocated(error)) return
      call err%clear()

      ! A point in space belongs to no fragment: probes are refused over the
      ! expansion that assembles the nuclei's own shieldings, and pass
      ! unfragmented.
      driver%calc_type = CALC_TYPE_ENERGY
      allocate (driver%method_config%properties%nmr_probes(3, 1))
      driver%method_config%properties%nmr_probes = 0.0_dp
      call check_property_support(driver, err)
      call check(error, err%has_error() .and. &
                 index(err%get_message(), "properties.nmr.probes") > 0, &
                 "probes over fragments were not refused by name")
      if (allocated(error)) return
      call err%clear()
      driver%nlevel = 0
      call check_property_support(driver, err)
      call check(error,.not. err%has_error(), "probes on an unfragmented run must pass: "// &
                 err%get_message())
      if (allocated(error)) return

      ! The field gradient is of the whole molecule's field: refused over
      ! fragments by its own name, and none of this check's business without.
      deallocate (driver%method_config%properties%nmr_probes)
      driver%method_config%properties%nmr_shielding = .false.
      driver%method_config%properties%electric_field_gradient = .true.
      call check_property_support(driver, err)
      call check(error,.not. err%has_error(), "a field gradient on an unfragmented run "// &
                 "must pass: "//err%get_message())
      if (allocated(error)) return
      driver%nlevel = 2
      call check_property_support(driver, err)
      call check(error, err%has_error() .and. &
                 index(err%get_message(), "properties.electric_field_gradient") > 0, &
                 "a field gradient over fragments was not refused by name")
   end subroutine test_property_support

   subroutine test_efp_support(error)
      !! Which drivers an EFP2 run accepts
      !!
      !! It used to accept all of them: a Gradient or Hessian deck finished
      !! successfully having written the energy and nothing else. The message
      !! has to name both EFP and the driver, since that is all the caller has
      !! to go on.
      type(error_type), allocatable, intent(out) :: error
      type(driver_config_t) :: driver
      type(error_t) :: err
      ! The last is no driver there is: one added later has to be let in on
      ! purpose, not by being forgotten here.
      integer(int32), parameter :: REFUSED(5) = [CALC_TYPE_HESSIAN, CALC_TYPE_OPTIMIZE, &
                                                 CALC_TYPE_CONFORMERS, &
                                                 CALC_TYPE_INTERACTION_ENERGY, 999_int32]
      integer :: k

      driver%method_config%method_type = METHOD_TYPE_EFP2
      driver%calc_type = CALC_TYPE_ENERGY
      call check_efp_support(driver, err)
      call check(error,.not. err%has_error(), "an EFP energy must be allowed")
      if (allocated(error)) return
      driver%calc_type = CALC_TYPE_GRADIENT
      call check_efp_support(driver, err)
      call check(error,.not. err%has_error(), "an EFP gradient must be allowed")
      if (allocated(error)) return
      driver%calc_type = CALC_TYPE_DYNAMICS
      call check_efp_support(driver, err)
      call check(error,.not. err%has_error(), "EFP dynamics must be allowed")
      if (allocated(error)) return

      do k = 1, size(REFUSED)
         call err%clear()
         driver%calc_type = REFUSED(k)
         call check_efp_support(driver, err)
         call check(error, err%has_error(), "EFP accepted a driver it cannot answer")
         if (allocated(error)) return
         call check(error, index(err%get_message(), "EFP") > 0 .and. &
                    index(err%get_message(), trim(calc_type_to_string(REFUSED(k)))) > 0, &
                    "the refusal does not name EFP and the driver: "//err%get_message())
         if (allocated(error)) return
      end do

      ! No other method's business.
      call err%clear()
      driver%method_config%method_type = METHOD_TYPE_HF
      driver%calc_type = CALC_TYPE_HESSIAN
      call check_efp_support(driver, err)
      call check(error,.not. err%has_error(), "the EFP check refused a Hartree-Fock Hessian")
   end subroutine test_efp_support

   subroutine test_interaction_energy_support(error)
      !! What `check_interaction_energy_support` allows, and what it refuses
      !!
      !! The driver runs this for every caller, a session and the C API among
      !! them, which build a `driver_config_t` without a deck -- so it is
      !! tested on the type directly. Each refusal is checked by its message,
      !! not only its flag: a configuration written to be refused for one
      !! reason can be refused for another, and a flag alone would pass a test
      !! of a guard that does not exist.
      type(error_type), allocatable, intent(out) :: error
      type(driver_config_t) :: driver, plain
      type(error_t) :: err

      ! The supported run, so a guard that refuses everything fails here.
      call interaction_driver(driver)
      call check_interaction_energy_support(driver, 6, err)
      call check(error,.not. err%has_error(), &
                 "InteractionEnergy over MBE(2) with an ab initio method must be allowed: "// &
                 err%get_message())
      if (allocated(error)) return

      ! Counterpoise at level 2 composes -- the pair builds its own ghosted rows.
      driver%counterpoise = "vmfc"
      call check_interaction_energy_support(driver, 6, err)
      call check(error,.not. err%has_error(), "vmfc at level 2 must be allowed: "//err%get_message())
      if (allocated(error)) return

      ! And every other driver with no reference is none of this check's business.
      call err%clear()
      plain%calc_type = CALC_TYPE_ENERGY
      call check_interaction_energy_support(plain, 6, err)
      call check(error,.not. err%has_error(), "an Energy run with no reference must pass")
      if (allocated(error)) return

      call interaction_driver(driver)
      driver%calc_type = CALC_TYPE_ENERGY
      call refused_with(error, driver, 6, "only read by", "a reference with driver Energy")
      if (allocated(error)) return

      call interaction_driver(driver)
      driver%reference_fragment = 0
      call refused_with(error, driver, 6, "needs keywords.fragmentation.reference_fragment", &
                        "InteractionEnergy with no reference")
      if (allocated(error)) return

      ! 1-based here: 7 of 6 is the deck's index 6, one past the end, and -1
      ! is what the adapter stores for a negative deck index.
      call interaction_driver(driver)
      driver%reference_fragment = 7
      call refused_with(error, driver, 6, "out of range", "a reference past the last fragment")
      if (allocated(error)) return
      driver%reference_fragment = -1
      call refused_with(error, driver, 6, "out of range", "a negative reference")
      if (allocated(error)) return

      call interaction_driver(driver)
      call refused_with(error, driver, 1, "at least two fragments", "an unfragmented system")
      if (allocated(error)) return

      call interaction_driver(driver)
      driver%nlevel = 1
      call refused_with(error, driver, 6, "level of 2 or more", "level 1")
      if (allocated(error)) return

      call interaction_driver(driver)
      driver%allow_overlapping_fragments = .true.
      call refused_with(error, driver, 6, "GMBE", "GMBE")
      if (allocated(error)) return

      ! FMO2 composes: every monomer is still solved in the field of all the
      ! others, and only the pairs without the reference are skipped.
      call interaction_driver(driver)
      driver%expansion_kind = "fmo"
      call err%clear()
      call check_interaction_energy_support(driver, 6, err)
      call check(error,.not. err%has_error(), &
                 "InteractionEnergy under FMO2 must be allowed: "//err%get_message())
      if (allocated(error)) return

      ! FMO3 does not: a triple holding the reference needs the pair of its
      ! other two fragments. The refusal says why and names level 2.
      call interaction_driver(driver)
      driver%expansion_kind = "fmo"
      driver%nlevel = 3
      call refused_with(error, driver, 6, "needs level 2 (FMO2)", "FMO3")
      if (allocated(error)) return
      call refused_with(error, driver, 6, "pair of its other two fragments", "FMO3")
      if (allocated(error)) return

      call interaction_driver(driver)
      driver%expansion_kind = "efmo"
      call refused_with(error, driver, 6, "method 'efmo'", "EFMO")
      if (allocated(error)) return

      call interaction_driver(driver)
      driver%expansion_kind = "ee-mbe"
      call refused_with(error, driver, 6, "method 'ee-mbe'", "EE-MBE")
      if (allocated(error)) return
      call refused_with(error, driver, 6, "not the pair's interaction energy", "EE-MBE")
      if (allocated(error)) return

      ! VMFC above level 2 composes as it does at level 2: every ghosted row a
      ! term subtracts is built from that term, which the reduced list keeps.
      ! It was refused while the counterpoise recursion dropped a ghosted row's
      ! ghosts; allowed now, and pinned against the full expansion in the
      ! validation suite.
      call interaction_driver(driver)
      driver%nlevel = 3
      driver%counterpoise = "vmfc"
      call err%clear()
      call check_interaction_energy_support(driver, 6, err)
      call check(error,.not. err%has_error(), "vmfc at level 3 must be allowed: "// &
                 err%get_message())
      if (allocated(error)) return

      call interaction_driver(driver)
      driver%method_config%method_type = METHOD_TYPE_EFP2
      call refused_with(error, driver, 6, "EFP", "EFP")
      if (allocated(error)) return

      call interaction_driver(driver)
      driver%method_config%neo%active = .true.
      call refused_with(error, driver, 6, "keywords.neo", "NEO")
   end subroutine test_interaction_energy_support

   subroutine interaction_driver(driver)
      !! An InteractionEnergy configuration every check accepts
      type(driver_config_t), intent(out) :: driver

      driver%calc_type = CALC_TYPE_INTERACTION_ENERGY
      driver%reference_fragment = 1
      driver%nlevel = 2
      driver%expansion_kind = "mbe"
      driver%allow_overlapping_fragments = .false.
      driver%method_config%method_type = METHOD_TYPE_HF
   end subroutine interaction_driver

   subroutine refused_with(error, driver, n_fragments, text, label)
      !! This configuration must be refused, with `text` in the message
      type(error_type), allocatable, intent(inout) :: error
      type(driver_config_t), intent(in) :: driver
      integer, intent(in) :: n_fragments
      character(len=*), intent(in) :: text, label

      type(error_t) :: err

      call check_interaction_energy_support(driver, n_fragments, err)
      call check(error, err%has_error(), "InteractionEnergy with "//label//" must be refused")
      if (allocated(error)) return
      call check(error, index(err%get_message(), text) > 0, &
                 "InteractionEnergy with "//label//" was refused for another reason: "// &
                 err%get_message())
   end subroutine refused_with

   subroutine write_pcm_input(method, extra_model)
      !! A deck asking for a continuum, for whichever reference
      character(len=*), intent(in) :: method
      character(len=*), intent(in) :: extra_model
      integer :: unit

      open (newunit=unit, file=SCRATCH_FILE, status="replace", action="write")
      write (unit, "(A)") "{"
      write (unit, "(A)") '  "schema": {"name": "roundtrip", "version": "1.0"},'
      write (unit, "(A)") '  "model": {'
      write (unit, "(A)") '    "method": "'//method//'",'
      if (len_trim(extra_model) > 0) then
         write (unit, "(A)") '    "basis": "cc-pvdz",'
         write (unit, "(A)") "    "//extra_model
      else
         write (unit, "(A)") '    "basis": "cc-pvdz"'
      end if
      write (unit, "(A)") "  },"
      write (unit, "(A)") '  "driver": "Energy",'
      write (unit, "(A)") '  "keywords": {"pcm": {"dielectric": 78.4, "angular_points": 110}},'
      write (unit, "(A)") '  "molecules": [{'
      write (unit, "(A)") '    "symbols": ["He"], "geometry": [0.0, 0.0, 0.0],'
      write (unit, "(A)") '    "molecular_charge": 0, "molecular_multiplicity": 1'
      write (unit, "(A)") "  }]"
      write (unit, "(A)") "}"
      close (unit)
   end subroutine write_pcm_input

   subroutine test_pcm_reaches_every_reference(error)
      !! A continuum is a property of the reference, not of the functional
      !!
      !! `keywords.pcm` parses, validates and reaches `method_config` whatever
      !! the method is -- so a reference that forgets to copy it off the shared
      !! config produces a gas-phase number for a deck that asked for solvent,
      !! converged and of the right magnitude, with nothing in the output to say
      !! so. Hartree-Fock did exactly that, and MP2 and coupled cluster inherited
      !! it, because they are all configured through `configure_hf`.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(driver_config_t) :: driver
      class(qc_method_t), allocatable :: method
      type(error_t) :: parse_error

      call write_pcm_input("hf", "")
      call read_json_config_file(SCRATCH_FILE, config, parse_error)
      call remove_input()
      call check(error,.not. parse_error%has_error(), "a deck with keywords.pcm should parse")
      if (allocated(error)) return

      call check(error, config%pcm_enabled, "keywords.pcm must survive parsing")
      if (allocated(error)) return

      call config_to_driver(config, driver)
      call check(error, driver%method_config%pcm%enabled, &
                 "pcm must survive the config adapter")
      if (allocated(error)) return

      allocate (method, source=create_method(driver%method_config))
      select type (m => method)
      type is (hf_method_t)
         call check(error, m%options%pcm%enabled, &
                    "pcm must reach the Hartree-Fock method, not just the Kohn-Sham one")
         if (allocated(error)) return
         call check(error, m%options%pcm%dielectric, 78.4_dp, &
                    "the dielectric must reach the Hartree-Fock method")
      class default
         call check(error, .false., "method = hf should build an hf_method_t")
      end select
      deallocate (method)
      if (allocated(error)) return

      ! The path that already worked, so a fix to one cannot quietly break it.
      call write_pcm_input("dft", '"functional": "pbe0"')
      call read_json_config_file(SCRATCH_FILE, config, parse_error)
      call remove_input()
      call check(error,.not. parse_error%has_error(), "the Kohn-Sham deck should parse")
      if (allocated(error)) return

      call config_to_driver(config, driver)
      allocate (method, source=create_method(driver%method_config))
      select type (m => method)
      type is (dft_method_t)
         call check(error, m%options%pcm%enabled, "pcm must reach the Kohn-Sham method")
      class default
         call check(error, .false., "method = dft should build a dft_method_t")
      end select
   end subroutine test_pcm_reaches_every_reference

   subroutine test_hf_roundtrip(error)
      !! Error handling
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(driver_config_t) :: driver
      class(qc_method_t), allocatable :: method
      type(error_t) :: parse_error

      call write_input("hf", "")
      call read_json_config_file(SCRATCH_FILE, config, parse_error)
      call remove_input()

      call check(error,.not. parse_error%has_error(), "input should parse: "//parse_error%get_full_trace())
      if (allocated(error)) return

      ! Hop 1: parser -> mqc_config_t
      call check(error, allocated(config%basis), "basis must survive parsing")
      if (allocated(error)) return
      call check(error, trim(config%basis), "cc-pvdz", "basis value must survive parsing")
      if (allocated(error)) return

      ! Hop 2: mqc_config_t -> method_config_t
      call config_to_driver(config, driver)
      call check(error, trim(driver%method_config%basis_set), "cc-pvdz", &
                 "basis must survive the config adapter")
      if (allocated(error)) return
      call check(error, trim(driver%method_config%scf%aux_basis_set), "def2-universal-jkfit", &
                 "aux_basis must survive the config adapter")
      if (allocated(error)) return

      ! Hop 3: method_config_t -> concrete method options
      allocate (method, source=create_method(driver%method_config))
      select type (m => method)
      type is (hf_method_t)
         call check(error, trim(m%options%basis_set), "cc-pvdz", &
                    "basis must reach the HF method")
         if (allocated(error)) return
         call check(error, trim(m%options%aux_basis_set), "def2-universal-jkfit", &
                    "aux_basis must reach the HF method")
      class default
         call check(error, .false., "method = hf should build an hf_method_t")
      end select
   end subroutine test_hf_roundtrip

   subroutine test_bonding_roundtrip(error)
      !! Every `properties.bonding_analysis` field survives the config adapter
      !!
      !! Each is set away from its default on the parsed configuration and
      !! read back from `method_config%properties`. The reader's tests stop at
      !! `mqc_config_t` and the backends start at `properties`, so the adapter
      !! is the one hop nothing else holds: three of these fields were once
      !! dropped there by a change that added a fourth, and their keywords
      !! went on parsing and did nothing.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(driver_config_t) :: driver
      type(error_t) :: parse_error

      call write_input("hf", "")
      call read_json_config_file(SCRATCH_FILE, config, parse_error)
      call remove_input()
      call check(error,.not. parse_error%has_error(), "input should parse: "//parse_error%get_full_trace())
      if (allocated(error)) return

      config%bonding_analysis = "gms_quao"
      config%bonding_threshold = 2.5_dp
      config%bonding_energy = .true.
      config%bonding_no_sharing = .true.
      config%bonding_no_sharing_ci = "resolve"
      config%bonding_adaptation_split = .true.
      config%bonding_free_atom = "mcscf"
      config%bonding_atom_charges = [0, 1]
      config%bonding_restrict_localization = .true.
      config%bonding_max_sweeps = 4321
      config%bonding_minimal_basis = "aambs-nr"
      config%bonding_molden = .true.
      config%bonding_cube%selection = CUBE_LISTED
      config%bonding_cube%indices = [2, 5]
      config%bonding_cube%single_file = .true.
      config%bonding_cube%prefix = "roundtrip"

      call config_to_driver(config, driver)
      associate (p => driver%method_config%properties)
         call check(error, trim(p%bonding_analysis), "gms_quao", "type must survive the adapter")
         if (allocated(error)) return
         call check(error, abs(p%bonding_threshold - 2.5_dp) < 1.0e-12_dp, &
                    "energy_threshold must survive the adapter")
         if (allocated(error)) return
         call check(error, p%bonding_energy, "energy_decomposition must survive the adapter")
         if (allocated(error)) return
         call check(error, p%bonding_no_sharing, "no_sharing must survive the adapter")
         if (allocated(error)) return
         call check(error, trim(p%bonding_no_sharing_ci), "resolve", &
                    "no_sharing_ci must survive the adapter")
         if (allocated(error)) return
         call check(error, p%bonding_adaptation_split, "adaptation_split must survive the adapter")
         if (allocated(error)) return
         call check(error, trim(p%bonding_free_atom), "mcscf", &
                    "free_atom must survive the adapter")
         if (allocated(error)) return
         call check(error, allocated(p%bonding_atom_charges), &
                    "atom_charges must survive the adapter")
         if (allocated(error)) return
         call check(error, all(p%bonding_atom_charges == [0, 1]), &
                    "atom_charges must arrive as they were given")
         if (allocated(error)) return
         call check(error, p%bonding_restrict_localization, &
                    "restrict_localization must survive the adapter")
         if (allocated(error)) return
         call check(error, p%bonding_max_sweeps, 4321, &
                    "orientation_max_sweeps must survive the adapter")
         if (allocated(error)) return
         call check(error, trim(p%bonding_minimal_basis), "aambs-nr", &
                    "minimal_basis must survive the adapter")
         if (allocated(error)) return
         call check(error, p%bonding_molden, "molden must survive the adapter")
         if (allocated(error)) return
         call check(error, p%bonding_cube%selection, CUBE_LISTED, "cube must survive the adapter")
         if (allocated(error)) return
         call check(error, allocated(p%bonding_cube%indices), "cube indices must survive the adapter")
         if (allocated(error)) return
         call check(error, all(p%bonding_cube%indices == [2, 5]), &
                    "cube indices must arrive as they were given")
         if (allocated(error)) return
         call check(error, p%bonding_cube%single_file, "cube single_file must survive the adapter")
         if (allocated(error)) return
         call check(error, trim(p%bonding_cube%prefix), "roundtrip", &
                    "cube prefix must survive the adapter")
      end associate
   end subroutine test_bonding_roundtrip

   subroutine test_dft_roundtrip(error)
      !! Error handling
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(driver_config_t) :: driver
      class(qc_method_t), allocatable :: method
      type(error_t) :: parse_error

      call write_input("dft", '"functional": "pbe0"')
      call read_json_config_file(SCRATCH_FILE, config, parse_error)
      call remove_input()

      call check(error,.not. parse_error%has_error(), "input should parse: "//parse_error%get_full_trace())
      if (allocated(error)) return

      call check(error, allocated(config%functional), "functional must survive parsing")
      if (allocated(error)) return

      call config_to_driver(config, driver)
      call check(error, trim(driver%method_config%dft%functional), "pbe0", &
                 "functional must survive the config adapter")
      if (allocated(error)) return

      allocate (method, source=create_method(driver%method_config))
      select type (m => method)
      type is (dft_method_t)
         call check(error, trim(m%options%functional), "pbe0", &
                    "functional must reach the DFT method")
         if (allocated(error)) return
         call check(error, trim(m%options%basis_set), "cc-pvdz", &
                    "basis must reach the DFT method")
         if (allocated(error)) return
         ! The DFT-specific auxiliary field is empty by default, so this only
         ! passes if the shared SCF value is used as the fallback.
         call check(error, trim(m%options%aux_basis_set), "def2-universal-jkfit", &
                    "aux_basis must reach the DFT method")
      class default
         call check(error, .false., "method = dft should build a dft_method_t")
      end select
   end subroutine test_dft_roundtrip

   subroutine write_mcscf_input(method, mcscf_keywords)
      !! A deck asking for a complete active space
      character(len=*), intent(in) :: method
      character(len=*), intent(in) :: mcscf_keywords  !! Body of keywords.mcscf
      integer :: unit

      open (newunit=unit, file=SCRATCH_FILE, status="replace", action="write")
      write (unit, "(A)") "{"
      write (unit, "(A)") '  "schema": {"name": "roundtrip", "version": "1.0"},'
      write (unit, "(A)") '  "model": {"method": "'//method//'", "basis": "cc-pvdz"},'
      write (unit, "(A)") '  "driver": "Energy",'
      write (unit, "(A)") '  "keywords": {"mcscf": {'//mcscf_keywords//'}},'
      write (unit, "(A)") '  "molecules": [{'
      write (unit, "(A)") '    "symbols": ["He"], "geometry": [0.0, 0.0, 0.0],'
      write (unit, "(A)") '    "molecular_charge": 0, "molecular_multiplicity": 1'
      write (unit, "(A)") "  }]"
      write (unit, "(A)") "}"
      close (unit)
   end subroutine write_mcscf_input

   subroutine test_ormas_roundtrip(error)
      !! The subspace partition survives all four hops to `mcscf_method_t`
      !!
      !! Four, not three: parser to `mqc_config_t`, adapter to
      !! `method_config_t`, factory to the method's options, and the method to
      !! the backend settings. Every one is a hand-written copy of a field, and
      !! a partition dropped at any of them does not fail -- it runs a complete
      !! active space and reports a lower energy than the deck asked for, which
      !! is the kind of wrong that looks like a working calculation.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(driver_config_t) :: driver
      class(qc_method_t), allocatable :: method
      type(error_t) :: parse_error
      integer :: k

      call write_mcscf_input("casci", '"n_active_electrons": 6, '// &
                             '"n_active_orbitals": 6, '// &
                             '"ormas": {"subspaces": [1, 4], '// &
                             '"min_electrons": [4, 0], "max_electrons": [6, 2]}')
      call read_json_config_file(SCRATCH_FILE, config, parse_error)
      call remove_input()
      call check(error,.not. parse_error%has_error(), "an ORMAS deck should parse")
      if (allocated(error)) return

      ! Hop 1: parser -> mqc_config_t
      call check(error, allocated(config%mcscf_ormas_subspaces), &
                 "the partition must survive parsing")
      if (allocated(error)) return
      call check(error, all(config%mcscf_ormas_subspaces == [1, 4]), &
                 "and arrive intact")
      if (allocated(error)) return

      ! Hop 2: mqc_config_t -> method_config_t
      call config_to_driver(config, driver)
      call check(error, allocated(driver%method_config%mcscf%ormas_subspaces), &
                 "the partition must survive the config adapter")
      if (allocated(error)) return
      call check(error, all(driver%method_config%mcscf%ormas_max_electrons == [6, 2]), &
                 "with its windows")
      if (allocated(error)) return

      ! Hop 3: method_config_t -> the method's options
      allocate (method, source=create_method(driver%method_config))
      select type (m => method)
      type is (mcscf_method_t)
         call check(error, allocated(m%options%ormas_subspaces), &
                    "the partition must reach the MCSCF method")
         if (allocated(error)) return
         call check(error, all(m%options%ormas_subspaces == [1, 4]), &
                    "where each subspace starts")
         if (allocated(error)) return
         call check(error, all(m%options%ormas_min_electrons == [4, 0]), "the minima")
         if (allocated(error)) return
         call check(error, all(m%options%ormas_max_electrons == [6, 2]), "the maxima")
      class default
         call check(error, .false., "an ORMAS deck should build an mcscf_method_t")
      end select
      deallocate (method)

      ! No partition leaves every hop unallocated, which is what a complete
      ! active space looks like all the way down.
      call write_mcscf_input("casci", '"n_active_electrons": 6, '// &
                             '"n_active_orbitals": 6')
      call read_json_config_file(SCRATCH_FILE, config, parse_error)
      call remove_input()
      call config_to_driver(config, driver)
      call check(error,.not. allocated(driver%method_config%mcscf%ormas_subspaces), &
                 "no ormas block should leave the partition unset")
      if (allocated(error)) return
      call check(error, driver%method_config%mcscf%ormas_lone_pair_holes, -1, &
                 "nor ask for the lone pairs")
      if (allocated(error)) return
      call check(error,.not. allocated(driver%method_config%mcscf%ormas_lone_pairs), &
                 "nor count them")
      if (allocated(error)) return
      call check(error,.not. driver%method_config%mcscf%ormas_atomic_partition, &
                 "nor hold them to their atoms")
      if (allocated(error)) return
      call check(error, driver%method_config%mcscf%ormas_coupled_steps, &
                 "and steps are coupled unless a deck says otherwise")
      if (allocated(error)) return

      ! A guess the deck names, told from the default it may spell out.
      do k = 1, 3
         select case (k)
         case (1)
            call write_mcscf_input("casscf", '"full_valence": true')
         case (2)
            call write_mcscf_input("casscf", '"full_valence": true}, "scf": {"guess": "auto"')
         case (3)
            call write_mcscf_input("casscf", '"full_valence": true}, "guess": {"type": "sad"')
         end select
         call read_json_config_file(SCRATCH_FILE, config, parse_error)
         call remove_input()
         call check(error,.not. parse_error%has_error(), parse_error%get_message())
         if (allocated(error)) return
         call config_to_driver(config, driver)
         allocate (method, source=create_method(driver%method_config))
         select type (m => method)
         type is (mcscf_method_t)
            call check(error, m%options%guess_set .eqv. k > 1, &
                       "whether a guess was named must reach the MCSCF method")
            if (allocated(error)) return
            call check(error, trim(m%options%guess) == merge("sad ", "auto", k == 3), &
                       "the guess must reach the MCSCF method")
         class default
            call check(error, .false., "a CASSCF deck should build an mcscf_method_t")
         end select
         if (allocated(error)) return
         deallocate (method)
      end do

      ! The file the orbitals are kept in, over the same hops.
      call write_mcscf_input("casscf", '"n_active_electrons": 6, '// &
                             '"n_active_orbitals": 6, "checkpoint": "kept.orb"')
      call read_json_config_file(SCRATCH_FILE, config, parse_error)
      call remove_input()
      call config_to_driver(config, driver)
      allocate (method, source=create_method(driver%method_config))
      select type (m => method)
      type is (mcscf_method_t)
         call check(error, m%options%orbital_checkpoint, "kept.orb", &
                    "the checkpoint must reach the MCSCF method")
      class default
         call check(error, .false., "a CASSCF deck should build an mcscf_method_t")
      end select
      if (allocated(error)) return
      deallocate (method)

      ! The partition made from the lone pairs, over the same hops.
      call write_mcscf_input("casscf", '"full_valence": true, "freeze_core": true, '// &
                             '"ormas": {"lone_pair_holes": 2, "lone_pairs": [2, 0, 1], '// &
                             '"lone_pair_partition": "atomic", "coupled_steps": false}')
      call read_json_config_file(SCRATCH_FILE, config, parse_error)
      call remove_input()
      call config_to_driver(config, driver)
      allocate (method, source=create_method(driver%method_config))
      select type (m => method)
      type is (mcscf_method_t)
         call check(error, m%options%ormas_lone_pair_holes, 2, &
                    "lone_pair_holes must reach the MCSCF method")
         if (allocated(error)) return
         call check(error, m%options%ormas_atomic_partition, &
                    "lone_pair_partition must reach the MCSCF method")
         if (allocated(error)) return
         call check(error,.not. m%options%ormas_coupled_steps, &
                    "coupled_steps must reach the MCSCF method")
         if (allocated(error)) return
         call check(error, allocated(m%options%ormas_lone_pairs), &
                    "lone_pairs must reach the MCSCF method")
         if (allocated(error)) return
         call check(error, all(m%options%ormas_lone_pairs == [2, 0, 1]), &
                    "the lone pairs of each atom")
      class default
         call check(error, .false., "an ORMAS deck should build an mcscf_method_t")
      end select
      deallocate (method)
   end subroutine test_ormas_roundtrip

   subroutine test_mcscf_roundtrip(error)
      !! The active space survives all three hops to `mcscf_method_t`
      !!
      !! Worth a case of its own because the active space is the one setting a
      !! CASSCF cannot be run without and cannot be defaulted: a dropped copy
      !! anywhere on the way does not produce a slightly different energy, it
      !! produces a refusal that reads as though the deck were wrong.
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(driver_config_t) :: driver
      class(qc_method_t), allocatable :: method
      type(error_t) :: parse_error

      call write_mcscf_input("casscf", '"n_active_electrons": 6, '// &
                             '"n_active_orbitals": 6, "n_inactive_orbitals": 4, '// &
                             '"max_macro_iter": 120, "orbital_convergence": 1.0e-7')
      call read_json_config_file(SCRATCH_FILE, config, parse_error)
      call remove_input()
      call check(error,.not. parse_error%has_error(), "a CASSCF deck should parse")
      if (allocated(error)) return

      ! Hop 1: parser -> mqc_config_t
      call check(error, config%mcscf_n_active_electrons, 6, &
                 "n_active_electrons must survive parsing")
      if (allocated(error)) return

      ! Hop 2: mqc_config_t -> method_config_t
      call config_to_driver(config, driver)
      call check(error, driver%method_config%mcscf%n_active_electrons, 6, &
                 "n_active_electrons must survive the config adapter")
      if (allocated(error)) return
      call check(error, driver%method_config%mcscf%n_active_orbitals, 6, &
                 "n_active_orbitals must survive the config adapter")
      if (allocated(error)) return
      call check(error, driver%method_config%mcscf%n_inactive_orbitals, 4, &
                 "n_inactive_orbitals must survive the config adapter")
      if (allocated(error)) return

      ! Hop 3: method_config_t -> concrete method options
      allocate (method, source=create_method(driver%method_config))
      select type (m => method)
      type is (mcscf_method_t)
         call check(error, m%options%n_active_electrons, 6, &
                    "n_active_electrons must reach the MCSCF method")
         if (allocated(error)) return
         call check(error, m%options%n_active_orbitals, 6, &
                    "n_active_orbitals must reach the MCSCF method")
         if (allocated(error)) return
         call check(error, m%options%n_inactive_orbitals, 4, &
                    "n_inactive_orbitals must reach the MCSCF method")
         if (allocated(error)) return
         call check(error, m%options%max_macro_iter, 120, &
                    "max_macro_iter must reach the MCSCF method")
         if (allocated(error)) return
         call check(error, close_enough(m%options%orbital_tol, 1.0e-7_dp), &
                    "orbital_convergence must reach the MCSCF method")
         if (allocated(error)) return
         call check(error, m%options%orbital_tol_set, &
                    "that the deck named orbital_convergence must reach the MCSCF method")
         if (allocated(error)) return
         call check(error, trim(m%options%basis_set), "cc-pvdz", &
                    "basis must reach the MCSCF method")
         if (allocated(error)) return
         call check(error, m%options%optimize_orbitals, .true., &
                    "casscf must reach the method as orbital optimisation on")
      class default
         call check(error, .false., "method = casscf should build an mcscf_method_t")
      end select
      deallocate (method)

      ! And the other spelling, which is the same method type and must arrive
      ! with the boolean flipped -- the only thing that distinguishes them.
      call write_mcscf_input("casci", '"n_active_electrons": 4, '// &
                             '"n_active_orbitals": 4')
      call read_json_config_file(SCRATCH_FILE, config, parse_error)
      call remove_input()
      call check(error,.not. parse_error%has_error(), "a CASCI deck should parse")
      if (allocated(error)) return

      call config_to_driver(config, driver)
      allocate (method, source=create_method(driver%method_config))
      select type (m => method)
      type is (mcscf_method_t)
         call check(error, m%options%optimize_orbitals, .false., &
                    "casci must reach the method as orbital optimisation off")
      class default
         call check(error, .false., "method = casci should build an mcscf_method_t")
      end select
   end subroutine test_mcscf_roundtrip

   pure function close_enough(a, b) result(same)
      !! Equal to within what a decimal literal survives a JSON round trip at
      real(dp), intent(in) :: a, b
      logical :: same
      same = abs(a - b) <= 1.0e-14_dp + 1.0e-9_dp*abs(b)
   end function close_enough

end module test_mqc_config_roundtrip

program tester_mqc_config_roundtrip
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_config_roundtrip, only: collect_mqc_config_roundtrip_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0

   testsuites = [ &
                new_testsuite("mqc_config_roundtrip", collect_mqc_config_roundtrip_tests) &
                ]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if
end program tester_mqc_config_roundtrip
