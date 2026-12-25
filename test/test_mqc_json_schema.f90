module test_mqc_json_schema
   !! Tests that a malformed deck is rejected, and says why.
   !!
   !! The failure this guards against is silent. Before the validator, a key
   !! the reader did not recognise looked exactly like a key nobody wrote, so
   !! `"max_iter"` for `"maxiter"` ran the default iteration count and reported
   !! nothing. Every rejection below is a case that used to be accepted and
   !! quietly ignored.
   !!
   !! Each test checks the message as well as the rejection. An error that does
   !! not name the offending key leaves the user to bisect their own input,
   !! which for a fragmented deck of several hundred lines is most of the work.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use mqc_json_config_reader, only: read_json_config_file
   use mqc_config_types, only: mqc_config_t
   use mqc_error, only: error_t
   implicit none
   private
   public :: collect_mqc_json_schema_tests
   public :: remove_deck  !! Tidy the scratch file away

   character(len=*), parameter :: DECK = "test_json_schema_scratch.json"

contains

   subroutine collect_mqc_json_schema_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("valid_deck_is_accepted", test_valid), &
                  new_unittest("unknown_root_key", test_unknown_root_key), &
                  new_unittest("misspelled_nested_key", test_misspelled_nested_key), &
                  new_unittest("unknown_molecule_key", test_unknown_molecule_key), &
                  new_unittest("unknown_cutoff_key", test_unknown_cutoff_key), &
                  new_unittest("missing_required_root_key", test_missing_required), &
                  new_unittest("missing_required_nested_key", test_missing_nested_required), &
                  new_unittest("fragment_charges_must_sum", test_charge_sum), &
                  new_unittest("parallel_lists_must_match", test_list_lengths), &
                  new_unittest("geometry_given_two_ways", test_geometry_both), &
                  new_unittest("geometry_given_no_way", test_geometry_neither), &
                  new_unittest("empty_molecules_array", test_empty_molecules), &
                  new_unittest("ecp_is_an_allowed_model_key", test_ecp_allowed), &
                  new_unittest("ecp_refused_for_xtb", test_ecp_xtb), &
                  new_unittest("ecp_refused_for_mcscf", test_ecp_mcscf), &
                  new_unittest("ecp_refused_for_sapt", test_ecp_sapt), &
                  new_unittest("ecp_refused_for_efp", test_ecp_efp), &
                  new_unittest("ecp_refused_for_makefp", test_ecp_makefp), &
                  new_unittest("ecp_refused_for_fmo_and_efmo", test_ecp_fmo), &
                  new_unittest("ecp_allowed_for_a_many_body_expansion", test_ecp_mbe), &
                  new_unittest("empty_ecp_is_not_a_request", test_ecp_empty), &
                  new_unittest("retired_fragmentation_keys_are_refused", test_retired_frag_keys), &
                  new_unittest("unrestricted moved to model", test_unrestricted_moved), &
                  new_unittest("unknown_excited_states_key", test_unknown_excited_key) &
                  ]
   end subroutine collect_mqc_json_schema_tests

   ! ---- the cases ----------------------------------------------------------

   subroutine test_retired_frag_keys(error)
      !! `expansion` and `allow_overlapping_fragments` are gone, and say so
      !!
      !! They named the same choice as `method`, so the resolver had to
      !! reconcile three inputs into one decision -- and got it wrong for an
      !! explicit `{"method": "gmbe", "allow_overlapping_fragments": false}`,
      !! silently flipping the flag back to true. Deleting them removes the
      !! class rather than fixing the instance.
      !!
      !! What matters for a deck already written against them is that the
      !! validator refuses an unknown key BY NAME, so such a deck stops at
      !! parse time with the key quoted rather than quietly running a different
      !! expansion. That is the whole reason this is worth a test.
      type(error_type), allocatable, intent(out) :: error

      call write_minimal('"keywords": {"fragmentation": {"method": "mbe", '// &
                         '"level": 2, "expansion": "fmo"}},')
      call expect_rejected(error, "expansion", "the retired expansion key")
      if (allocated(error)) return

      call write_minimal('"keywords": {"fragmentation": {"method": "gmbe", '// &
                         '"level": 2, "allow_overlapping_fragments": false}},')
      call expect_rejected(error, "allow_overlapping_fragments", &
                           "the retired allow_overlapping_fragments key")
   end subroutine test_retired_frag_keys

   subroutine test_valid(error)
      !! Everything the schema allows, together, must still be accepted
      type(error_type), allocatable, intent(out) :: error

      call write_deck([character(len=200) :: &
                       '"schema": {"name": "t", "version": "1.0", "index_base": 0, "units": "angstrom"},', &
                       '"model": {"method": "XTB-GFN2", "basis": "sto-3g", "aux_basis": "x",', &
                       '          "functional": "pbe", "unrestricted": false},', &
                       '"driver": "Energy",', &
                       '"title": "anything",', &
                       '"system": {"logger": {"level": "info"}, "skip_json_output": false,', &
                       '           "fragment_breakdown": "csv"},', &
                       '"keywords": {', &
                       '  "scf": {"maxiter": 40, "tolerance": 1e-8, "guess": "gwh",', &
                       '          "allow_crap_scf": false},', &
                       '  "hessian": {"displacement": 0.005, "temperature": 300.0, "pressure": 1.0},', &
                       '  "aimd": {"dt": 0.5, "nsteps": 10, "initial_temperature": 300.0,', &
                       '           "output_frequency": 1},', &
                       '  "xtb": {"solvent": "water", "solvation_model": "cpcm", "dielectric": 80.0,', &
                       '          "cpcm_nang": 230, "cpcm_rscale": 1.2, "use_cds": true, "use_shift": true},', &
                       '  "fragmentation": {"method": "MBE", "level": 3, "embedding": "none",', &
                       '                    "max_intersection_level": 2, "cutoff_method": "distance",', &
                       '                    "distance_metric": "min", "global_groups": 2,', &
                       '                    "cutoffs": {"dimer": 6.0, "3": 4.0}}},', &
                       '"molecules": [{"symbols": ["H", "H", "H", "H"],', &
                       '  "geometry": [0,0,0, 0.7,0,0, 2,0,0, 2.7,0,0],', &
                       '  "molecular_charge": 1, "molecular_multiplicity": 2,', &
                       '  "fragments": [[0, 1], [2, 3]], "fragment_charges": [1, 0],', &
                       '  "fragment_multiplicities": [2, 1],', &
                       '  "connectivity": [[0, 1, 1]]}]'])
      call expect_accepted(error, "a deck using every allowed key")
   end subroutine test_valid

   subroutine test_unknown_root_key(error)
      type(error_type), allocatable, intent(out) :: error

      call write_minimal('"extras": {},')
      call expect_rejected(error, "extras", "an unknown top-level key")
   end subroutine test_unknown_root_key

   subroutine test_unknown_excited_key(error)
      !! `keywords.excited_states` is allow-listed, and so are its seven keys
      !!
      !! Both halves matter. A block missing from `keywords_keys` refuses every
      !! deck that names it; a block present but with no key set of its own
      !! would accept any spelling inside it, and a misspelled `n_states` would
      !! then run a ground state while the deck believed it had asked for ten
      !! roots.
      type(error_type), allocatable, intent(out) :: error

      call write_minimal('"keywords": {"excited_states": {"n_states": 5}},')
      call expect_accepted(error, "a well-formed excited_states block")
      if (allocated(error)) return

      call write_minimal('"keywords": {"excited_states": {"nstates": 5}},')
      call expect_rejected(error, "nstates", "a misspelled excited_states key")
   end subroutine test_unknown_excited_key

   subroutine test_misspelled_nested_key(error)
      !! The case that motivated the validator
      type(error_type), allocatable, intent(out) :: error

      call write_minimal('"keywords": {"scf": {"max_iter": 40}},')
      call expect_rejected(error, "max_iter", "a misspelled scf key")
   end subroutine test_misspelled_nested_key

   subroutine test_unknown_molecule_key(error)
      type(error_type), allocatable, intent(out) :: error

      call write_deck([character(len=200) :: &
                       '"schema": {"name": "t", "version": "1.0"},', &
                       '"model": {"method": "XTB-GFN2"},', &
                       '"driver": "Energy",', &
                       '"molecules": [{"symbols": ["H", "H"], "geometry": [0,0,0, 0.7,0,0],', &
                       '  "molecular_charge": 0, "molecular_multiplicity": 1, "charge": 0}]'])
      call expect_rejected(error, "charge", "an unknown key on a molecule")
   end subroutine test_unknown_molecule_key

   subroutine test_unknown_cutoff_key(error)
      !! Cutoff keys are n-mer names or level numbers, nothing else
      type(error_type), allocatable, intent(out) :: error

      call write_minimal('"keywords": {"fragmentation": {"method": "MBE", '// &
                         '"cutoffs": {"quadmer": 5.0}}},')
      call expect_rejected(error, "quadmer", "an invented n-mer name")
   end subroutine test_unknown_cutoff_key

   subroutine test_missing_required(error)
      type(error_type), allocatable, intent(out) :: error

      call write_deck([character(len=200) :: &
                       '"schema": {"name": "t", "version": "1.0"},', &
                       '"driver": "Energy",', &
                       '"molecules": [{"symbols": ["H"], "geometry": [0,0,0],', &
                       '  "molecular_charge": 0, "molecular_multiplicity": 1}]'])
      call expect_rejected(error, "model", "a deck with no model block")
   end subroutine test_missing_required

   subroutine test_missing_nested_required(error)
      type(error_type), allocatable, intent(out) :: error

      call write_minimal('"keywords": {"fragmentation": {"level": 2}},')
      call expect_rejected(error, "method", "fragmentation without a method")
   end subroutine test_missing_nested_required

   subroutine test_charge_sum(error)
      !! The check that catches a plausible wrong answer rather than a crash
      type(error_type), allocatable, intent(out) :: error

      call write_deck([character(len=200) :: &
                       '"schema": {"name": "t", "version": "1.0"},', &
                       '"model": {"method": "XTB-GFN2"},', &
                       '"driver": "Energy",', &
                       '"molecules": [{"symbols": ["H", "H", "H", "H"],', &
                       '  "geometry": [0,0,0, 0.7,0,0, 2,0,0, 2.7,0,0],', &
                       '  "molecular_charge": 0, "molecular_multiplicity": 1,', &
                       '  "fragments": [[0, 1], [2, 3]], "fragment_charges": [1, 0]}]'])
      call expect_rejected(error, "sum", "fragment charges that do not add up")
   end subroutine test_charge_sum

   subroutine test_list_lengths(error)
      type(error_type), allocatable, intent(out) :: error

      call write_deck([character(len=200) :: &
                       '"schema": {"name": "t", "version": "1.0"},', &
                       '"model": {"method": "XTB-GFN2"},', &
                       '"driver": "Energy",', &
                       '"molecules": [{"symbols": ["H", "H", "H", "H"],', &
                       '  "geometry": [0,0,0, 0.7,0,0, 2,0,0, 2.7,0,0],', &
                       '  "molecular_charge": 0, "molecular_multiplicity": 1,', &
                       '  "fragments": [[0, 1], [2, 3]], "fragment_multiplicities": [1]}]'])
      call expect_rejected(error, "fragment_multiplicities", &
                           "a multiplicity list shorter than the fragment list")
   end subroutine test_list_lengths

   subroutine test_geometry_both(error)
      type(error_type), allocatable, intent(out) :: error

      call write_deck([character(len=200) :: &
                       '"schema": {"name": "t", "version": "1.0"},', &
                       '"model": {"method": "XTB-GFN2"},', &
                       '"driver": "Energy",', &
                       '"molecules": [{"xyz": "somewhere.xyz", "symbols": ["H"], "geometry": [0,0,0],', &
                       '  "molecular_charge": 0, "molecular_multiplicity": 1}]'])
      call expect_rejected(error, "not both", "a molecule giving xyz and symbols")
   end subroutine test_geometry_both

   subroutine test_geometry_neither(error)
      type(error_type), allocatable, intent(out) :: error

      call write_deck([character(len=200) :: &
                       '"schema": {"name": "t", "version": "1.0"},', &
                       '"model": {"method": "XTB-GFN2"},', &
                       '"driver": "Energy",', &
                       '"molecules": [{"molecular_charge": 0, "molecular_multiplicity": 1}]'])
      call expect_rejected(error, "either", "a molecule with no geometry at all")
   end subroutine test_geometry_neither

   subroutine test_empty_molecules(error)
      type(error_type), allocatable, intent(out) :: error

      call write_deck([character(len=200) :: &
                       '"schema": {"name": "t", "version": "1.0"},', &
                       '"model": {"method": "XTB-GFN2"},', &
                       '"driver": "Energy",', &
                       '"molecules": []'])
      call expect_rejected(error, "molecules", "an empty molecules array")
   end subroutine test_empty_molecules

   ! ---- scaffolding ---------------------------------------------------------

   subroutine write_deck(body)
      !! Write a deck from its body lines, which supply their own commas
      character(len=*), intent(in) :: body(:)
      integer :: unit, i

      open (newunit=unit, file=DECK, status="replace", action="write")
      write (unit, "(A)") "{"
      do i = 1, size(body)
         write (unit, "(A)") "  "//trim(body(i))
      end do
      write (unit, "(A)") "}"
      close (unit)
   end subroutine write_deck

   subroutine write_minimal(extra)
      !! A deck that would be valid but for `extra`, which is inserted verbatim
      character(len=*), intent(in) :: extra

      call write_deck([character(len=200) :: &
                       '"schema": {"name": "t", "version": "1.0"},', &
                       '"model": {"method": "XTB-GFN2"},', &
                       '"driver": "Energy",', &
                       extra, &
                       '"molecules": [{"symbols": ["H", "H"], "geometry": [0,0,0, 0.7,0,0],', &
                       '  "molecular_charge": 0, "molecular_multiplicity": 1}]'])
   end subroutine write_minimal

   subroutine expect_accepted(error, what)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: what

      type(mqc_config_t) :: config
      type(error_t) :: read_error

      call read_json_config_file(DECK, config, read_error)
      call check(error,.not. read_error%has_error(), &
                 what//" should be accepted, but: "//read_error%get_message())
   end subroutine expect_accepted

   ! ---- effective core potentials ------------------------------------------
   !
   ! `model.ecp` reaches the Hartree-Fock and DFT builders and nothing else, so
   ! a deck naming one for a method that does not carry it would run
   ! all-electron and report a number with nothing to say half the request was
   ! dropped. Wrong by hundreds of Hartree, converged, and silent -- which is
   ! the failure the whole ECP path exists to prevent, so it must not be the one
   ! the deck layer has. Each case below is a refusal rather than an omission.

   subroutine test_ecp_allowed(error)
      !! The key itself validates: the allow-list rejects what it does not know,
      !! so `ecp` being absent from it would refuse every ECP deck ever written.
      type(error_type), allocatable, intent(out) :: error

      call write_deck([character(len=200) :: &
                       '"schema": {"name": "t", "version": "1.0"},', &
                       '"model": {"method": "hf", "basis": "def2-svp", "ecp": "def2-ecp"},', &
                       '"driver": "Energy",', &
                       '"molecules": [{"symbols": ["I", "H"], "geometry": [0,0,0, 0,0,1.609],', &
                       '  "molecular_charge": 0, "molecular_multiplicity": 1}]'])
      call expect_accepted(error, "an ECP named on a Hartree-Fock deck")
   end subroutine test_ecp_allowed

   subroutine test_ecp_xtb(error)
      !! A semiempirical method has its own parameterised core and no
      !! all-electron basis for a potential to replace, so naming one means the
      !! deck is confused rather than merely redundant.
      type(error_type), allocatable, intent(out) :: error

      call write_deck([character(len=200) :: &
                       '"schema": {"name": "t", "version": "1.0"},', &
                       '"model": {"method": "GFN2", "ecp": "def2-ecp"},', &
                       '"driver": "Energy",', &
                       '"molecules": [{"symbols": ["H", "H"], "geometry": [0,0,0, 0.7,0,0],', &
                       '  "molecular_charge": 0, "molecular_multiplicity": 1}]'])
      call expect_rejected(error, "semiempirical", "an ECP on an xTB deck")
   end subroutine test_ecp_xtb

   subroutine test_ecp_mcscf(error)
      !! The MCSCF path does not carry a potential yet. Refused rather than
      !! ignored, which is the difference between an error and a wrong answer,
      !! and under each name of the method: "mcscf" once got through.
      type(error_type), allocatable, intent(out) :: error

      character(len=6), parameter :: METHODS(3) = [character(len=6) :: "mcscf", "casscf", "casci"]
      integer :: k

      do k = 1, size(METHODS)
         call write_deck([character(len=200) :: &
                          '"schema": {"name": "t", "version": "1.0"},', &
                          '"model": {"method": "'//trim(METHODS(k))// &
                          '", "basis": "def2-svp", "ecp": "def2-ecp"},', &
                          '"driver": "Energy",', &
                          '"molecules": [{"symbols": ["I", "H"], "geometry": [0,0,0, 0,0,1.609],', &
                          '  "molecular_charge": 0, "molecular_multiplicity": 1}]'])
         call expect_rejected(error, "MCSCF", "an ECP on a "//trim(METHODS(k))//" deck")
         if (allocated(error)) return
      end do
   end subroutine test_ecp_mcscf

   subroutine test_ecp_sapt(error)
      !! SAPT builds its two monomers itself and never hands them a potential.
      type(error_type), allocatable, intent(out) :: error

      call write_deck([character(len=200) :: &
                       '"schema": {"name": "t", "version": "1.0"},', &
                       '"model": {"method": "sapt0", "basis": "def2-svp", "ecp": "def2-ecp"},', &
                       '"driver": "Energy",', &
                       '"molecules": [{"symbols": ["I", "H"], "geometry": [0,0,0, 0,0,1.609],', &
                       '  "molecular_charge": 0, "molecular_multiplicity": 1}]'])
      call expect_rejected(error, "SAPT", "an ECP on a SAPT deck")
   end subroutine test_ecp_sapt

   subroutine test_ecp_efp(error)
      !! An EFP run has no electrons of its own for a potential to act on.
      type(error_type), allocatable, intent(out) :: error

      call write_deck([character(len=200) :: &
                       '"schema": {"name": "t", "version": "1.0"},', &
                       '"model": {"method": "efp", "ecp": "def2-ecp"},', &
                       '"driver": "Energy",', &
                       '"molecules": [{"symbols": ["I", "H"], "geometry": [0,0,0, 0,0,1.609],', &
                       '  "molecular_charge": 0, "molecular_multiplicity": 1}]'])
      call expect_rejected(error, "EFP", "an ECP on an EFP deck")
   end subroutine test_ecp_efp

   subroutine test_ecp_makefp(error)
      !! The driver, not the method, is what selects this path: the method is
      !! Hartree-Fock, which on any other driver carries the potential.
      type(error_type), allocatable, intent(out) :: error

      call write_deck([character(len=200) :: &
                       '"schema": {"name": "t", "version": "1.0"},', &
                       '"model": {"method": "hf", "basis": "def2-svp", "ecp": "def2-ecp"},', &
                       '"driver": "MakeFP",', &
                       '"molecules": [{"symbols": ["I", "H"], "geometry": [0,0,0, 0,0,1.609],', &
                       '  "molecular_charge": 0, "molecular_multiplicity": 1}]'])
      call expect_rejected(error, "MakeFP", "an ECP on a MakeFP deck")
   end subroutine test_ecp_makefp

   subroutine test_ecp_fmo(error)
      !! FMO and EFMO build their fragments' molecules themselves. Selected by
      !! the fragmentation method, under a method that otherwise carries it.
      type(error_type), allocatable, intent(out) :: error

      call write_deck([character(len=200) :: &
                       '"schema": {"name": "t", "version": "1.0"},', &
                       '"model": {"method": "hf", "basis": "def2-svp", "ecp": "def2-ecp"},', &
                       '"driver": "Energy",', &
                       '"molecules": [{"symbols": ["I", "H"], "geometry": [0,0,0, 0,0,1.609],', &
                       '  "molecular_charge": 0, "molecular_multiplicity": 1}],', &
                       '"keywords": {"fragmentation": {"method": "fmo", "level": 2}}'])
      call expect_rejected(error, "fmo", "an ECP on an FMO deck")
      if (allocated(error)) return

      call write_deck([character(len=200) :: &
                       '"schema": {"name": "t", "version": "1.0"},', &
                       '"model": {"method": "hf", "basis": "def2-svp", "ecp": "def2-ecp"},', &
                       '"driver": "Energy",', &
                       '"molecules": [{"symbols": ["I", "H"], "geometry": [0,0,0, 0,0,1.609],', &
                       '  "molecular_charge": 0, "molecular_multiplicity": 1}],', &
                       '"keywords": {"fragmentation": {"method": "EFMO", "level": 2}}'])
      call expect_rejected(error, "EFMO", "an ECP on an EFMO deck")
   end subroutine test_ecp_fmo

   subroutine test_ecp_mbe(error)
      !! A many-body expansion runs each fragment through the ordinary builder,
      !! which carries the potential, so it must not be caught by the refusal
      !! its two neighbours get.
      type(error_type), allocatable, intent(out) :: error

      call write_deck([character(len=200) :: &
                       '"schema": {"name": "t", "version": "1.0"},', &
                       '"model": {"method": "hf", "basis": "def2-svp", "ecp": "def2-ecp"},', &
                       '"driver": "Energy",', &
                       '"molecules": [{"symbols": ["I", "H"], "geometry": [0,0,0, 0,0,1.609],', &
                       '  "molecular_charge": 0, "molecular_multiplicity": 1}],', &
                       '"keywords": {"fragmentation": {"method": "MBE", "level": 2}}'])
      call expect_accepted(error, "an ECP on a many-body expansion")
   end subroutine test_ecp_mbe

   subroutine test_ecp_empty(error)
      !! An empty string is not a request for a potential, so it must not
      !! refuse a method that has no ECP support. The check reads the value and
      !! not merely the key's presence.
      type(error_type), allocatable, intent(out) :: error

      call write_deck([character(len=200) :: &
                       '"schema": {"name": "t", "version": "1.0"},', &
                       '"model": {"method": "GFN2", "ecp": ""},', &
                       '"driver": "Energy",', &
                       '"molecules": [{"symbols": ["H", "H"], "geometry": [0,0,0, 0.7,0,0],', &
                       '  "molecular_charge": 0, "molecular_multiplicity": 1}]'])
      call expect_accepted(error, "an empty ecp on an xTB deck")
   end subroutine test_ecp_empty

   subroutine test_unrestricted_moved(error)
      !! `unrestricted` lives under `model`, and the old spelling says so
      !!
      !! It sat in `keywords.scf` until it was moved: that block is how an SCF
      !! reaches its answer and none of it changes the answer, where this
      !! selects a larger variational space and so a different wavefunction.
      !!
      !! The refusal is tested for its *message*, not merely for failing. The
      !! generic unknown-key error lists what is allowed in the block the key
      !! was found in, which for a relocated key is the one list that cannot
      !! contain it -- so it reads as "no such setting" when the setting exists
      !! one block away, and the reader is left to guess that it moved rather
      !! than that it was dropped.
      type(error_type), allocatable, intent(out) :: error

      call write_deck([character(len=200) :: &
                       '"schema": {"name": "t", "version": "1.0"},', &
                       '"model": {"method": "hf", "basis": "sto-3g"},', &
                       '"driver": "Energy",', &
                       '"keywords": {"scf": {"unrestricted": true}},', &
                       '"molecules": [{"symbols": ["H", "H"], "geometry": [0,0,0, 0.7,0,0],', &
                       '  "molecular_charge": 0, "molecular_multiplicity": 1}]'])
      call expect_rejected(error, "model.unrestricted", &
                           "the old keywords.scf spelling")
      if (allocated(error)) return

      call write_deck([character(len=200) :: &
                       '"schema": {"name": "t", "version": "1.0"},', &
                       '"model": {"method": "hf", "basis": "sto-3g", "unrestricted": true},', &
                       '"driver": "Energy",', &
                       '"molecules": [{"symbols": ["H", "H"], "geometry": [0,0,0, 0.7,0,0],', &
                       '  "molecular_charge": 0, "molecular_multiplicity": 1}]'])
      call expect_accepted(error, "unrestricted under model")
   end subroutine test_unrestricted_moved

   subroutine expect_rejected(error, needle, what)
      !! Rejected, and the message names the thing that was wrong
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: needle  !! Text the message must contain
      character(len=*), intent(in) :: what

      type(mqc_config_t) :: config
      type(error_t) :: read_error
      character(len=:), allocatable :: message

      call read_json_config_file(DECK, config, read_error)
      call check(error, read_error%has_error(), what//" should be rejected")
      if (allocated(error)) return

      message = read_error%get_message()
      call check(error, index(message, needle) > 0, &
                 what//": the message should mention '"//needle//"' but said: "//message)
   end subroutine expect_rejected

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

end module test_mqc_json_schema

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_json_schema, only: collect_mqc_json_schema_tests, remove_deck
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0

   testsuites = [ &
                new_testsuite("mqc_json_schema", collect_mqc_json_schema_tests) &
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
