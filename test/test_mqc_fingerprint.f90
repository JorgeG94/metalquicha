!! Tests for the calculation fingerprint
module test_mqc_fingerprint
   !! The fingerprint has exactly two ways to be wrong, and they are not
   !! equally bad.
   !!
   !! A **false mismatch** -- two identical calculations hashing differently --
   !! costs a recomputation. Annoying, visible, harmless.
   !!
   !! A **false match** -- two different calculations hashing the same -- is
   !! the whole reason this module exists. It means a restart splices energies
   !! from one calculation into another, finishes early, and reports a total
   !! that no check downstream can question. So the bulk of what follows is one
   !! test per material field, each changing that field alone and demanding the
   !! hash move. A field added to a config and not to `add_method` fails here
   !! rather than in someone's results.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp, int32
   use mqc_error, only: error_t
   use mqc_fingerprint, only: calculation_fingerprint, reference_is_fitted
   use mqc_physical_fragment, only: system_geometry_t, bond_t
   use mqc_method_config, only: method_config_t
   use mqc_config_types, only: mqc_config_t
   use mqc_method_types, only: METHOD_TYPE_GFN2, METHOD_TYPE_DFT, METHOD_TYPE_HF, &
                               METHOD_TYPE_MP2, METHOD_TYPE_MP2_F12, METHOD_TYPE_CCSD_T, &
                               METHOD_TYPE_CCSD_T_F12, METHOD_TYPE_MCSCF, METHOD_TYPE_CCSD, &
                               METHOD_TYPE_CCSD_F12
   use mqc_calc_types, only: CALC_TYPE_ENERGY, CALC_TYPE_GRADIENT, CALC_TYPE_HESSIAN
   use mqc_combinatorics, only: COUNTERPOISE_NONE, COUNTERPOISE_VMFC, COUNTERPOISE_SSFC
   implicit none
   private

   public :: collect_mqc_fingerprint

contains

   subroutine collect_mqc_fingerprint(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("deterministic", test_deterministic), &
                  new_unittest("geometry_moves_it", test_geometry), &
                  new_unittest("negative_zero_does_not", test_negative_zero), &
                  new_unittest("elements_move_it", test_elements), &
                  new_unittest("charge_moves_it", test_charge), &
                  new_unittest("partition_moves_it", test_partition), &
                  new_unittest("bonds_move_it", test_bonds), &
                  new_unittest("method_moves_it", test_method), &
                  new_unittest("basis_moves_it", test_basis), &
                  new_unittest("functional_moves_it", test_functional), &
                  new_unittest("scf_threshold_moves_it", test_threshold), &
                  new_unittest("scf_gradient_threshold_moves_it", test_gradient_threshold), &
                  new_unittest("driver_moves_it", test_driver), &
                  new_unittest("verbosity_does_not", test_verbosity), &
                  new_unittest("angular_form_moves_it", test_cartesian), &
                  new_unittest("root_count_moves_it", test_excited_roots), &
                  new_unittest("an_absent_excited_block_does_not", test_excited_absent), &
                  new_unittest("restricted_open_moves_it", test_restricted_open), &
                  new_unittest("correlation_settings_move_it", test_correlation), &
                  new_unittest("double_hybrid_correlation_moves_it", test_dh_correlation), &
                  new_unittest("correlation_settings_do_not_move_hf", test_correlation_absent), &
                  new_unittest("fitted_reference_moves_it", test_fitted_reference), &
                  new_unittest("a_fitting_backend_moves_it", test_fitting_backend), &
                  new_unittest("the_whole_grid_has_one_hash", test_whole_grid), &
                  new_unittest("local_correlation_settings_move_it", test_local_correlation), &
                  new_unittest("f12_settings_move_it", test_f12), &
                  new_unittest("mcscf_settings_move_it", test_mcscf), &
                  new_unittest("an_old_mcscf_hash_is_not_met", test_mcscf_old), &
                  new_unittest("other_settings_move_it", test_other_settings), &
                  new_unittest("cap_scale_moves_it", test_cap_scale), &
                  new_unittest("hessian_settings_move_it", test_hessian_settings), &
                  new_unittest("a_fixed_calculation_keeps_its_hash", test_golden_hash), &
                  new_unittest("counterpoise_scheme_moves_it", test_counterpoise_scheme), &
                  new_unittest("counterpoise_level_moves_it", test_counterpoise_level), &
                  new_unittest("level_without_counterpoise_does_not", test_level_without_counterpoise), &
                  new_unittest("cell_moves_it", test_cell) &
                  ]
   end subroutine collect_mqc_fingerprint

   ! -- the two halves of the contract ---------------------------------------

   subroutine test_deterministic(error)
      !! The same calculation, built twice, hashes the same
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: a, b
      type(method_config_t) :: ca, cb

      call water_dimer(a)
      call water_dimer(b)
      call gfn2(ca)
      call gfn2(cb)
      call check(error, calculation_fingerprint(a, ca, CALC_TYPE_ENERGY) == &
                 calculation_fingerprint(b, cb, CALC_TYPE_ENERGY), &
                 "identical calculations must fingerprint identically")
   end subroutine test_deterministic

   subroutine test_verbosity(error)
      !! Things that do not change the number must not change the hash
      !!
      !! A checkpoint written by a quiet batch run has to be usable by a noisy
      !! interactive one. If this fails, the fingerprint is unusable rather
      !! than merely strict.
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys
      type(method_config_t) :: quiet, loud

      call water_dimer(sys)
      call gfn2(quiet)
      call gfn2(loud)
      loud%verbose = .true.
      loud%device_rank = 3
      call check(error, calculation_fingerprint(sys, quiet, CALC_TYPE_ENERGY) == &
                 calculation_fingerprint(sys, loud, CALC_TYPE_ENERGY), &
                 "verbosity and GPU binding must not change the fingerprint")
   end subroutine test_verbosity

   subroutine test_negative_zero(error)
      !! An atom at -0.0 is at 0.0
      !!
      !! Same molecule, and the two spellings arrive depending on how the
      !! geometry was built. Without normalising, a checkpoint would be
      !! refused for a difference that does not exist.
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: a, b
      type(method_config_t) :: config

      call water_dimer(a)
      call water_dimer(b)
      b%coordinates(1, 1) = -0.0_dp
      a%coordinates(1, 1) = 0.0_dp
      call gfn2(config)
      call check(error, calculation_fingerprint(a, config, CALC_TYPE_ENERGY) == &
                 calculation_fingerprint(b, config, CALC_TYPE_ENERGY), &
                 "-0.0 and 0.0 are the same position")
   end subroutine test_negative_zero

   ! -- one per material field -----------------------------------------------

   subroutine test_geometry(error)
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: a, b
      type(method_config_t) :: config

      call water_dimer(a)
      call water_dimer(b)
      ! Far below any threshold anyone would notice by eye, and it still has
      ! to move the hash: a resumed run must not splice energies from a
      ! geometry that drifted.
      b%coordinates(1, 1) = b%coordinates(1, 1) + 1.0e-12_dp
      call gfn2(config)
      call differ(error, a, b, config, config, "a 1e-12 Bohr shift")
   end subroutine test_geometry

   subroutine test_elements(error)
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: a, b
      type(method_config_t) :: config

      call water_dimer(a)
      call water_dimer(b)
      b%element_numbers(4) = 9   ! O -> F, same shape, different molecule
      call gfn2(config)
      call differ(error, a, b, config, config, "swapping an element")
   end subroutine test_elements

   subroutine test_charge(error)
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: a, b
      type(method_config_t) :: config

      call water_dimer(a)
      call water_dimer(b)
      b%charge = 1
      call gfn2(config)
      call differ(error, a, b, config, config, "changing the charge")
   end subroutine test_charge

   subroutine test_partition(error)
      !! Same atoms, different grouping
      !!
      !! The one a naive fingerprint misses. Every array has the same shape and
      !! the same contents; only the assignment of atoms to monomers moved --
      !! and with it the meaning of every term index in a stored list.
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: a, b
      type(method_config_t) :: config

      call water_dimer(a)
      call water_dimer(b)
      b%fragment_atoms(1, 1) = 3
      b%fragment_atoms(1, 2) = 0
      call gfn2(config)
      call differ(error, a, b, config, config, "repartitioning the monomers")
   end subroutine test_partition

   subroutine test_bonds(error)
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: a, b
      type(method_config_t) :: config

      call water_dimer(a)
      call water_dimer(b)
      allocate (b%bonds(1))
      b%bonds(1)%atom_i = 0
      b%bonds(1)%atom_j = 3
      b%bonds(1)%order = 1
      b%bonds(1)%is_broken = .false.
      call gfn2(config)
      call differ(error, a, b, config, config, "declaring a bond")
   end subroutine test_bonds

   subroutine test_method(error)
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys
      type(method_config_t) :: a, b

      call water_dimer(sys)
      call gfn2(a)
      call gfn2(b)
      b%method_type = METHOD_TYPE_HF
      call differ(error, sys, sys, a, b, "changing the method")
   end subroutine test_method

   subroutine test_basis(error)
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys
      type(method_config_t) :: a, b

      call water_dimer(sys)
      call dft(a)
      call dft(b)
      b%basis_set = "def2-tzvp"
      call differ(error, sys, sys, a, b, "changing the basis")
   end subroutine test_basis

   subroutine test_cartesian(error)
      !! `model.cartesian` is a different model, not a different spelling
      !!
      !! Above p the Cartesian and spherical forms span different spaces, so
      !! water at cc-pVDZ is 24 functions and -76.420342 one way and 25 and
      !! -76.421536 the other. Nothing else in the deck distinguishes them --
      !! same basis name, same functional, same thresholds -- so without this
      !! in the hash two genuinely different energies share a fingerprint,
      !! which is the shape a caching bug takes.
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys
      type(method_config_t) :: a, b

      call water_dimer(sys)
      call dft(a)
      call dft(b)
      b%scf%cartesian = .true.
      call differ(error, sys, sys, a, b, "forcing a Cartesian basis")
   end subroutine test_cartesian

   subroutine test_functional(error)
      !! The one with no other symptom
      !!
      !! Every dimension, every count, every threshold identical -- only the
      !! functional differs, and the energies are completely different numbers.
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys
      type(method_config_t) :: a, b

      call water_dimer(sys)
      call dft(a)
      call dft(b)
      b%dft%functional = "pbe0"
      call differ(error, sys, sys, a, b, "changing the functional")
   end subroutine test_functional

   subroutine test_threshold(error)
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys
      type(method_config_t) :: a, b

      call water_dimer(sys)
      call dft(a)
      call dft(b)
      b%scf%energy_convergence = 1.0e-6_dp
      call differ(error, sys, sys, a, b, "loosening the SCF threshold")
   end subroutine test_threshold

   subroutine test_gradient_threshold(error)
      !! `keywords.scf.gradient_tolerance` is half of the convergence test
      !!
      !! Both backends stop on `|dE|` *and* the commutator norm, so a run that
      !! names this one stops at a different iteration and holds a different
      !! density from one that leaves it at the derived default -- with the
      !! same energy threshold, the same basis and the same functional. Nothing
      !! else in the deck distinguishes the two.
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys
      type(method_config_t) :: a, b

      call water_dimer(sys)
      call dft(a)
      call dft(b)
      b%scf%gradient_convergence = 1.0e-7_dp
      call differ(error, sys, sys, a, b, "naming a gradient threshold")
   end subroutine test_gradient_threshold

   subroutine test_driver(error)
      !! An energy run and a gradient run are not interchangeable
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys
      type(method_config_t) :: config

      call water_dimer(sys)
      call gfn2(config)
      call check(error, calculation_fingerprint(sys, config, CALC_TYPE_ENERGY) /= &
                 calculation_fingerprint(sys, config, CALC_TYPE_GRADIENT), &
                 "energy and gradient runs must not share a fingerprint")
   end subroutine test_driver

   subroutine test_excited_roots(error)
      !! Three roots and ten roots are different calculations
      !!
      !! They share a reference, a basis, a functional and a total energy, so
      !! every other field in the hash agrees. Without the excited block a
      !! restart would splice a three-root checkpoint into a ten-root deck,
      !! finish early, and report seven states it never computed.
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys
      type(method_config_t) :: a, b

      call water_dimer(sys)
      call dft(a)
      call dft(b)
      a%excited%enabled = .true.
      a%excited%n_states = 3
      b%excited%enabled = .true.
      b%excited%n_states = 10
      call differ(error, sys, sys, a, b, "asking for more roots")
      if (allocated(error)) return

      ! And the approximation, which changes every energy in the list while
      ! leaving their count alone.
      call dft(a)
      call dft(b)
      a%excited%enabled = .true.
      a%excited%n_states = 5
      a%excited%method = "tda"
      b%excited%enabled = .true.
      b%excited%n_states = 5
      b%excited%method = "rpa"
      call differ(error, sys, sys, a, b, "switching TDA for RPA")
      if (allocated(error)) return

      call dft(a)
      call dft(b)
      a%excited%enabled = .true.
      a%excited%n_states = 5
      a%excited%spin = "singlet"
      b%excited%enabled = .true.
      b%excited%n_states = 5
      b%excited%spin = "triplet"
      call differ(error, sys, sys, a, b, "asking for triplets instead of singlets")
   end subroutine test_excited_roots

   subroutine test_restricted_open(error)
      !! A restricted open-shell reference is a different wavefunction
      !!
      !! Same molecule, basis and functional, a different energy: a checkpoint
      !! written unrestricted must not be read into a restricted open-shell
      !! run. That a deck without the keyword hashes as it always did is
      !! `a_fixed_calculation_keeps_its_hash`'s to hold.
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys
      type(method_config_t) :: a, b

      call water_dimer(sys)
      call dft(a)
      call dft(b)
      b%scf%restricted_open = .true.
      call differ(error, sys, sys, a, b, "asking for a restricted open-shell reference")
   end subroutine test_restricted_open

   subroutine test_local_correlation(error)
      !! Turning the local treatment on, and each threshold in it
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys
      type(method_config_t) :: a, b
      integer :: i

      call water_dimer(sys)
      call correlated(a, METHOD_TYPE_MP2)
      call correlated(b, METHOD_TYPE_MP2)

      ! Settings nothing reads must not split a checkpoint from its deck.
      b%corr%local%pno_threshold = 1.0e-9_dp
      call check(error, calculation_fingerprint(sys, a, CALC_TYPE_ENERGY) == &
                 calculation_fingerprint(sys, b, CALC_TYPE_ENERGY), &
                 "a local threshold moved the hash of canonical MP2")
      if (allocated(error)) return

      call correlated(b, METHOD_TYPE_MP2)
      b%corr%local%enabled = .true.
      call differ(error, sys, sys, a, b, "turning the local treatment on")
      if (allocated(error)) return

      a%corr%local%enabled = .true.
      do i = 1, 9
         call correlated(b, METHOD_TYPE_MP2)
         b%corr%local%enabled = .true.
         select case (i)
         case (1)
            b%corr%local%pno_threshold = 0.5_dp
         case (2)
            b%corr%local%domain_threshold = 0.5_dp
         case (3)
            b%corr%local%fitting_threshold = 0.5_dp
         case (4)
            b%corr%local%pair_threshold = 0.5_dp
         case (5)
            b%corr%local%pair_overlap_threshold = 0.5_dp
         case (6)
            b%corr%local%fock_threshold = 0.5_dp
         case (7)
            b%corr%local%integral_threshold = 0.5_dp
         case (8)
            b%corr%local%convergence = 0.5_dp
         case (9)
            b%corr%local%localization = "ibo"
         end select
         call differ(error, sys, sys, a, b, "changing a local correlation setting")
         if (allocated(error)) return
      end do
   end subroutine test_local_correlation

   subroutine test_correlation(error)
      !! MP2, frozen-core MP2, RI-MP2 and SCS-MP2 are four energies
      !!
      !! Every one of them shares the reference, the basis and the method type,
      !! so nothing outside `keywords.correlation` tells them apart.
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys
      type(method_config_t) :: a, b

      call water_dimer(sys)
      call correlated(a, METHOD_TYPE_MP2)

      call correlated(b, METHOD_TYPE_MP2)
      b%corr%freeze_core = .false.
      call differ(error, sys, sys, a, b, "correlating the core")
      if (allocated(error)) return

      call correlated(b, METHOD_TYPE_MP2)
      b%corr%n_frozen_core = 1
      call differ(error, sys, sys, a, b, "naming the frozen core count")
      if (allocated(error)) return

      call correlated(b, METHOD_TYPE_MP2)
      b%corr%use_df = .not. a%corr%use_df
      call differ(error, sys, sys, a, b, "fitting the correlation")
      if (allocated(error)) return

      call correlated(b, METHOD_TYPE_MP2)
      b%corr%use_scs = .true.
      call differ(error, sys, sys, a, b, "scaling the spin components")
      if (allocated(error)) return

      call correlated(a, METHOD_TYPE_MP2)
      a%corr%use_scs = .true.
      a%corr%scs_os = 1.3_dp
      call differ(error, sys, sys, a, b, "changing a spin-component factor")
      if (allocated(error)) return

      call correlated(a, METHOD_TYPE_MP2)
      call correlated(b, METHOD_TYPE_MP2)
      b%corr%aux_basis_set = "cc-pvtz-rifit"
      call differ(error, sys, sys, a, b, "giving the correlation its own fitting set")
      if (allocated(error)) return

      call correlated(a, METHOD_TYPE_CCSD_T)
      call correlated(b, METHOD_TYPE_CCSD_T)
      b%cc%include_triples = .not. a%cc%include_triples
      call differ(error, sys, sys, a, b, "dropping the triples")
   end subroutine test_correlation

   subroutine test_mcscf(error)
      !! Each setting of `keywords.mcscf`, one at a time
      !!
      !! A water dimer's CAS(4,4) energies were once reused for a CAS(8,6) of
      !! the same deck, with nothing in the output but the total to show it.
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys
      type(method_config_t) :: a, b
      integer :: i
      integer, parameter :: N_SETTINGS = 26
      character(len=40) :: what

      call water_dimer(sys)
      do i = 1, N_SETTINGS
         call casscf(a)
         call casscf(b)
         select case (i)
         case (1)
            what = "the active electrons"
            b%mcscf%n_active_electrons = 6
         case (2)
            what = "the active orbitals"
            b%mcscf%n_active_orbitals = 6
         case (3)
            what = "the inactive orbitals"
            b%mcscf%n_inactive_orbitals = 2
         case (4)
            what = "a CASCI for a CASSCF"
            b%mcscf%optimize_orbitals = .false.
         case (5)
            what = "the full valence space"
            b%mcscf%full_valence = .true.
         case (6)
            what = "an AVAS space"
            allocate (b%mcscf%avas_orbitals(1))
            b%mcscf%avas_orbitals = "O 2p"
         case (7)
            what = "the AVAS orbitals"
            allocate (a%mcscf%avas_orbitals(1), b%mcscf%avas_orbitals(1))
            a%mcscf%avas_orbitals = "O 2p"
            b%mcscf%avas_orbitals = "O 2s"
         case (8)
            what = "the AVAS threshold"
            allocate (a%mcscf%avas_orbitals(1), b%mcscf%avas_orbitals(1))
            a%mcscf%avas_orbitals = "O 2p"
            b%mcscf%avas_orbitals = "O 2p"
            b%mcscf%avas_threshold = 0.4_dp
         case (9)
            what = "a restricted space"
            call restrict(b)
         case (10)
            what = "where a subspace starts"
            call restrict(a)
            call restrict(b)
            b%mcscf%ormas_subspaces = [1, 2]
         case (11)
            what = "the fewest electrons of a subspace"
            call restrict(a)
            call restrict(b)
            b%mcscf%ormas_min_electrons = [2, 0]
         case (12)
            what = "the most electrons of a subspace"
            call restrict(a)
            call restrict(b)
            b%mcscf%ormas_max_electrons = [4, 2]
         case (13)
            what = "holes in the lone pairs"
            b%mcscf%ormas_lone_pair_holes = 1
         case (14)
            what = "the lone pairs of the atoms"
            b%mcscf%ormas_lone_pairs = [2, 0, 0]
         case (15)
            what = "a frozen core"
            b%mcscf%freeze_core = .true.
         case (16)
            what = "the size of a frozen core"
            a%mcscf%freeze_core = .true.
            b%mcscf%freeze_core = .true.
            b%mcscf%n_frozen_core = 1
         case (17)
            what = "the number of states"
            b%mcscf%n_states = 2
         case (18)
            what = "the weights of the states"
            a%mcscf%n_states = 2
            b%mcscf%n_states = 2
            a%mcscf%state_weights = [0.5_dp, 0.5_dp]
            b%mcscf%state_weights = [0.6_dp, 0.4_dp]
         case (19)
            what = "the roots with a gradient"
            b%mcscf%gradient_roots = [2]
         case (20)
            what = "the coupled pairs"
            b%mcscf%nac_pairs = reshape([1, 2], [2, 1])
         case (21)
            what = "NEVPT2"
            b%mcscf%use_pt2 = .true.
         case (22)
            what = "the iterations allowed"
            b%mcscf%max_macro_iter = 5
         case (23)
            what = "the orbital convergence"
            b%mcscf%orbital_convergence = 1.0e-4_dp
         case (24)
            what = "lone pairs held to their atoms"
            b%mcscf%ormas_atomic_partition = .true.
         case (25)
            what = "a guess named, even the default"
            b%scf%guess_set = .true.
         case (26)
            what = "steps at a fixed CI vector"
            b%mcscf%ormas_coupled_steps = .false.
         end select
         call differ(error, sys, sys, a, b, "keywords.mcscf: changing "//trim(what))
         if (allocated(error)) return
      end do
   end subroutine test_mcscf

   subroutine test_mcscf_old(error)
      !! A fingerprint from before the active space was hashed is never met
      !!
      !! A checkpoint written then carries one hash for every active space, so
      !! it cannot say which its energies are of. This is the one this deck had.
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys
      type(method_config_t) :: config

      character(len=*), parameter :: BEFORE = "f06d90b6c9f5907a"

      call water_dimer(sys)
      call casscf(config)
      call check(error, calculation_fingerprint(sys, config, CALC_TYPE_ENERGY) /= BEFORE, &
                 "a checkpoint that does not say its active space would be reused")
   end subroutine test_mcscf_old

   subroutine test_other_settings(error)
      !! Settings of the other blocks that change an energy
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys
      type(method_config_t) :: a, b
      integer :: i
      integer, parameter :: N_SETTINGS = 15
      character(len=40) :: what

      call water_dimer(sys)
      do i = 1, N_SETTINGS
         call dft(a)
         call dft(b)
         select case (i)
         case (1)
            what = "an effective core potential"
            b%ecp_set = "def2-ecp"
         case (2)
            what = "a relativistic Hamiltonian"
            b%relativistic = "sfx2c1e"
         case (3)
            what = "the linear dependence threshold"
            b%scf%linear_dependence = 1.0e-4_dp
         case (4)
            what = "the convergence metric"
            b%scf%convergence_metric = "energy"
         case (5)
            what = "the grid level"
            b%dft%grid_level = 5
         case (6)
            what = "the non-local grid level"
            b%dft%nlc_grid_level = 2
         case (7)
            what = "the grid screening"
            b%dft%screening_tolerance = 1.0e-8_dp
         case (8)
            what = "a dispersion correction"
            b%dft%use_dispersion = .true.
         case (9)
            what = "the kind of dispersion"
            a%dft%use_dispersion = .true.
            b%dft%use_dispersion = .true.
            b%dft%dispersion_type = "d4"
         case (10)
            what = "how the correlation meets a continuum"
            a%pcm%enabled = .true.
            b%pcm%enabled = .true.
            b%pcm%correlation = "pte"
         case (11)
            what = "the tolerance of a continuum's charges"
            a%pcm%enabled = .true.
            b%pcm%enabled = .true.
            b%pcm%tolerance = 1.0e-3_dp
         case (12)
            what = "quantum nuclei"
            b%neo%active = .true.
         case (13)
            what = "which nuclei are quantum"
            a%neo%active = .true.
            b%neo%active = .true.
            a%neo%quantum_indices = [2]
            b%neo%quantum_indices = [3]
         case (14)
            what = "electron-proton correlation"
            a%neo%active = .true.
            b%neo%active = .true.
            b%neo%epc = "17-2"
         case (15)
            what = "the density below which grid points go"
            b%dft%small_rho_cutoff = 1.0e-3_dp
         end select
         call differ(error, sys, sys, a, b, "changing "//trim(what))
         if (allocated(error)) return
      end do
   end subroutine test_other_settings

   subroutine test_cap_scale(error)
      !! Where a cap sits decides the energy of a fragment that has one
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: a, b
      type(method_config_t) :: config

      call water_dimer(a)
      call water_dimer(b)
      call dft(config)
      b%cap_scale = 0.7_dp
      call differ(error, a, b, config, config, "moving the caps")
   end subroutine test_cap_scale

   subroutine test_hessian_settings(error)
      !! How a Hessian is made is part of a Hessian, and of nothing else
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys
      type(method_config_t) :: a, b

      call water_dimer(sys)
      call dft(a)
      call dft(b)
      b%hessian_displacement = 2.0_dp*a%hessian_displacement
      call check(error, calculation_fingerprint(sys, a, CALC_TYPE_HESSIAN) /= &
                 calculation_fingerprint(sys, b, CALC_TYPE_HESSIAN), &
                 "two displacements give two finite-difference Hessians")
      if (allocated(error)) return
      call check(error, calculation_fingerprint(sys, a, CALC_TYPE_ENERGY) == &
                 calculation_fingerprint(sys, b, CALC_TYPE_ENERGY), &
                 "an energy has no displacement")
      if (allocated(error)) return
      call dft(b)
      b%hessian_response_tol = 2.0_dp*a%hessian_response_tol
      call check(error, calculation_fingerprint(sys, a, CALC_TYPE_HESSIAN) /= &
                 calculation_fingerprint(sys, b, CALC_TYPE_HESSIAN), &
                 "two response tolerances give two analytic Hessians")
      if (allocated(error)) return
      call dft(b)
      b%hessian_method = a%hessian_method + 1
      call check(error, calculation_fingerprint(sys, a, CALC_TYPE_HESSIAN) /= &
                 calculation_fingerprint(sys, b, CALC_TYPE_HESSIAN), &
                 "a finite-difference Hessian is not the analytic one")
   end subroutine test_hessian_settings

   subroutine restrict(config)
      !! Two of the four active orbitals short of at most one electron
      type(method_config_t), intent(inout) :: config

      config%mcscf%ormas_subspaces = [1, 3]
      config%mcscf%ormas_min_electrons = [3, 0]
      config%mcscf%ormas_max_electrons = [4, 1]
   end subroutine restrict

   subroutine casscf(config)
      type(method_config_t), intent(out) :: config

      config%method_type = METHOD_TYPE_MCSCF
      config%basis_set = "6-31g"
      config%mcscf%n_active_electrons = 4
      config%mcscf%n_active_orbitals = 4
   end subroutine casscf

   subroutine test_f12(error)
      !! The geminal and the complementary basis, and the settings F12 shares
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys
      type(method_config_t) :: a, b

      call water_dimer(sys)
      call correlated(a, METHOD_TYPE_MP2_F12)
      call correlated(b, METHOD_TYPE_MP2_F12)
      b%f12%geminal_exponent = 0.9_dp
      call differ(error, sys, sys, a, b, "changing the geminal exponent")
      if (allocated(error)) return

      call correlated(b, METHOD_TYPE_MP2_F12)
      b%f12%cabs_basis = "cc-pvtz-f12-optri"
      call differ(error, sys, sys, a, b, "naming the complementary basis")
      if (allocated(error)) return

      call correlated(b, METHOD_TYPE_MP2_F12)
      b%corr%freeze_core = .false.
      call differ(error, sys, sys, a, b, "correlating the core of an F12 method")
      if (allocated(error)) return

      call correlated(a, METHOD_TYPE_CCSD_T_F12)
      call correlated(b, METHOD_TYPE_CCSD_T_F12)
      b%f12%geminal_exponent = 0.9_dp
      call differ(error, sys, sys, a, b, "changing the exponent of coupled cluster's geminal")
      if (allocated(error)) return

      call correlated(b, METHOD_TYPE_CCSD_T_F12)
      b%f12%cc_variant = "f12b"
      call differ(error, sys, sys, a, b, "putting the geminals in the amplitude equations")
      if (allocated(error)) return

      call correlated(b, METHOD_TYPE_CCSD_T_F12)
      b%cc%include_triples = .not. a%cc%include_triples
      call differ(error, sys, sys, a, b, "dropping the triples of an F12 method")
   end subroutine test_f12

   subroutine test_dh_correlation(error)
      !! A double hybrid's perturbative term reads the frozen core too
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys
      type(method_config_t) :: a, b

      call water_dimer(sys)
      call dft(a)
      call dft(b)
      a%dft%functional = "b2plyp"
      b%dft%functional = "b2plyp"
      b%corr%freeze_core = .false.
      call differ(error, sys, sys, a, b, "correlating the core of a double hybrid")
   end subroutine test_dh_correlation

   subroutine test_correlation_absent(error)
      !! `keywords.correlation` beside a method with no correlation step does nothing
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys
      type(method_config_t) :: a, b

      call water_dimer(sys)
      call dft(a)
      call dft(b)
      b%corr%freeze_core = .false.
      b%corr%use_scs = .true.
      call check(error, calculation_fingerprint(sys, a, CALC_TYPE_ENERGY) == &
                 calculation_fingerprint(sys, b, CALC_TYPE_ENERGY), &
                 "a hybrid functional has no correlation step for these to change")
   end subroutine test_correlation_absent

   subroutine test_fitted_reference(error)
      !! An exact, a fitted and a chain-of-spheres reference are three energies
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys
      type(method_config_t) :: a, b

      call water_dimer(sys)
      call dft(a)
      call dft(b)
      b%scf%density_fitting = .true.
      call differ(error, sys, sys, a, b, "fitting the reference")
      if (allocated(error)) return
      call dft(a)
      a%scf%density_fitting = .true.
      b%scf%cosx = .true.
      call differ(error, sys, sys, a, b, "chain-of-spheres exchange")
   end subroutine test_fitted_reference

   subroutine test_fitting_backend(error)
      !! A backend that always fits gives another energy than an exact one
      !!
      !! `auto` is cuEST on a GPU build, so a checkpoint begun there and resumed
      !! on a CPU build would mix fitted fragments with exact ones.
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys
      type(method_config_t) :: config, named
      integer :: k
      integer, parameter :: SENT(3) = [METHOD_TYPE_MP2, METHOD_TYPE_CCSD, METHOD_TYPE_CCSD_T]
      integer, parameter :: KEPT(4) = [METHOD_TYPE_MP2_F12, METHOD_TYPE_CCSD_F12, &
                                       METHOD_TYPE_CCSD_T_F12, METHOD_TYPE_MCSCF]

      call water_dimer(sys)
      call dft(config)
      call check(error, reference_is_fitted(config, cuest_built=.true.), &
                 "'auto' is cuEST where the build has it, and cuEST always fits")
      if (allocated(error)) return
      call check(error,.not. reference_is_fitted(config, cuest_built=.false.), &
                 "'auto' is exact where the build has no cuEST")
      if (allocated(error)) return

      call dft(named)
      named%backend = "libcint"
      call check(error,.not. reference_is_fitted(named, cuest_built=.true.), &
                 "the CPU backend is exact unless the deck asks for a fit")
      if (allocated(error)) return
      call dft(named)
      named%relativistic = "sfx2c1e"
      call check(error,.not. reference_is_fitted(named, cuest_built=.true.), &
                 "'auto' keeps a relativistic reference on the CPU")
      if (allocated(error)) return
      do k = 1, size(SENT)
         call correlated(named, SENT(k))
         call check(error, reference_is_fitted(named, cuest_built=.true.), &
                    "'auto' sends the SCF of MP2 and coupled cluster to cuEST")
         if (allocated(error)) return
         call check(error,.not. reference_is_fitted(named, cuest_built=.false.), &
                    "a CPU build should leave a correlated deck's hash alone")
         if (allocated(error)) return
         named%corr%local%enabled = .true.
         call check(error,.not. reference_is_fitted(named, cuest_built=.true.), &
                    "'auto' keeps local correlation on the CPU")
         if (allocated(error)) return
      end do
      do k = 1, size(KEPT)
         call correlated(named, KEPT(k))
         call check(error,.not. reference_is_fitted(named, cuest_built=.true.), &
                    "explicit correlation and CASSCF never reach cuEST")
         if (allocated(error)) return
      end do

      call dft(named)
      named%backend = "cuest"
      call differ(error, sys, sys, config, named, "a backend that always fits")
      if (allocated(error)) return
      call dft(config)
      config%scf%density_fitting = .true.
      call check(error, calculation_fingerprint(sys, config, CALC_TYPE_ENERGY) == &
                 calculation_fingerprint(sys, named, CALC_TYPE_ENERGY), &
                 "a fit is the same approximation whichever backend makes it")
   end subroutine test_fitting_backend

   subroutine test_whole_grid(error)
      !! No cut-off, a cut-off of zero and one below it are one calculation
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys
      type(method_config_t) :: unset, zero, below
      type(mqc_config_t) :: deck

      call water_dimer(sys)
      call dft(unset)
      call dft(zero)
      call dft(below)
      zero%dft%small_rho_cutoff = deck%dft_small_rho_cutoff
      below%dft%small_rho_cutoff = -1.0_dp
      call check(error, abs(unset%dft%small_rho_cutoff - deck%dft_small_rho_cutoff) <= 0.0_dp, &
                 "the deck and the method configuration should have one default")
      if (allocated(error)) return
      call check(error, calculation_fingerprint(sys, unset, CALC_TYPE_ENERGY) == &
                 calculation_fingerprint(sys, zero, CALC_TYPE_ENERGY), &
                 "writing the default out should not move the hash")
      if (allocated(error)) return
      call check(error, calculation_fingerprint(sys, unset, CALC_TYPE_ENERGY) == &
                 calculation_fingerprint(sys, below, CALC_TYPE_ENERGY), &
                 "zero and below all keep the whole grid")
   end subroutine test_whole_grid

   subroutine correlated(config, method_type)
      !! The DFT helper's settings under a correlated method type
      type(method_config_t), intent(out) :: config
      integer(int32), intent(in) :: method_type

      call dft(config)
      config%method_type = method_type
   end subroutine correlated

   subroutine test_excited_absent(error)
      !! No excited states asked for hashes as it always did
      !!
      !! The other half of the Layer 1 contract: a deck with no
      !! `keywords.excited_states` must produce the same fingerprint it
      !! produced before the block existed, or every checkpoint ever written
      !! is invalidated by a feature nobody used. The block's own defaults are
      !! deliberately not hashed when it is off, which is what this pins.
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys
      type(method_config_t) :: a, b

      call water_dimer(sys)
      call dft(a)
      call dft(b)
      ! `b` carries settings a deck could have left lying around with the
      ! block switched off. None of them may reach the hash.
      b%excited%n_states = 0
      b%excited%method = "tda"
      b%excited%spin = "triplet"
      b%excited%tolerance = 1.0e-7_dp
      call check(error, calculation_fingerprint(sys, a, CALC_TYPE_ENERGY) == &
                 calculation_fingerprint(sys, b, CALC_TYPE_ENERGY), &
                 "an excited block that asks for no roots must not move the hash")
   end subroutine test_excited_absent

   subroutine test_golden_hash(error)
      !! One fingerprint, written down, for a calculation that never changes
      !!
      !! Every other test here is relative -- this field moved, so the hash
      !! must move -- and a relative test is blind to the hash moving under a
      !! calculation nobody touched. That is the expensive failure: a field
      !! hashed unconditionally, outside the `if (config%excited%enabled)`
      !! guard or any other, invalidates every checkpoint ever written and
      !! passes every test above. A literal is the only thing that catches it.
      !!
      !! When this fails and the change was deliberate, move
      !! `mqc-fingerprint-v1` in `calculation_fingerprint` with it, so stored
      !! energies are rejected wholesale rather than mismatched one at a time,
      !! and then write the new digest down here.
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys
      type(method_config_t) :: config

      character(len=*), parameter :: GOLDEN = "0684a824686c71d4"

      call water_dimer(sys)
      call dft(config)
      call check(error, calculation_fingerprint(sys, config, CALC_TYPE_ENERGY) == GOLDEN, &
                 "b3lyp/def2-svp on the water dimer used to fingerprint as "//GOLDEN// &
                 " and now hashes as "//calculation_fingerprint(sys, config, CALC_TYPE_ENERGY)// &
                 ". Every checkpoint written before this change is now unreadable")
   end subroutine test_golden_hash

   subroutine test_counterpoise_scheme(error)
      !! A VMFC checkpoint must not satisfy an SSFC run of the same deck, or none
      !!
      !! The two schemes can share rows and differ in which are summed, so the
      !! term list alone does not tell a stored energy which expansion it
      !! belongs to.
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys
      type(method_config_t) :: config
      character(len=16) :: plain, vmfc, ssfc

      call water_dimer(sys)
      call dft(config)
      plain = calculation_fingerprint(sys, config, CALC_TYPE_ENERGY, COUNTERPOISE_NONE, 2)
      vmfc = calculation_fingerprint(sys, config, CALC_TYPE_ENERGY, COUNTERPOISE_VMFC, 2)
      ssfc = calculation_fingerprint(sys, config, CALC_TYPE_ENERGY, COUNTERPOISE_SSFC, 2)

      call check(error, vmfc /= ssfc, "VMFC and SSFC of one deck must not share a fingerprint")
      if (allocated(error)) return
      call check(error, plain /= vmfc, "a run with VMFC must not share a fingerprint with one without")
      if (allocated(error)) return
      call check(error, plain /= ssfc, "a run with SSFC must not share a fingerprint with one without")
   end subroutine test_counterpoise_scheme

   subroutine test_counterpoise_level(error)
      !! One scheme at another level is another calculation
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys
      type(method_config_t) :: config

      call water_dimer(sys)
      call dft(config)
      call check(error, calculation_fingerprint(sys, config, CALC_TYPE_ENERGY, COUNTERPOISE_VMFC, 2) /= &
                 calculation_fingerprint(sys, config, CALC_TYPE_ENERGY, COUNTERPOISE_VMFC, 3), &
                 "VMFC at two levels must not share a fingerprint")
      if (allocated(error)) return
      call check(error, calculation_fingerprint(sys, config, CALC_TYPE_ENERGY, COUNTERPOISE_SSFC, 2) /= &
                 calculation_fingerprint(sys, config, CALC_TYPE_ENERGY, COUNTERPOISE_SSFC, 3), &
                 "SSFC at two levels must not share a fingerprint")
   end subroutine test_counterpoise_level

   subroutine test_cell(error)
      !! The same atoms in a box, and in a larger box, are other calculations
      !!
      !! A checkpoint from an 8.0 Angstrom cell was once reused at 8.6, and gave
      !! a total 1.5 mHartree off.
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys
      type(method_config_t) :: config
      type(error_t) :: refusal
      character(len=16) :: vacuum, small, large

      call water_dimer(sys)
      call gfn2(config)
      vacuum = calculation_fingerprint(sys, config, CALC_TYPE_ENERGY)
      call sys%cell%set_from_numbers([15.0_dp, 15.0_dp, 15.0_dp], 1.0_dp, refusal)
      small = calculation_fingerprint(sys, config, CALC_TYPE_ENERGY)
      call sys%cell%set_from_numbers([15.0_dp, 15.0_dp, 16.0_dp], 1.0_dp, refusal)
      large = calculation_fingerprint(sys, config, CALC_TYPE_ENERGY)
      call check(error, vacuum /= small .and. small /= large .and. vacuum /= large, &
                 "the cell must change the fingerprint")
   end subroutine test_cell

   subroutine test_level_without_counterpoise(error)
      !! Without counterpoise the arguments change nothing, so stored hashes stay valid
      !!
      !! The golden hash above pins the absolute value; this pins the way the
      !! two new arguments reach it.
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys
      type(method_config_t) :: config
      character(len=16) :: bare

      call water_dimer(sys)
      call dft(config)
      bare = calculation_fingerprint(sys, config, CALC_TYPE_ENERGY)
      call check(error, bare == calculation_fingerprint(sys, config, CALC_TYPE_ENERGY, COUNTERPOISE_NONE, 2), &
                 "naming no counterpoise and a level changed the fingerprint")
      if (allocated(error)) return
      call check(error, bare == calculation_fingerprint(sys, config, CALC_TYPE_ENERGY, COUNTERPOISE_NONE, 3), &
                 "the level moved the fingerprint of a run without counterpoise")
   end subroutine test_level_without_counterpoise

   ! -- helpers ---------------------------------------------------------------

   subroutine differ(error, a, b, ca, cb, what)
      !! Demand that a change moves the fingerprint
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t), intent(in) :: a, b
      type(method_config_t), intent(in) :: ca, cb
      character(len=*), intent(in) :: what

      call check(error, calculation_fingerprint(a, ca, CALC_TYPE_ENERGY) /= &
                 calculation_fingerprint(b, cb, CALC_TYPE_ENERGY), &
                 what//" must change the fingerprint, or a restart will reuse "// &
                 "energies across it")
   end subroutine differ

   subroutine water_dimer(sys)
      !! Two waters, six atoms, two monomers. Bohr, 0-based atom indices.
      type(system_geometry_t), intent(out) :: sys

      integer :: i

      sys%n_monomers = 2
      sys%atoms_per_monomer = 3
      sys%total_atoms = 6
      sys%charge = 0
      sys%multiplicity = 1

      allocate (sys%element_numbers(6))
      sys%element_numbers = [8, 1, 1, 8, 1, 1]
      allocate (sys%coordinates(3, 6))
      do i = 1, 6
         sys%coordinates(:, i) = [real(i, dp), 0.5_dp*i, -0.25_dp*i]
      end do

      allocate (sys%fragment_sizes(2))
      sys%fragment_sizes = 3
      allocate (sys%fragment_atoms(3, 2))
      sys%fragment_atoms(:, 1) = [0, 1, 2]
      sys%fragment_atoms(:, 2) = [3, 4, 5]
      allocate (sys%fragment_charges(2))
      sys%fragment_charges = 0
      allocate (sys%fragment_multiplicities(2))
      sys%fragment_multiplicities = 1
   end subroutine water_dimer

   subroutine gfn2(config)
      type(method_config_t), intent(out) :: config
      config%method_type = METHOD_TYPE_GFN2
   end subroutine gfn2

   subroutine dft(config)
      type(method_config_t), intent(out) :: config
      config%method_type = METHOD_TYPE_DFT
      config%basis_set = "def2-svp"
      config%dft%functional = "b3lyp"
   end subroutine dft

end module test_mqc_fingerprint

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_fingerprint, only: collect_mqc_fingerprint
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_fingerprint", collect_mqc_fingerprint)]
   do is = 1, size(testsuites)
      write (*, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do
   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if
end program tester
