!! Factory for creating quantum chemistry method instances
module mqc_method_factory
   !! One place that turns a `method_config_t` into an allocated `qc_method_t`.
   use pic_types, only: int32, dp
   use mqc_method_types, only: METHOD_TYPE_GFN1, METHOD_TYPE_GFN2, METHOD_TYPE_HF, &
                               METHOD_TYPE_DFT, METHOD_TYPE_MCSCF, METHOD_TYPE_MP2, METHOD_TYPE_MP2_F12, &
                               METHOD_TYPE_CCSD, METHOD_TYPE_CCSD_T, &
                               METHOD_TYPE_CCSD_F12, METHOD_TYPE_CCSD_T_F12, &
                               method_type_to_string
   use mqc_method_config, only: scf_options_t, method_config_t
   use mqc_scf_types, only: scf_numerics_t
   use mqc_method_base, only: qc_method_t
   use mqc_method_hf, only: hf_method_t, hf_backend_settings
   use mqc_method_dft, only: dft_method_t, dft_backend_settings
   use mqc_method_mcscf, only: mcscf_method_t
   use mqc_cuest_iface, only: cuest_scf_settings_t
   use mqc_error, only: error_t, ERROR_VALIDATION
#ifndef MQC_WITHOUT_TBLITE
   use mqc_method_xtb, only: xtb_method_t
   use mctc_env, only: wp
   use tblite_version, only: get_tblite_version
#endif
   implicit none
   private

   public :: method_factory_t
   public :: create_method  !! Convenience function
   public :: method_backend_built  !! Whether this build can run a method at all
   public :: check_periodic_xtb  !! Whether the linked tblite can be trusted with a cell
   public :: scf_numerics_from_config  !! The deck's SCF settings, as `scf_numerics_t` alone
   public :: method_backend_settings  !! The deck's `cuest_scf_settings_t`, HF or DFT only

   type :: method_factory_t
      !! Factory for creating quantum chemistry method instances
   contains
      procedure :: create => factory_create
   end type method_factory_t

contains

   pure function method_backend_built(method_type) result(built)
      !! Whether the backend this method needs was compiled into this binary
      !!
      !! **Ask this before calling the factory.** The factory returns a
      !! polymorphic allocatable and has no error to set, so a method whose
      !! backend is absent can only `ERROR STOP`.
      !!
      !! Only tblite is asked about here. The cenzontle and cuEST paths each have
      !! a stub that reports the missing build on the result; tblite has none,
      !! because the method type it backs is not compiled at all without it.
      integer, intent(in) :: method_type
      logical :: built

      built = .true.
#ifdef MQC_WITHOUT_TBLITE
      if (method_type == METHOD_TYPE_GFN1 .or. method_type == METHOD_TYPE_GFN2) then
         built = .false.
      end if
#endif
   end function method_backend_built

   subroutine check_periodic_xtb(error)
      !! Refuse xTB on a periodic cell with a tblite older than 0.8.0
      !!
      !! Without tblite nothing is refused here; `method_backend_built` says so.
      type(error_t), intent(inout) :: error
#ifndef MQC_WITHOUT_TBLITE
      integer :: major, minor
      character(len=:), allocatable :: version

      ! Two copies of a cell do not have twice the energy of one before 0.8.0:
      ! GFN2 is off by 0.15 mHartree for four waters in a 16 Angstrom box.
      call get_tblite_version(major=major, minor=minor, string=version)
      if (major > 0 .or. minor >= 8) return
      call error%set(ERROR_VALIDATION, "GFN1 and GFN2 on a whole periodic cell need tblite "// &
                     "0.8.0 or newer, and this build has "//version//", whose periodic "// &
                     "electrostatics are wrong. Give the system as fragments and use "// &
                     "keywords.fragmentation, which works with this version.")
#endif
   end subroutine check_periodic_xtb

   function factory_create(this, config) result(method)
      !! Create a quantum chemistry method instance from configuration
      class(method_factory_t), intent(in) :: this
      type(method_config_t), intent(in) :: config
      class(qc_method_t), allocatable :: method

      ! Each branch configures a CONCRETE local and then source-allocates the
      ! polymorphic result from it. The more natural
      !     allocate(<type> :: method); call configure_x(method, config)
      ! passes a polymorphic allocatable function result to a CLASS(..),
      ! INTENT(INOUT) dummy, which gfortran 13.2.0 miscompiles: the callee
      ! updates a temporary and every assignment is silently discarded.
      select case (config%method_type)
#ifndef MQC_WITHOUT_TBLITE
      case (METHOD_TYPE_GFN1, METHOD_TYPE_GFN2)
         block
            type(xtb_method_t) :: xtb
            call configure_xtb(xtb, config)
            allocate (method, source=xtb)
         end block
#else
      case (METHOD_TYPE_GFN1, METHOD_TYPE_GFN2)
         error stop "XTB methods require tblite library (MQC_ENABLE_TBLITE)"
#endif

      case (METHOD_TYPE_HF)
         block
            type(hf_method_t) :: hf
            call configure_hf(hf, config)
            allocate (method, source=hf)
         end block

      case (METHOD_TYPE_MP2)
         block
            type(hf_method_t) :: hf
            call configure_hf(hf, config, with_mp2=.true.)
            allocate (method, source=hf)
         end block

      case (METHOD_TYPE_MP2_F12)
         block
            type(hf_method_t) :: hf
            call configure_hf(hf, config, with_mp2=.true.)
            call configure_f12(hf, config)
            allocate (method, source=hf)
         end block

      case (METHOD_TYPE_CCSD_F12, METHOD_TYPE_CCSD_T_F12)
         block
            type(hf_method_t) :: hf
            call configure_hf(hf, config, with_cc=.true.)
            call configure_f12(hf, config)
            allocate (method, source=hf)
         end block

         ! Both spellings land on the same method object. Which of the two ran
         ! is carried by config%cc%include_triples, which the adapter set from
         ! the method type.
      case (METHOD_TYPE_CCSD, METHOD_TYPE_CCSD_T)
         block
            type(hf_method_t) :: hf
            call configure_hf(hf, config, with_cc=.true.)
            allocate (method, source=hf)
         end block

      case (METHOD_TYPE_DFT)
         block
            type(dft_method_t) :: dft
            call configure_dft(dft, config)
            allocate (method, source=dft)
         end block

      case (METHOD_TYPE_MCSCF)
         block
            type(mcscf_method_t) :: mcscf
            call configure_mcscf(mcscf, config)
            allocate (method, source=mcscf)
         end block

      case default
         error stop "Unknown method type in method_factory_t%create"
      end select
   end function factory_create

   subroutine configure_f12(m, config)
      !! Add explicit correlation to a method already configured for MP2 or
      !! coupled cluster
      type(hf_method_t), intent(inout) :: m
      type(method_config_t), intent(in) :: config

      m%options%run_f12 = .true.
      m%options%corr_density_fitting = .true.
      m%options%f12_exponent = config%f12%geminal_exponent
      m%options%cabs_basis_set = config%f12%cabs_basis
      m%options%cc_f12_variant = config%f12%cc_variant
   end subroutine configure_f12

#ifndef MQC_WITHOUT_TBLITE
   subroutine configure_xtb(m, config)
      !! Configure an XTB method instance from config%xtb
      type(xtb_method_t), intent(inout) :: m
      type(method_config_t), intent(in) :: config

      ! Core settings
      m%variant = method_type_to_string(config%method_type)
      m%verbose = config%verbose
      m%accuracy = real(config%xtb%accuracy, wp)
      m%max_iter = config%scf%max_iter
      m%allow_crap_scf = config%scf%allow_crap_scf
      ! Carried only so it can be refused: `xtb_method_t` is not an
      ! `scf_options_t`, so the block would otherwise never arrive and a deck
      ! asking for roots would get a ground-state energy and no complaint.
      m%excited_n_states = config%excited%n_states
      m%hessian_method = config%hessian_method
      m%hessian_displacement = config%hessian_displacement

      ! Electronic temperature, Kelvin to Hartree: kt = T * k_B.
      ! TODO(mqc): a second, different Boltzmann constant. `KB_HARTREE` in
      ! `mqc_physical_constants` is 3.1668115634556e-6 and this literal is
      ! 3.166808578545117e-6, so the xTB electronic temperature is about one
      ! part in a million off the value every other module uses.
      m%kt = real(config%xtb%electronic_temp, wp)*3.166808578545117e-06_wp

      ! Solvation settings from config%xtb
      if (config%xtb%has_solvation()) then
         m%solvent = trim(config%xtb%solvent)
         if (len_trim(config%xtb%solvation_model) > 0) then
            m%solvation_model = trim(config%xtb%solvation_model)
         else
            m%solvation_model = "alpb"  ! Default
         end if
         m%use_cds = config%xtb%use_cds
         m%use_shift = config%xtb%use_shift
         m%dielectric = real(config%xtb%dielectric, wp)
         m%cpcm_nang = config%xtb%cpcm_nang
         m%cpcm_rscale = real(config%xtb%cpcm_rscale, wp)
      end if
   end subroutine configure_xtb
#endif

   subroutine configure_scf(options, config)
      !! Fill everything a self-consistent-field method shares, from the deck
      !!
      !! Every field declared on `scf_options_t` is assigned here, once. A
      !! caller adds only what is specific to its own reference.
      class(scf_options_t), intent(inout) :: options
      type(method_config_t), intent(in) :: config

      options%basis_set = config%basis_set
      options%ecp_set = config%ecp_set
      options%relativistic = config%relativistic
      options%spherical = config%use_spherical
      options%verbose = config%verbose
      options%hessian_displacement = config%hessian_displacement
      options%hessian_response_tol = config%hessian_response_tol
      options%hessian_response_max_iter = config%hessian_response_max_iter
      options%hessian_response_batch = config%hessian_response_batch
      options%hessian_method = config%hessian_method
      options%stability = config%stability
      options%stability_tol = config%stability_tol
      options%stability_max_iter = config%stability_max_iter
      options%second_order = config%second_order
      options%soscf_start = config%soscf_start
      options%gdm = config%gdm
      options%gdm_start = config%gdm_start
      options%gdm_max_rotation = config%gdm_max_rotation
      options%device_rank = config%device_rank
      options%backend = config%backend
      options%freeze_core = config%corr%freeze_core
      options%n_frozen_core = config%corr%n_frozen_core
      options%corr_aux_basis_set = config%corr%aux_basis_set
      options%local = config%corr%local
      options%cartesian = config%scf%cartesian
      options%aux_basis_set = config%scf%aux_basis_set
      options%aux_basis_named = config%scf%aux_basis_named
      options%density_fitting = config%scf%density_fitting
      options%cosx = config%scf%cosx
      options%cosx_grid = config%scf%cosx_grid
      options%cosx_final_grid = config%scf%cosx_final_grid
      options%unrestricted = config%scf%unrestricted
      options%restricted_open = config%scf%restricted_open
      options%guess = config%scf%guess
      options%guess_set = config%scf%guess_set
      if (allocated(config%scf%guess_steps)) options%guess_steps = config%scf%guess_steps
      options%max_iter = config%scf%max_iter
      options%allow_crap_scf = config%scf%allow_crap_scf
      options%energy_tol = config%scf%energy_convergence
      options%density_tol = config%scf%density_convergence
      options%grad_tol = config%scf%gradient_convergence
      options%level_shift = config%scf%level_shift
      options%linear_dependence = config%scf%linear_dependence
      options%use_diis = config%scf%use_diis
      options%diis_size = config%scf%diis_size
      options%incremental_fock = config%scf%incremental_fock
      options%accelerator = config%scf%accelerator
      options%convergence_metric = config%scf%convergence_metric
      options%pcm = config%pcm
      options%properties = config%properties
      options%excited = config%excited
   end subroutine configure_scf

   function scf_numerics_from_config(config) result(numerics)
      !! The deck's `keywords.scf` as `scf_numerics_t`: how an SCF is driven
      !!
      !! The parent component of what `configure_scf` builds, for the SCFs
      !! run outside `qc_method_t` (FMO, EE-MBE, EFMO, MAKEFP, NEO).
      type(method_config_t), intent(in) :: config
      type(scf_numerics_t) :: numerics

      type(scf_options_t) :: options

      call configure_scf(options, config)
      numerics = options%scf_numerics_t
   end function scf_numerics_from_config

   subroutine method_backend_settings(config, settings, error)
      !! `config` as an unfragmented run would build it: `cuest_scf_settings_t`
      !!
      !! For the fragment solver, which runs a fragment with the same settings
      !! the whole molecule would be run with. Builds the method with
      !! `create_method` and extracts its settings through `hf_backend_settings`
      !! or `dft_backend_settings`; any other method type is an
      !! internal-consistency error, because `fragment_refusal` should have
      !! stopped a fragmentation scheme from reaching a method this cannot
      !! serve.
      type(method_config_t), intent(in) :: config
      type(cuest_scf_settings_t), intent(out) :: settings
      type(error_t), intent(inout) :: error

      class(qc_method_t), allocatable :: method

      ! allocate(..., source=), not `method = create_method(config)`: the
      ! latter is intrinsic assignment from a CLASS(...), ALLOCATABLE function
      ! result, which gfortran 13.2.0 miscompiles (see `create_method`'s own
      ! docstring above) -- the assignment leaves `method`'s vptr pointing at
      ! the abstract `qc_method_t` vtable instead of the concrete type's, so
      ! neither `type is` branch below ever matches and dispatch through it
      ! (`method%options`) jumps through a null pointer.
      allocate (method, source=create_method(config))
      select type (method)
      type is (hf_method_t)
         call hf_backend_settings(method%options, settings, error)
      type is (dft_method_t)
         call dft_backend_settings(method%options, settings, error)
      class default
         call error%set(ERROR_VALIDATION, "method_backend_settings: model.method '"// &
                        trim(method_type_to_string(config%method_type))//"' has no "// &
                        "fragment-solver settings -- fragment_refusal should have "// &
                        "stopped this deck before it reached here.")
      end select
   end subroutine method_backend_settings

   subroutine configure_hf(m, config, with_mp2, with_cc)
      !! Configure a Hartree-Fock method instance from config%scf (shared SCF settings)
      type(hf_method_t), intent(inout) :: m
      type(method_config_t), intent(in) :: config
      logical, intent(in), optional :: with_cc
         !! Follow the reference with coupled cluster.
      logical, intent(in), optional :: with_mp2
         !! Follow the reference with MP2. MP2 and coupled cluster are
         !! dispatched onto this same method object rather than classes of
         !! their own: each is a Hartree-Fock calculation plus a correction
         !! built from its orbitals.

      call configure_scf(m%options, config)
      if (present(with_mp2)) m%options%run_mp2 = with_mp2
      if (present(with_cc)) m%options%run_cc = with_cc
      m%options%cc_triples = config%cc%include_triples
      m%options%cc_max_iter = config%cc%max_iter
      m%options%cc_tolerance = config%cc%amplitude_convergence
      ! Zero turns DIIS off, which is how the SCF spells the same thing.
      m%options%cc_diis_size = config%cc%diis_size
      m%options%cc_spin_adapted = config%cc%spin_adapted
      if (.not. config%cc%use_diis) m%options%cc_diis_size = 0
      ! From config%corr, not config%scf: the reference and the correlation
      ! treatment are configured separately and may disagree.
      m%options%corr_density_fitting = config%corr%use_df
      ! One and one unless scaling was asked for, so an unscaled run cannot
      ! pick up factors that happen to be sitting in the config.
      if (config%corr%use_scs) then
         m%options%scs_ss = config%corr%scs_ss
         m%options%scs_os = config%corr%scs_os
      end if
   end subroutine configure_hf

   subroutine configure_dft(m, config)
      !! Configure a DFT method instance from config%scf (shared) and config%dft (DFT-specific)
      type(dft_method_t), intent(inout) :: m
      type(method_config_t), intent(in) :: config

      call configure_scf(m%options, config)
      m%options%functional = config%dft%functional
      m%options%grid_type = config%dft%grid_type
      m%options%grid_level = config%dft%grid_level
      m%options%nlc_grid_level = config%dft%nlc_grid_level
      m%options%screening_tolerance = config%dft%screening_tolerance
      m%options%small_rho_cutoff = config%dft%small_rho_cutoff
      m%options%block_size = config%dft%block_size
      m%options%radial_points = config%dft%radial_points
      m%options%angular_points = config%dft%angular_points

      ! The auxiliary basis comes from the shared SCF settings, which is what
      ! `model.aux_basis` fills; a DFT-specific override wins where it is given.
      ! `density_fitting` itself arrives through `configure_scf`.
      ! TODO(mqc): the `else` branch is empty -- dead since the removal of the
      ! OR against `config%dft%use_density_fitting`.
      if (len_trim(config%dft%aux_basis_set) > 0) then
         m%options%aux_basis_set = config%dft%aux_basis_set
         m%options%aux_basis_named = .true.
      else
      end if

      ! TODO(mqc): nothing copies `config%corr` on this path, and
      ! `dft_options_t` declares no correlation fields, so a double hybrid's
      ! perturbative term never sees `keywords.correlation.use_df` or the
      ! spin-component scaling that Hartree-Fock reads from the same block.
      m%options%use_dispersion = config%dft%use_dispersion
      m%options%dispersion_type = config%dft%dispersion_type
   end subroutine configure_dft

   subroutine configure_mcscf(m, config)
      !! Configure a MCSCF method instance from config%mcscf
      type(mcscf_method_t), intent(inout) :: m
      type(method_config_t), intent(in) :: config

      ! Everything the reference SCF shares: a CASSCF starts from a closed-shell
      ! SCF, and a deck that tightened `keywords.scf` meant that one too.
      call configure_scf(m%options, config)

      ! Active space from config%mcscf
      if (allocated(config%mcscf%avas_orbitals)) then
         m%options%avas_orbitals = config%mcscf%avas_orbitals
      end if
      m%options%avas_threshold = config%mcscf%avas_threshold
      m%options%full_valence = config%mcscf%full_valence
      m%options%ormas_lone_pair_holes = config%mcscf%ormas_lone_pair_holes
      if (allocated(config%mcscf%ormas_lone_pairs)) then
         m%options%ormas_lone_pairs = config%mcscf%ormas_lone_pairs
      end if
      m%options%ormas_atomic_partition = config%mcscf%ormas_atomic_partition
      m%options%ormas_coupled_steps = config%mcscf%ormas_coupled_steps
      if (allocated(config%mcscf%ormas_subspaces)) then
         m%options%ormas_subspaces = config%mcscf%ormas_subspaces
         m%options%ormas_min_electrons = config%mcscf%ormas_min_electrons
         m%options%ormas_max_electrons = config%mcscf%ormas_max_electrons
      end if
      m%options%n_active_electrons = config%mcscf%n_active_electrons
      m%options%n_active_orbitals = config%mcscf%n_active_orbitals
      m%options%n_inactive_orbitals = config%mcscf%n_inactive_orbitals
      m%options%optimize_orbitals = config%mcscf%optimize_orbitals

      ! State averaging
      m%options%n_states = config%mcscf%n_states
      if (allocated(config%mcscf%state_weights)) then
         if (allocated(m%options%state_weights)) deallocate (m%options%state_weights)
         allocate (m%options%state_weights(size(config%mcscf%state_weights)))
         m%options%state_weights = config%mcscf%state_weights
      end if
      if (allocated(config%mcscf%gradient_roots)) then
         if (allocated(m%options%gradient_roots)) deallocate (m%options%gradient_roots)
         allocate (m%options%gradient_roots(size(config%mcscf%gradient_roots)))
         m%options%gradient_roots = config%mcscf%gradient_roots
      end if
      if (allocated(config%mcscf%nac_pairs)) then
         m%options%nac_pairs = config%mcscf%nac_pairs
      end if
      m%options%interstate_pair = config%mcscf%interstate_pair
      m%options%keep_orbitals = config%mcscf%keep_orbitals
      if (allocated(config%mcscf%initial_orbitals)) then
         m%options%initial_orbitals = config%mcscf%initial_orbitals
         m%options%initial_space = config%mcscf%initial_space
      end if

      ! Convergence
      m%options%hold_core = config%mcscf%freeze_core
      m%options%n_held_core = config%mcscf%n_frozen_core
      if (allocated(config%mcscf%checkpoint)) then
         m%options%orbital_checkpoint = config%mcscf%checkpoint
      end if
      m%options%max_macro_iter = config%mcscf%max_macro_iter
      m%options%max_micro_iter = config%mcscf%max_micro_iter
      m%options%orbital_tol = config%mcscf%orbital_convergence
      m%options%orbital_tol_set = config%mcscf%orbital_convergence_set
      m%options%ci_tol = config%mcscf%ci_convergence

      ! PT2 corrections
      m%options%use_pt2 = config%mcscf%use_pt2
      m%options%pt2_type = config%mcscf%pt2_type
      m%options%ipea_shift = config%mcscf%ipea_shift
      m%options%imaginary_shift = config%mcscf%imaginary_shift
   end subroutine configure_mcscf

   function create_method(config) result(method)
      !! Create a method without instantiating a factory first
      type(method_config_t), intent(in) :: config
      class(qc_method_t), allocatable :: method

      type(method_factory_t) :: factory

      ! Intentionally allocate(..., source=) rather than the more natural
      ! `method = factory%create(config)`. gfortran 13.2.0 miscompiles intrinsic
      ! assignment from a CLASS(...), ALLOCATABLE *function result*: the
      ! result's _vptr is not set up, so the assignment jumps through a null
      ! pointer and segfaults. Do not "simplify" this back.
      allocate (method, source=factory%create(config))
   end function create_method

end module mqc_method_factory
