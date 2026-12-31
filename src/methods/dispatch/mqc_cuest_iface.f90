!! Backend-independent description of a cuEST SCF calculation
module mqc_cuest_iface
   !! Holds `cuest_scf_settings_t`, the settings an HF or DFT method hands to
   !! the cuEST backend.
   ! Here in `src/` rather than with the backend because the backend cannot be
   ! part of the fpm build: fpm cannot link cuEST, and its module-dependency
   ! scanner is preprocessor-blind, so it would demand the backend modules even
   ! from behind an `#ifdef`.
   use pic_types, only: dp
   use mqc_scf_types, only: guess_step_t, deltascf_options_t
   use mqc_calculation_defaults, only: N_COUPLING_TERMS, &
                                       HESSIAN_METHOD_ANALYTIC, DEFAULT_COSX_GRID, &
                                       RAMAN_METHOD_ANALYTIC
   use mqc_cube_config, only: cube_config_t
   use mqc_local_correlation, only: local_correlation_t
   use mqc_method_config, only: pcm_config_t, mcscf_config_t, scf_options_t, &
                                properties_config_t, excited_config_t
   implicit none
   private

   public :: cuest_scf_settings_t
   public :: pt2_is_fitted, correlation_fitting_set
   public :: apply_scf_settings
   public :: apply_properties_settings
   public :: BACKEND_AUTO, BACKEND_CUEST, BACKEND_CZT, BACKEND_TERCO
   public :: parse_backend_name
   public :: method_runs_on_cuest

   integer, parameter :: BACKEND_AUTO = 0
   integer, parameter :: BACKEND_CUEST = 1
   integer, parameter :: BACKEND_CZT = 2
   integer, parameter :: BACKEND_TERCO = 3
      !! Which integral backend a deck asked for. `auto` is the default: cuEST
      !! when the build has it, the CPU path otherwise. The other two are
      !! requests, and a request that cannot be honoured is refused rather than
      !! quietly substituted.

   type :: cuest_scf_settings_t
      !! Method-independent description of one cuEST SCF calculation
      character(len=32) :: basis_set = "sto-3g"
         !! Orbital basis set name
      logical :: cartesian = .false.
         !! Read the basis in Cartesian form whatever its file declares; see
         !! `mqc_config_t`. Only the cenzontle path acts on it.
      character(len=32) :: ecp_set = ""
         !! `model.ecp`, the effective core potential set, empty for none. A
         !! basis does not imply a potential, and asking for one on a light
         !! element is not an error -- the reader returns no channels and the
         !! term is zero.
      character(len=16) :: relativistic = "none"
         !! `model.relativistic`: "none", or "sfx2c1e" for the spin-free
         !! one-electron X2C core Hamiltonian. Only the cenzontle path acts on
         !! it; the GPU backends refuse it.
      character(len=32) :: aux_basis_set = "def2-universal-jkfit"
         !! Auxiliary (JKFIT) basis. Required by cuEST, which fits J and K
         !! always.
      logical :: density_fitting = .false.
      logical :: cosx = .false.
         !! `keywords.scf.exchange: "cosx"`. CPU backend only, and only beside
         !! `density_fitting`.
      integer :: cosx_grid = DEFAULT_COSX_GRID  !! `keywords.scf.cosx_grid`, 1 to 3
      logical :: cosx_final_grid = .true.  !! `keywords.scf.cosx_final_grid`
      ! `density_fitting` and `corr_density_fitting` are separate flags on
      ! purpose: they have to be able to disagree.
      logical :: run_mp2 = .false.
      logical :: run_f12 = .false.
         !! Add the F12 correction and the CABS singles to a fitted MP2 or CC. CPU
         !! backend only.
      real(dp) :: f12_exponent = 1.0_dp          !! Slater geminal's, 1/Bohr
      character(len=32) :: cabs_basis_set = ""
         !! Complementary basis; empty means `<basis_set>-optri`
      character(len=8) :: cc_f12_variant = "(2)"
         !! How the geminals enter coupled cluster. See `f12_config_t`.
      logical :: aux_basis_named = .false.
         !! Whether `aux_basis_set` was asked for or merely defaulted. The
         !! default exists because cuEST needs one, so its presence says nothing.
      logical :: freeze_core = .true.
         !! Matches `correlation_config_t`; see `scf_options_t`.
      integer :: n_frozen_core = -1     !! -1 means count it from the elements
      logical :: corr_density_fitting = .false.  !! RI for the correlation step
      character(len=32) :: corr_aux_basis_set = ""
         !! The correlation step's own fitting basis; blank takes `aux_basis_set`
      type(local_correlation_t) :: local
         !! Domains of localised pair natural orbitals, off unless `enabled`
      real(dp) :: scs_ss = 1.0_dp       !! Spin-component scaling, one for plain MP2
      real(dp) :: scs_os = 1.0_dp
      ! Coupled cluster. CPU backend only; cuEST refuses it rather than
      ! silently handing back Hartree-Fock.
      logical :: run_cc = .false.
      logical :: cc_triples = .false.   !! Run the perturbative (T) after CCSD
      integer :: cc_max_iter = 100
      real(dp) :: cc_tolerance = 1.0e-8_dp
      integer :: cc_diis_size = 8
      logical :: cc_spin_adapted = .true.
         !! Run coupled cluster in spatial orbitals rather than spin orbitals.
         !! CPU backend only; cuEST has no coupled cluster at all.
      ! Kohn-Sham grid. `grid_level` picks per-element radial and angular counts
      ! from the standard tables; radial_points/angular_points override it for
      ! every atom.
      integer :: grid_level = 3
      integer :: nlc_grid_level = -1
         !! VV10's quadrature level; negative means the backend default.
      real(dp) :: screening_tolerance = 1.0e-12_dp
      real(dp) :: small_rho_cutoff = 0.0_dp
         !! Grid points with `abs(rho*w)` not above this over the grid size, on the
         !! guess density, are dropped once per SCF; zero or negative keeps the whole grid. Off here
         !! so that a caller building settings by hand keeps the grid it names;
         !! a deck reaches the PySCF default of 1e-7 through `mqc_config_t`.
      integer :: block_size = -1
      integer :: backend = BACKEND_AUTO
         !! One of BACKEND_*. Resolved from the deck's `backend` key.

      character(len=32) :: bonding_analysis = "none"
         !! Post-SCF bonding analysis from `properties.bonding_analysis`, run
         !! once the orbitals are converged. "none" for none.
      character(len=:), allocatable :: fukui_population
      character(len=:), allocatable :: fukui_guess
         !! "neutral" (default) or "independent"; see `mqc_config_t`.
      type(deltascf_options_t) :: fukui_scf
         !! How the ion SCFs converge, already resolved against
         !! `keywords.scf`; see `scf_numerics_t`.
      character(len=:), allocatable :: charges_scheme
         !! Atomic partial charges from `properties.charges`, unallocated when
         !! none were asked for.
      logical :: raman = .false.
         !! Raman activities from `properties.raman`; the CPU backend only.
      integer :: raman_method = RAMAN_METHOD_ANALYTIC
         !! `RAMAN_METHOD_*`: how the polarizability derivatives are obtained
      logical :: nmr_shielding = .false.
         !! Nuclear magnetic shielding tensors from `properties.nmr`; the CPU
         !! backend only.
      real(dp), allocatable :: nmr_probes(:, :)
         !! (3, n) Bohr, from `properties.nmr.probes`: points with no nucleus
         !! at which to take the shielding too. Unallocated when none.
      logical :: electric_field_gradient = .false.
         !! Field gradients at the nuclei from
         !! `properties.electric_field_gradient`; the CPU backend only.
      logical :: spin_spin_coupling = .false.
         !! Spin-spin couplings from `properties.spin_spin_coupling`
      logical :: spin_spin_terms(N_COUPLING_TERMS) = .true.
         !! Which of the four terms of a coupling, indexed by `COUPLING_*`.
         !! Read by the CPU backend.
      logical :: spin_spin_terms_named = .false.
         !! The deck named the terms. A backend refuses one it named and
         !! cannot have, and leaves out with a warning one of the default four.
      logical :: polarizability = .false.
         !! Static dipole polarizability from `properties.polarizability`; the
         !! CPU backend only.
      logical :: natural_orbitals = .false.
         !! Natural occupations from `properties.natural_orbitals`
      logical :: intrinsic_orbitals = .false.
         !! IAO charges and IBOs from `properties.intrinsic_orbitals`
      integer :: intrinsic_exponent = 4
      character(len=16) :: properties_density = "scf"
         !! `properties.density`: "scf" or "relaxed"
      character(len=:), allocatable :: bond_order_scheme
         !! Bond orders over the converged density from
         !! `properties.bond_orders`, unallocated when none were asked for.
      logical :: bonding_energy = .false.
      logical :: bonding_no_sharing = .false.
      logical :: bonding_adaptation_split = .false.
         !! `properties.bonding_analysis.adaptation_split`
      logical :: bonding_restrict_localization = .false.
      character(len=32) :: bonding_no_sharing_ci = "transform"
      character(len=16) :: bonding_free_atom = "uhf"
         !! `properties.bonding_analysis.free_atom`
      integer, allocatable :: bonding_atom_charges(:)
         !! `properties.bonding_analysis.atom_charges`
      character(len=64) :: bonding_minimal_basis = "aambs"
         !! The free-atom minimal basis the bonding analysis projects on
      real(dp) :: bonding_threshold = 1.0_dp
         !! kcal/mol; pairs weaker than this are counted rather than printed.
      integer :: bonding_max_sweeps = 2000
         !! Sweep limit for the quasi-atomic orientation
      type(cube_config_t) :: bonding_cube
         !! Quasi-atomic orbitals to write as cube files; nothing by default.
      logical :: bonding_molden = .false.
         !! Write the core and quasi-atomic orbitals to one Molden file.

      type(pcm_config_t) :: pcm
         !! The polarizable continuum, when one was asked for. Read by the CPU
         !! backend only.

      type(mcscf_config_t) :: mcscf
         !! The active space, when a multiconfigurational method is being run.
         !! Read by the CPU backend only; cuEST has no CI.

      type(excited_config_t) :: excited
         !! Linear-response excited states, when a deck asked for any. Read by
         !! the CPU backend only; cuEST has no response solver, and asking for
         !! one there is refused by name rather than answered with a ground
         !! state.

      character(len=32) :: functional = ""
         !! Exchange-correlation functional; empty means Hartree-Fock
      logical :: spherical = .true.
         !! Pure (spherical) vs Cartesian angular functions
      logical :: verbose = .false.
         !! Print the SCF iteration table
      logical :: stability = .false.
         !! Run the wavefunction stability analysis once the SCF converges.
         !! Only the cenzontle backend acts on it; the others leave it alone.
      real(dp) :: stability_tol = 1.0e-6_dp
      integer :: stability_max_iter = 100
         !! Where the stability analysis' eigensolve stops and how long it may
         !! take. See `mqc_calculation_defaults` for why the tolerance is
         !! looser than the response solve's.
      logical :: second_order = .false.
         !! Converge the closed-shell SCF by trust-region Newton on the orbital
         !! rotations once DIIS has got it close. Set by `keywords.scf.
         !! second_order` or by `keywords.scf.accelerator: soscf`, which are
         !! the same request. Only the cenzontle backend acts on it; the GPU
         !! driver refuses it by name rather than ignoring it.
      real(dp) :: soscf_start = 1.0e-2_dp
         !! The commutator at which that switch happens.
      logical :: gdm = .false.
         !! Finish the closed-shell SCF by geometric direct minimisation once
         !! DIIS has got it close. Set by `keywords.scf.gdm` or by
         !! `keywords.scf.accelerator: gdm`. Only the cenzontle backend acts
         !! on it here; the others refuse it by name.
      real(dp) :: gdm_start = 1.0e-1_dp
         !! The commutator at which that switch happens.
      real(dp) :: gdm_max_rotation = 0.2_dp
         !! Largest element of one step's rotation, radians.
      real(dp) :: hessian_response_tol = 1.0e-9_dp
      integer :: hessian_response_max_iter = 50
      integer :: hessian_response_batch = 12
         !! The analytic Hessian's coupled-perturbed solve; copied from the
         !! options, whose defaults are the ones that count.
      integer :: hessian_method = HESSIAN_METHOD_ANALYTIC
         !! `HESSIAN_METHOD_*`. Anything but `_ANALYTIC` makes the backend
         !! decline every analytic Hessian, so the caller differences instead.
      character(len=32) :: accelerator = "diis"
         !! `keywords.scf.accelerator`: 'diis' (the default), 'adiis',
         !! 'ediis' or 'soscf'. The energy-based pair runs only while the
         !! error is large and hands over to DIIS, so naming one chooses a
         !! different opening, not a different endgame. 'soscf' is the other
         !! way round: DIIS opens and Newton finishes.
      character(len=32) :: convergence_metric = "standard"
         !! See `mqc_scf_convergence`.
      character(len=32) :: guess = "auto"
         !! Initial guess: 'core', 'gwh', 'sac', 'sad', 'sap', 'basis_set_projection',
         !! or 'auto'. 'auto' lets the backend pick -- the CPU path resolves it
         !! to 'sad' and cuEST to 'gwh'; an explicit spelling wins over both.
      logical :: guess_set = .false.
         !! The deck named it. `run_czt_mcscf` starts from 'gwh' where it did not.
      type(guess_step_t), allocatable :: guess_steps(:)
         !! The basis ladder for 'basis_set_projection', one entry per
         !! preliminary SCF in order. The target basis is `basis_set` and is not
         !! repeated, so STO-3G then 6-31G then cc-pVTZ is two steps.
         !!
         !! Only the cenzontle backend acts on it; the cuEST path refuses the
         !! guess rather than silently running a different one.
      integer :: device_rank = 0
         !! Node-local MPI rank; decides which GPU this rank binds to
      logical :: unrestricted = .false.
         !! Force UHF/UKS even for a closed shell
      logical :: restricted_open = .false.
         !! ROHF/ROKS for an open shell; the CPU backend only

      logical :: allow_crap_scf = .false.
         !! Keep a non-converged SCF instead of failing the fragment. Same
         !! meaning and same default as the xTB path.
      integer :: max_iter = 100
      real(dp) :: energy_tol = 1.0e-8_dp
      real(dp) :: density_tol = 1.0e-6_dp
      real(dp) :: grad_tol = 0.0_dp
         !! Commutator threshold; zero derives `sqrt(energy_tol)`.
      real(dp) :: level_shift = 0.0_dp
         !! Hartree added to the virtual block before each diagonalisation, and
         !! tapered to zero before the SCF exits. See `scf_config_t`.
      real(dp) :: linear_dependence = 0.0_dp
         !! Overlap eigenvalues at or below this are dropped as linearly
         !! dependent. Zero means the orthogonaliser's own cutoff. See
         !! `scf_config_t`.
      logical :: use_diis = .true.
      integer :: diis_size = 8
      logical :: incremental_fock = .true.
         !! Build from the density change rather than the density. See
         !! `scf_config_t`; false forces a full build every iteration.

      integer :: radial_points = 75    !! XC grid radial points per atom
      integer :: angular_points = 302  !! XC grid Lebedev order
   end type cuest_scf_settings_t

contains

   subroutine apply_properties_settings(settings, properties)
      !! Hand a backend the post-SCF properties the deck asked for
      !!
      !! `fukui_population`, `fukui_guess`, `charges_scheme` and
      !! `bond_order_scheme` are allocatable
      !! and stay guarded: an unset one must not overwrite what a backend
      !! already has.
      type(cuest_scf_settings_t), intent(inout) :: settings
      type(properties_config_t), intent(in) :: properties

      settings%bonding_analysis = properties%bonding_analysis
      settings%bonding_threshold = properties%bonding_threshold
      settings%bonding_energy = properties%bonding_energy
      settings%bonding_no_sharing = properties%bonding_no_sharing
      settings%bonding_adaptation_split = properties%bonding_adaptation_split
      settings%bonding_no_sharing_ci = properties%bonding_no_sharing_ci
      settings%bonding_free_atom = properties%bonding_free_atom
      if (allocated(properties%bonding_atom_charges)) then
         settings%bonding_atom_charges = properties%bonding_atom_charges
      end if
      settings%bonding_minimal_basis = properties%bonding_minimal_basis
      settings%bonding_restrict_localization = properties%bonding_restrict_localization
      settings%bonding_max_sweeps = properties%bonding_max_sweeps
      settings%bonding_cube = properties%bonding_cube
      settings%bonding_molden = properties%bonding_molden
      if (allocated(properties%fukui_population)) then
         settings%fukui_population = properties%fukui_population
      end if
      if (allocated(properties%fukui_guess)) then
         settings%fukui_guess = properties%fukui_guess
      end if
      settings%fukui_scf = properties%fukui_scf
      settings%spin_spin_coupling = properties%spin_spin_coupling
      settings%electric_field_gradient = properties%electric_field_gradient
      settings%spin_spin_terms = properties%spin_spin_terms
      settings%spin_spin_terms_named = properties%spin_spin_terms_named
      settings%polarizability = properties%polarizability
      if (allocated(properties%charges_scheme)) then
         settings%charges_scheme = properties%charges_scheme
      end if
      if (allocated(properties%bond_order_scheme)) then
         settings%bond_order_scheme = properties%bond_order_scheme
      end if
      settings%raman = properties%raman
      settings%raman_method = properties%raman_method
      settings%nmr_shielding = properties%nmr_shielding
      if (allocated(properties%nmr_probes)) settings%nmr_probes = properties%nmr_probes
      settings%natural_orbitals = properties%natural_orbitals
      settings%intrinsic_orbitals = properties%intrinsic_orbitals
      settings%intrinsic_exponent = properties%intrinsic_exponent
      settings%properties_density = properties%density
   end subroutine apply_properties_settings

   subroutine apply_scf_settings(settings, options)
      !! Hand a backend everything the SCF half of a method decided
      !!
      !! **`backend` is not copied here.** Parsing its name can fail, so the
      !! caller calls `parse_backend_name` itself and reports the error.
      type(cuest_scf_settings_t), intent(inout) :: settings
      class(scf_options_t), intent(in) :: options

      settings%basis_set = options%basis_set
      settings%ecp_set = options%ecp_set
      settings%relativistic = options%relativistic
      settings%aux_basis_set = options%aux_basis_set
      settings%aux_basis_named = options%aux_basis_named
      settings%cartesian = options%cartesian
      settings%spherical = options%spherical
      settings%density_fitting = options%density_fitting
      settings%cosx = options%cosx
      settings%cosx_grid = options%cosx_grid
      settings%cosx_final_grid = options%cosx_final_grid
      settings%freeze_core = options%freeze_core
      settings%n_frozen_core = options%n_frozen_core
      settings%corr_aux_basis_set = options%corr_aux_basis_set
      settings%local = options%local
      settings%unrestricted = options%unrestricted
      settings%restricted_open = options%restricted_open
      settings%guess = options%guess
      settings%guess_set = options%guess_set
      if (allocated(options%guess_steps)) settings%guess_steps = options%guess_steps
      settings%max_iter = options%max_iter
      settings%allow_crap_scf = options%allow_crap_scf
      settings%energy_tol = options%energy_tol
      settings%density_tol = options%density_tol
      settings%grad_tol = options%grad_tol
      settings%level_shift = options%level_shift
      settings%linear_dependence = options%linear_dependence
      settings%use_diis = options%use_diis
      settings%diis_size = options%diis_size
      settings%incremental_fock = options%incremental_fock
      settings%accelerator = options%accelerator
      settings%convergence_metric = options%convergence_metric
      settings%verbose = options%verbose
      settings%device_rank = options%device_rank
      settings%pcm = options%pcm
      settings%stability = options%stability
      settings%stability_tol = options%stability_tol
      settings%stability_max_iter = options%stability_max_iter
      settings%second_order = options%second_order
      settings%soscf_start = options%soscf_start
      settings%gdm = options%gdm
      settings%gdm_start = options%gdm_start
      settings%gdm_max_rotation = options%gdm_max_rotation
      settings%hessian_response_tol = options%hessian_response_tol
      settings%hessian_response_max_iter = options%hessian_response_max_iter
      settings%hessian_response_batch = options%hessian_response_batch
      settings%hessian_method = options%hessian_method
      settings%excited = options%excited
   end subroutine apply_scf_settings

   subroutine parse_backend_name(name, kind, error)
      !! A deck's backend name to one of BACKEND_*
      !!
      !! Accepts 'auto', 'cuest' (or 'gpu') and 'libcint' (or 'cpu'), in any
      !! case. An unknown name is refused rather than treated as 'auto'.
      use mqc_error, only: error_t, ERROR_VALIDATION
      character(len=*), intent(in) :: name
      integer, intent(out) :: kind
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: lower
      integer :: i

      lower = trim(adjustl(name))
      do i = 1, len(lower)
         if (lower(i:i) >= "A" .and. lower(i:i) <= "Z") then
            lower(i:i) = achar(iachar(lower(i:i)) + 32)
         end if
      end do

      kind = BACKEND_AUTO
      select case (lower)
      case ("", "auto")
         kind = BACKEND_AUTO
      case ("cuest", "gpu")
         kind = BACKEND_CUEST
      case ("libcint", "cpu")
         kind = BACKEND_CZT
      case ("terco")
         kind = BACKEND_TERCO
      case default
         call error%set(ERROR_VALIDATION, "unknown backend '"//lower//"'; expected "// &
                        "'auto', 'cuest' (or 'gpu'), 'libcint' (or 'cpu'), or 'terco'")
      end select
   end subroutine parse_backend_name

   pure function method_runs_on_cuest(method_type) result(offloadable)
      !! Whether cuEST has an implementation of this method
      !!
      !! An allow-list: Hartree-Fock and Kohn-Sham are the two, so a method
      !! added later is refused on the GPU until someone writes it there.
      !! Everything beyond the SCF -- MP2, coupled cluster, MCSCF -- and the
      !! semi-empirical methods are CPU-only.
      use mqc_method_types, only: METHOD_TYPE_HF, METHOD_TYPE_DFT
      integer, intent(in) :: method_type
      logical :: offloadable

      offloadable = (method_type == METHOD_TYPE_HF .or. &
                     method_type == METHOD_TYPE_DFT)
   end function method_runs_on_cuest

   pure function pt2_is_fitted(settings) result(fitted)
      !! Whether a double hybrid's perturbative term is density-fitted
      !!
      !! It is when the deck named a set to fit it with, and exact otherwise.
      !! The energy and everything differentiated from it have to agree, so
      !! each asks here.
      type(cuest_scf_settings_t), intent(in) :: settings
      logical :: fitted

      fitted = settings%aux_basis_named .or. len_trim(settings%corr_aux_basis_set) > 0
   end function pt2_is_fitted

   pure function correlation_fitting_set(settings) result(name)
      !! The basis the correlation is fitted in, blank when there is none
      !!
      !! `keywords.correlation.aux_basis` when it was given, `model.aux_basis`,
      !! the reference's, when it was not.
      type(cuest_scf_settings_t), intent(in) :: settings
      character(len=:), allocatable :: name

      name = trim(settings%aux_basis_set)
      if (len_trim(settings%corr_aux_basis_set) > 0) name = trim(settings%corr_aux_basis_set)
   end function correlation_fitting_set

end module mqc_cuest_iface
