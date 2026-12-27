!! One place where a `physical_fragment_t` becomes a terco calculation
module mqc_terco_driver
   !! mqc builds the molecule and basis on the CPU, in libcint's packing, and
   !! terco runs every SCF iteration, the RI-MP2 and the continuum on the
   !! device. Nothing comes back until a step has finished, so this module
   !! marshals rather than drives: there is no iteration here to interleave
   !! with.
   !!
   !! One terco context is opened per fragment and can run more than one SCF.
   !! A later state changes only the charge and multiplicity and keeps the
   !! bases, the fit, the settings and the cavity, so several electron counts
   !! at one geometry are several states of one session rather than several
   !! sessions.
   !!
   !! Densities come back in the AO order and normalisation of the
   !! `czt_molecule_t` built here, so the population analyses run on them with
   !! the code the CPU backend uses.
   use, intrinsic :: iso_c_binding, only: c_int, c_double, c_ptr, c_char, &
                                                                             c_null_ptr, c_null_char, c_loc, c_associated
   use pic_types, only: dp
   use pic_logger, only: logger => global_logger
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_cuest_iface, only: cuest_scf_settings_t
   use mqc_pcm_radii, only: cavity_radius
   use mqc_physical_fragment, only: physical_fragment_t
   use mqc_result_types, only: calculation_result_t, frontier_orbitals, SCF_CONVERGED, &
                               SCF_NOT_CONVERGED, STATE_SPIN_SINGLET, STATE_SPIN_TRIPLET, &
                               STATE_SPIN_UNRESTRICTED, STATE_SPIN_SPIN_FLIP
   use mqc_calculation_defaults, only: HESSIAN_METHOD_ANALYTIC, RAMAN_METHOD_ANALYTIC, &
                                       DEFAULT_RESPONSE_TOL, DEFAULT_RESPONSE_MAX_ITER, &
                                       COUPLING_FC
   use mqc_elements, only: element_number_to_symbol
   use mqc_xc_spec, only: xc_spec_t, xc_spec_from_name
   use mqc_czt_integrals, only: czt_molecule_t, build_czt_molecule
   use mqc_czt_ao, only: max_ao_l
   use mqc_czt_bridge, only: core_orbital_count, run_czt_bonding_analysis, run_czt_atomic_charges, &
                             print_polarizability_report
   use mqc_czt_tddft_properties, only: excited_properties_t, log_property_table
   use mqc_czt_nmr, only: print_shielding_report
   use mqc_czt_spin_coupling, only: print_coupling_report
   use mqc_nmr_isotopes, only: nmr_isotope, reduced_to_si, reduced_to_hertz, ISOTOPE_LABEL_LEN
   use mqc_physical_constants, only: HARTREE_TO_EV
   use mqc_czt_bonding, only: bonding_analysis_kind, BONDING_GMS_QUAO
   use libcint_fortran, only: LIBCINT_NCTR_OF, LIBCINT_NPRIM_OF, LIBCINT_PTR_COEFF
   use mqc_czt_atomic_guess, only: parse_guess_name, build_atomic_guess
   use mqc_czt_rhf, only: SCF_GUESS_CORE, SCF_GUESS_GWH, SCF_GUESS_SAC, SCF_GUESS_SAD, &
                          SCF_GUESS_SAP, SCF_GUESS_MINAO
   use mqc_czt_bond_orders, only: scheme_bond_orders, bond_order_heading, &
                                  mayer_valences, print_mayer_report
   use mqc_czt_fukui, only: fukui_result_t, fukui_from_states, print_fukui_report
   use mqc_scf_common, only: build_density_spin
   use trc_c_interfaces, only: trc_create, trc_destroy, trc_set_molecule, trc_set_elements, &
                               trc_set_basis_libcint, &
                               trc_set_aux_libcint, trc_set_method, trc_set_convergence, &
                               trc_set_screening, trc_set_incremental, trc_set_guess, &
                               trc_set_verbose, trc_set_rimp2, trc_set_nlc_grid, trc_set_pcm, &
                               trc_run_scf, trc_run_rimp2, trc_nao, trc_energy, trc_iterations, &
                               trc_converged, trc_density, trc_mo_energies, trc_rimp2_energy, &
                               trc_mo_coefficients, &
                               trc_pcm_energy, trc_max_angular_momentum, trc_cart_order, &
                               trc_set_df, trc_set_jkfit_libcint, trc_run_gradient, trc_gradient, &
                               trc_set_charge, trc_set_unrestricted, trc_set_level_shift, &
                               trc_set_pcm_radii, trc_abi_version, trc_functional_info, &
                               trc_functional_list, trc_nmo, trc_mo_occupations, trc_message, &
                               trc_select_device, trc_set_gdm, &
                               trc_set_rccsd, trc_set_rccsd_convergence, trc_run_rccsd, &
                               trc_rccsd_energy, trc_rccsd_energy_parts, &
                               trc_check_rccsd_gradient, trc_check_rimp2_gradient, &
                               trc_set_tddft, trc_set_tddft_convergence, &
                               trc_set_tddft_missed_root_iterations, trc_check_tddft, &
                               trc_run_tddft, trc_tddft_nroots, trc_tddft_energies, &
                               trc_tddft_character, trc_tddft_window_open, &
                               trc_tddft_spins, trc_tddft_spin_squares, &
                               trc_tddft_character_spins, &
                               trc_run_polarizability, trc_polarizability, &
                               trc_check_nmr, trc_run_nmr, trc_nmr_shieldings, &
                               trc_check_spin_coupling, trc_run_spin_coupling, &
                               trc_spin_coupling_matrices, trc_spin_coupling_isotopes, &
                               trc_check_field_derivatives, trc_run_field_derivatives, &
                               trc_dipole_derivatives, trc_polarizability_derivatives, &
                               trc_set_hessian_method, trc_run_hessian, trc_hessian, &
                               TRC_HESSIAN_ANALYTIC, &
                               TRC_ABI_MAJOR, TRC_ABI_MINOR, &
                               TRC_OK, TRC_ERR_NOCONV, TRC_ERR_UNSUPPORTED, &
                               TRC_GUESS_CORE, TRC_GUESS_GWH, TRC_GUESS_SAD, TRC_GUESS_GIVEN, &
                               TRC_GUESS_SAP
   implicit none
   private

   public :: run_terco_scf
   public :: select_device

   integer, parameter :: MSG_LEN = 512   !! terco's message buffer
   integer, parameter :: AUX_BLOCK = 256
      !! Auxiliary functions per three-index block while terco builds the
      !! correlation integrals. The energy does not depend on it.

   real(dp), parameter :: CC_GRADIENT_ENERGY_TOL = 1.0e-10_dp
      !! The loosest change in the RI-CCSD correlation energy the iteration
      !! may stop at when a gradient follows it, hartree. The CPU backend's
      !! number.
   real(dp), parameter :: CC_GRADIENT_AMPLITUDE_RATIO = 100.0_dp
      !! The largest amplitude change allowed, over the energy threshold, when
      !! a gradient follows. terco solves the Lambda equations to it too.

   real(dp), parameter :: DH_WEIGHT_AGREEMENT = 1.0e-12_dp
      !! How far terco's double-hybrid PT2 weights may sit from mqc's own
      !! table. Both are typed-in constants, so anything above rounding is a
      !! functional the two tables define differently.

   integer, parameter :: MISSED_ROOT_ITERATIONS = 24
      !! Davidson cycles in which terco still iterates a candidate root its
      !! guesses may have missed. terco's default is none, which is faster and
      !! returned formaldehyde/6-31+G's fourth root in place of its third.
   integer, parameter :: DIPOLE_LMAX = 2
      !! The highest angular momentum of terco's dipole integrals, whatever
      !! its two-electron kernels were built for

   real(dp), parameter :: HESSIAN_COMMUTATOR_GATE = 1.0e-8_dp
      !! The loosest commutator norm the SCF may stop at when terco's analytic
      !! Hessian follows it
   ! terco continues an SCF that stopped above 1e-7, which replaces the state
   ! the energy and gradient were read from, and the dipole and polarizability
   ! derivatives are first order in the density's error.
   real(dp), parameter :: ISOTOPE_AGREEMENT = 1.0e-6_dp
      !! How far a coupling in hertz from terco's isotope table may sit from
      !! the one mqc's table gives the same reduced coupling, relative
   real(dp), parameter :: SMALLEST_COUPLING = 1.0_dp
      !! Hertz. Below it that comparison is absolute, not relative.

   integer(c_int), parameter :: TDDFT_SINGLETS = 1
      !! `trc_set_tddft`'s `singlet`: the singlets of a closed shell, or the
      !! roots of an unrestricted reference, which has no manifolds
   integer(c_int), parameter :: TDDFT_TRIPLETS = 0   !! The triplets of a closed shell
   integer(c_int), parameter :: TDDFT_BOTH = 2
      !! Both manifolds of a closed shell, `nroots` of each, merged by energy
   integer(c_int), parameter :: TDDFT_SPIN_FLIP = -2
      !! Collinear spin-flip TDA, alpha to beta, out of a high-spin reference
   integer(c_int), parameter :: ROOT_SINGLET = 1         !! `trc_tddft_spins`: a singlet
   integer(c_int), parameter :: ROOT_TRIPLET = 3         !! a triplet
   integer(c_int), parameter :: ROOT_UNRESTRICTED = -1   !! a root of an unrestricted reference
   integer(c_int), parameter :: ROOT_SPIN_FLIP = -2      !! a spin-flip root
   integer(c_int), parameter :: ORBITAL_ALPHA = 1
      !! `trc_tddft_character_spins`: an alpha orbital. 0 is a closed shell's.
   integer(c_int), parameter :: ORBITAL_BETA = 2   !! and a beta one

   integer(c_int), parameter :: FUNCTIONAL_RUNNABLE = 1
      !! `trc_functional_info` flag: terco can run this functional today
   integer(c_int), parameter :: FUNCTIONAL_RANGE_SEPARATED = 4
      !! `trc_functional_info` flag: the exact exchange is attenuated
   integer(c_int), parameter :: FUNCTIONAL_VV10 = 8
      !! `trc_functional_info` flag: VV10 non-local correlation
   integer(c_int), parameter :: FUNCTIONAL_META_GGA = 16
      !! `trc_functional_info` flag: depends on the kinetic energy density
   integer(c_int), parameter :: FUNCTIONAL_DOUBLE_HYBRID = 32
      !! `trc_functional_info` flag: an RI-MP2 term is part of the functional

   logical, save :: device_selected = .false.
      !! Whether this process has chosen its GPU. terco binds a device for the
      !! whole process and only before its first context, so it is chosen
      !! once, by the first fragment this rank runs.

   type :: terco_session_t
      !! One terco context and the CPU-side molecule it was built from
      type(c_ptr) :: handle = c_null_ptr
      type(czt_molecule_t) :: mol
         !! The orbital basis, in the AO order of every density terco returns.
      character(len=8), allocatable :: symbols(:)
      integer :: nao = 0
      real(dp) :: c_os = 0.0_dp
         !! A double hybrid's weight on opposite-spin RI-MP2, zero otherwise.
      real(dp) :: c_ss = 0.0_dp
         !! A double hybrid's weight on same-spin RI-MP2, zero otherwise.
      logical :: double_hybrid = .false.
      integer(c_int) :: functional_flags = 0
         !! `trc_functional_info`'s flags, zero for Hartree-Fock
      logical :: unrestricted = .false.
         !! Every state runs unrestricted, the closed shells included.
      logical :: needs_rimp2 = .false.
         !! RI-MP2 runs after every SCF: method `ri-mp2`, or a double hybrid.
      logical :: needs_rccsd = .false.
         !! RI-CCSD runs after the SCF, with (T) when the method asked for it.
      logical :: wants_triples = .false.
         !! The method was `ri-ccsd(t)`: a result without (T) is a failure.
      logical :: wants_gradient = .false.
         !! A nuclear gradient follows the energy. Set before the session is
         !! opened, because coupled cluster converges further for one.
      logical :: wants_hessian = .false.
         !! terco's analytic Hessian follows the gradient. Set before the
         !! session is opened, because the SCF converges further for one.
      logical :: wants_dipole_derivatives = .false.
         !! The dipole derivatives follow the Hessian: terco said before the
         !! SCF that it has them for this reference.
      logical :: spin_flip = .false.
         !! The excited states are spin-flip ones: no transition moments, and
         !! `<S^2>` in their place.
      integer :: n_frozen = 0
         !! Frozen core orbitals of the correlated step, zero without one
   contains
      procedure :: close => session_close
      procedure :: message => session_message
   end type terco_session_t

   type :: terco_state_t
      !! One converged (or kept) SCF, and what was run on top of it
      real(dp) :: energy_scf = 0.0_dp
         !! The SCF energy, hartree, the continuum's dielectric term included.
      real(dp) :: e_os = 0.0_dp
         !! Unscaled opposite-spin RI-MP2, zero unless the session needs it.
      real(dp) :: e_ss = 0.0_dp
         !! Unscaled same-spin RI-MP2, zero unless the session needs it.
      real(dp) :: c_os = 0.0_dp   !! The double hybrid's weight on `e_os`, zero otherwise
      real(dp) :: c_ss = 0.0_dp   !! The double hybrid's weight on `e_ss`, zero otherwise
      real(dp) :: e_cc_mp2 = 0.0_dp
         !! RI-MP2 correlation energy of the coupled-cluster run's first
         !! iteration, zero unless the session ran RI-CCSD.
      real(dp) :: e_ccsd = 0.0_dp      !! RI-CCSD correlation energy, hartree
      real(dp) :: e_cc_singles = 0.0_dp   !! Its `t1 t1` part
      real(dp) :: e_cc_doubles = 0.0_dp   !! and what `t2` alone gives
      real(dp) :: e_triples = 0.0_dp   !! The (T) correction, zero unless it ran
      real(dp) :: t1_diagnostic = 0.0_dp
      integer :: cc_iterations = 0
      real(dp) :: e_diel = 0.0_dp      !! The continuum's dielectric energy
      real(dp) :: q_surface = 0.0_dp   !! Total surface charge of the continuum
      integer :: iterations = 0
      logical :: converged = .false.
      integer :: nspin = 1
      real(dp), allocatable :: density(:, :, :)
         !! (nao, nao, nspin). Restricted holds the total, unrestricted alpha
         !! then beta.
      real(dp), allocatable :: mo_energies(:, :)   !! (nao, nspin), hartree
      real(dp), allocatable :: orbitals(:, :, :)   !! (nao, nao, nspin), columns are orbitals
      real(dp), allocatable :: occupations(:, :)   !! (nmo, nspin)
   contains
      procedure :: total => state_total
   end type terco_state_t

contains

   subroutine run_terco_scf(settings, fragment, result, want_gradient, want_hessian)
      !! Run one fragment through terco, on the device
      !!
      !! `want_hessian` asks for terco's analytic Hessian. `result%has_hessian`
      !! says whether it came: false with no error means terco declined it and
      !! the caller differences gradients, as for the CPU backend.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      type(calculation_result_t), intent(inout) :: result
      logical, intent(in), optional :: want_gradient
      logical, intent(in), optional :: want_hessian

      type(terco_session_t) :: session
      type(terco_state_t) :: state
      type(error_t) :: error
      character(len=128) :: line

      if (present(want_gradient)) session%wants_gradient = want_gradient
      ! Any other keywords.hessian.method differences gradients or energies,
      ! and the caller does that.
      if (present(want_hessian)) then
         session%wants_hessian = want_hessian .and. &
                                 settings%hessian_method == HESSIAN_METHOD_ANALYTIC
      end if

      call open_session(settings, fragment, session, error)
      ! A Hessian is the gradient's derivative, analytic or differenced, so
      ! what has no gradient here has no Hessian either, whoever asked.
      if (.not. error%has_error() .and. (session%wants_gradient .or. session%wants_hessian)) then
         call refuse_gradient(settings, fragment, session, error)
      end if
      if (.not. error%has_error() .and. settings%excited%enabled) then
         call set_excited_states(settings, fragment, session, error)
      end if
      if (.not. error%has_error() .and. settings%polarizability) then
         call refuse_polarizability(settings, fragment, session, error)
      end if
      if (.not. error%has_error() .and. settings%nmr_shielding) then
         call refuse_shieldings(session, error)
      end if
      if (.not. error%has_error() .and. settings%spin_spin_coupling) then
         call refuse_spin_coupling(fragment, session, error)
         ! The request is for all four terms unless it names fewer, and a
         ! section that holds one must not be read as their sum.
         if (.not. error%has_error() .and. .not. settings%spin_spin_terms_named) then
            call logger%warning("  terco computes the Fermi-contact term of a spin-spin "// &
                                "coupling alone: the spin-dipole and the two spin-orbit "// &
                                "terms are not in these couplings. The CPU backend has "// &
                                'all four; "terms": ["fermi_contact"] asks for this one.')
         end if
      end if
      if (.not. error%has_error() .and. (session%wants_hessian .or. settings%raman)) then
         call set_hessian(settings, session, error)
      end if
      if (.not. error%has_error()) then
         call set_guess(session, settings%guess, fragment%charge, fragment%multiplicity, error)
      end if
      if (.not. error%has_error()) then
         call run_state(settings, session, fragment%charge, fragment%multiplicity, &
                        settings%allow_crap_scf, state, error)
      end if
      if (error%has_error()) then
         call refuse(result, "backend 'terco': "//error%get_message())
         call session%close()
         return
      end if

      result%scf_iterations = state%iterations
      ! Reported either way, so a fragmented run lists the fragments an
      ! allow_crap_scf run kept unconverged.
      result%scf_status = merge(SCF_CONVERGED, SCF_NOT_CONVERGED, state%converged)
      result%energy%scf = state%energy_scf
      if (settings%run_cc) then
         ! The two parts of the energy functional, split as the CPU backend
         ! splits them, so the record reads the same from either.
         result%energy%cc%singles = state%e_cc_singles
         result%energy%cc%doubles = state%e_cc_doubles
         result%energy%cc%triples = state%e_triples
         write (line, "(a,f18.12)") "    E(RI-MP2 corr)   ", state%e_cc_mp2
         call logger%info(trim(line))
         write (line, "(a,f18.12)") "    E(singles)       ", state%e_cc_singles
         call logger%info(trim(line))
         write (line, "(a,f18.12)") "    E(doubles)       ", state%e_cc_doubles
         call logger%info(trim(line))
         write (line, "(a,f18.12,a,i0,a)") "    E(RI-CCSD corr)  ", state%e_ccsd, &
            "   (", state%cc_iterations, " iterations)"
         call logger%info(trim(line))
         if (settings%cc_triples) then
            write (line, "(a,f18.12)") "    E(T)             ", state%e_triples
            call logger%info(trim(line))
         end if
         write (line, "(a,f10.6)") "    T1 diagnostic    ", state%t1_diagnostic
         call logger%info(trim(line))
      else if (settings%run_mp2) then
         result%energy%mp2%ss = state%e_ss
         result%energy%mp2%os = state%e_os
         result%energy%mp2%ss_scale = settings%scs_ss
         result%energy%mp2%os_scale = settings%scs_os
         call result%energy%mp2%check_stability()
      else if (session%double_hybrid) then
         ! Scaled and kept beside the SCF, as the CPU backend stores it.
         result%energy%dh_pt2 = state%c_os*state%e_os + state%c_ss*state%e_ss
      end if
      result%has_energy = .true.

      if (.not. state%converged) then
         call logger%warning("backend 'terco': the SCF did not converge in the "// &
                             "iterations allowed; keeping the last iterate because "// &
                             "'allow_crap_scf' is set.")
      end if
      if (settings%pcm%enabled) then
         write (line, "(a,f18.10,a,f9.4)") "    continuum: E_diel = ", state%e_diel, &
            "   total surface charge ", state%q_surface
         call logger%info(trim(line))
      end if

      if (session%wants_gradient) then
         call run_gradient(session, result, error)
         if (error%has_error()) then
            call refuse(result, "backend 'terco': "//error%get_message())
            call session%close()
            return
         end if
      end if
      if (session%wants_hessian) then
         call run_hessian(settings, session, result, error)
         if (error%has_error()) then
            call refuse(result, "backend 'terco': "//error%get_message())
            call session%close()
            return
         end if
      end if

      call report_frontier(state, result)
      ! Before the Fukui ions, whose SCFs replace the one these respond from.
      if (settings%excited%enabled) then
         call run_excited_states(fragment, session, state, result, error)
         if (error%has_error()) then
            call refuse(result, "backend 'terco': "//error%get_message())
            call session%close()
            return
         end if
      end if
      if (settings%polarizability) call run_polarizability(session, result)
      if (settings%nmr_shielding) call run_shieldings(session, result)
      if (settings%spin_spin_coupling) call run_spin_coupling(fragment, session, result)
      call analyse_density(settings, fragment, session, state, result)
      ! The device converged the orbitals; the analysis of them runs on the CPU,
      ! by the code the CPU backend uses, in the same AO basis.
      if (bonding_analysis_kind(settings%bonding_analysis) == BONDING_GMS_QUAO) then
         call run_czt_bonding_analysis(settings, session%mol, fragment, session%symbols, &
                                       state%orbitals(:, 1:size(state%occupations, 1), 1), &
                                       nint(sum(session%mol%charges)) - fragment%charge, result)
      end if
      if (allocated(settings%fukui_population)) then
         call run_fukui(settings, fragment, session, state, result)
      end if

      call session%close()
   end subroutine run_terco_scf

   subroutine open_session(settings, fragment, session, error)
      !! Everything that does not depend on the electron count, set up once
      !!
      !! Refuses, before anything reaches the device, every request terco
      !! would answer with something other than what the deck asked for.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      type(terco_session_t), intent(inout) :: session
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: functional_name
      integer(c_int) :: rc, nao_c, nbas_c, eri_lmax, df_lmax, df_lmax_aux, major, minor
      integer(c_int), allocatable :: bas_c(:, :)
      integer :: iatom, l_max
      real(dp) :: gate

      ! A library whose ABI is not the one the declarations were compiled from
      ! would read every argument this module passes by the wrong layout.
      rc = trc_abi_version(major, minor)
      if (major /= TRC_ABI_MAJOR .or. minor < TRC_ABI_MINOR) then
         call error%set(ERROR_VALIDATION, "the linked libterco has ABI "// &
                        int_text(int(major))//"."//int_text(int(minor))//", and this "// &
                        "build was compiled against "//int_text(int(TRC_ABI_MAJOR))//"."// &
                        int_text(int(TRC_ABI_MINOR))//". Rebuild one against the other.")
         return
      end if

      call select_device(settings%device_rank)

      call refuse_unsupported(settings, error)
      if (error%has_error()) return

      if (settings%restricted_open) then
         call error%set(ERROR_VALIDATION, "model.restricted_open asks for a "// &
                        "restricted open-shell reference, which this bridge does "// &
                        "not forward to terco. Refused rather than run unrestricted "// &
                        "without saying so. Use the CPU backend.")
         return
      end if

      ! The CPU backend gives a ghost centre a full cavity sphere, as PySCF
      ! does, and terco gives it none. Which is right is not settled, so a
      ! ghosted fragment under a continuum is refused rather than answered
      ! differently by the two backends.
      if (settings%pcm%enabled .and. any(fragment%ghost_mask())) then
         call error%set(ERROR_VALIDATION, "this fragment has ghost atoms -- a "// &
                        "counterpoise term -- under keywords.pcm, and the cavity "// &
                        "around a ghost centre differs between backends: the CPU "// &
                        "backend gives it a sphere and terco does not. Ask for "// &
                        "backend 'libcint', or drop the continuum or counterpoise.")
         return
      end if

      functional_name = trim(adjustl(settings%functional))
      if (len(functional_name) > 0) then
         call describe_functional(functional_name, session, error)
         if (error%has_error()) return
      end if

      ! A double hybrid's perturbative term is RI-MP2 on top of the SCF, so it
      ! needs the auxiliary basis a plain RI-MP2 does.
      session%needs_rimp2 = settings%run_mp2 .or. session%double_hybrid
      session%needs_rccsd = settings%run_cc
      session%wants_triples = settings%run_cc .and. settings%cc_triples
      if (len_trim(settings%corr_aux_basis_set) > 0 .and. &
          trim(settings%corr_aux_basis_set) /= trim(settings%aux_basis_set)) then
         call error%set(ERROR_VALIDATION, "keywords.correlation.aux_basis: terco fits the "// &
                        "correlation with model.aux_basis only. Name the set there, or ask "// &
                        "for backend 'libcint'.")
         return
      end if
      if (session%double_hybrid .and. .not. settings%aux_basis_named) then
         call error%set(ERROR_VALIDATION, "'"//functional_name//"' is a double hybrid, "// &
                        "and terco evaluates its perturbative term by RI-MP2 only. Name "// &
                        "a correlation-fitting basis in model.aux_basis, or ask for "// &
                        "backend 'libcint' to compute it exactly.")
         return
      end if

      ! ---- the molecule, in libcint's packing ------------------------------
      allocate (session%symbols(fragment%n_atoms))
      do iatom = 1, fragment%n_atoms
         session%symbols(iatom) = element_number_to_symbol(fragment%element_numbers(iatom))
      end do
      call build_czt_molecule(fragment%element_numbers, session%symbols, &
                              fragment%coordinates, settings%basis_set, session%mol, error, &
                              ghost=fragment%ghost_mask(), &
                              force_cartesian=settings%cartesian, &
                              ecp_name=settings%ecp_set)
      if (error%has_error()) return

      ! terco's basis entry reads orbital shells only; an ECP row handed to it
      ! would be taken for a basis shell with a nonsense angular momentum.
      if (session%mol%necpbas > 0) then
         call error%set(ERROR_VALIDATION, "an effective core potential was asked for, "// &
                        "which terco does not read. Ask for backend 'libcint', or drop "// &
                        "'model.ecp'.")
         return
      end if

      ! Angular momentum against the linked build's own ceiling.
      rc = trc_max_angular_momentum(eri_lmax, df_lmax, df_lmax_aux)
      l_max = max_ao_l(session%mol)
      if (l_max > int(eri_lmax)) then
         call error%set(ERROR_VALIDATION, "this basis carries angular momentum "// &
                        int_text(l_max)//", and the linked terco was built with "// &
                        "four-centre kernels up to "//int_text(int(eri_lmax))//". Rebuild "// &
                        "terco with a higher TERCO_LMAX, ask for backend 'libcint', or "// &
                        "choose a smaller basis.")
         return
      end if
      ! A Cartesian AO-indexed array crosses in libcint's within-shell order.
      ! A terco compiled for GAMESS order would hand back densities whose d
      ! blocks are silently permuted. Spherical shells are libcint's order
      ! whatever that setting.
      if (session%mol%cartesian .and. l_max >= 2 .and. trc_cart_order() /= 0) then
         call error%set(ERROR_VALIDATION, "the linked terco was compiled with a "// &
                        "non-libcint Cartesian order (TRC_CART_ORDER), so its d-shell "// &
                        "densities would not line up with this basis. Rebuild terco "// &
                        "with the default order.")
         return
      end if

      ! ---- one context, set up in steps --------------------------------------
      rc = trc_create(session%handle)
      if (rc /= TRC_OK) then
         call error%set(ERROR_VALIDATION, "could not create a terco context (status "// &
                        status_text(rc)//")")
         return
      end if
      call set_state_molecule(session, fragment%charge, fragment%multiplicity, error)
      if (error%has_error()) return
      call segment_general_contractions(session%mol%bas, session%mol%nbas, bas_c, nbas_c)
      ! terco's polarizability takes Cartesian shells only. Up to p the two
      ! forms are the same functions in the same order, so such a basis goes
      ! over as Cartesian for one.
      rc = trc_set_basis_libcint(session%handle, int(session%mol%atm, c_int), &
                                 int(session%mol%natm, c_int), bas_c, nbas_c, &
                                 real(session%mol%env, c_double), &
                                 int(size(session%mol%env), c_int), &
                                 merge(1_c_int, cartesian_flag(session%mol), &
                                       settings%polarizability .and. l_max < 2))
      if (rc /= TRC_OK) then
         call set_terco_error(session, rc, "the basis was refused", error)
         return
      end if
      rc = trc_nao(session%handle, nao_c)
      if (rc /= TRC_OK .or. int(nao_c) /= session%mol%nao) then
         call error%set(ERROR_VALIDATION, "terco and the CPU path disagree about the "// &
                        "size of this basis. That is a bug in the adapter, not in the deck.")
         return
      end if
      session%nao = int(nao_c)

      ! An unknown functional comes back as TRC_ERR_UNSUPPORTED with terco's
      ! own list in the message, so there is no second list to keep here.
      rc = trc_set_method(session%handle, c_string(functional_name), &
                          int(settings%grid_level, c_int))
      if (rc /= TRC_OK) then
         call set_terco_error(session, rc, "the method was refused", error)
         return
      end if
      if (settings%nlc_grid_level >= 0) then
         rc = trc_set_nlc_grid(session%handle, int(settings%nlc_grid_level, c_int))
         if (rc /= TRC_OK) then
            call set_terco_error(session, rc, "the VV10 grid level was refused", error)
            return
         end if
      end if

      gate = commutator_gate(settings)
      if (session%wants_hessian) gate = min(gate, HESSIAN_COMMUTATOR_GATE)
      rc = trc_set_convergence(session%handle, real(settings%energy_tol, c_double), &
                               real(gate, c_double), &
                               int(settings%max_iter, c_int), int(settings%diis_size, c_int))
      if (rc == TRC_OK) rc = trc_set_screening(session%handle, &
                                               real(settings%screening_tolerance, c_double))
      if (rc == TRC_OK) rc = trc_set_incremental(session%handle, &
                                                 int(merge(1, 0, settings%incremental_fock), c_int))
      if (rc == TRC_OK) rc = trc_set_verbose(session%handle, &
                                             int(merge(1, 0, settings%verbose), c_int))
      session%unrestricted = settings%unrestricted
      if (rc == TRC_OK) rc = trc_set_unrestricted(session%handle, &
                                                  int(merge(1, 0, settings%unrestricted), c_int))
      ! terco applies a level shift only until DIIS takes over. It moves the
      ! path, not the converged state.
      if (rc == TRC_OK) rc = trc_set_level_shift(session%handle, &
                                                 real(settings%level_shift, c_double))
      ! terco's own geometric direct minimisation, with this program's two
      ! thresholds, whose defaults are terco's. It runs restricted and
      ! unrestricted alike there, which the CPU backend's does not.
      if (rc == TRC_OK .and. asks_for_gdm(settings)) then
         rc = trc_set_gdm(session%handle, 1_c_int, real(settings%gdm_start, c_double), &
                          real(settings%gdm_max_rotation, c_double))
      end if
      if (rc /= TRC_OK) then
         call set_terco_error(session, rc, "a setting was refused", error)
         return
      end if

      ! The cavity belongs to the geometry and stays set for every state this
      ! session runs, so a difference of two states is a difference of two
      ! solvated energies.
      if (settings%pcm%enabled) then
         call set_continuum(settings, fragment, session, error)
         if (error%has_error()) return
      end if

      if (settings%density_fitting) then
         call set_fitting_basis(settings, fragment, session, error)
         if (error%has_error()) return
      end if

      if (session%needs_rimp2 .or. session%needs_rccsd) then
         call set_correlation_basis(settings, fragment, session, error)
      end if
   end subroutine open_session

   subroutine set_fitting_basis(settings, fragment, session, error)
      !! Density-fitted J and K, over the deck's auxiliary basis
      !!
      !! The same `model.aux_basis` the CPU backend fits with, built the same
      !! way, in the orbital basis's Cartesian or spherical form.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      type(terco_session_t), intent(inout) :: session
      type(error_t), intent(inout) :: error

      type(czt_molecule_t) :: aux
      integer(c_int), allocatable :: aux_bas_c(:, :)
      integer(c_int) :: naux_bas_c, rc

      ! terco fits J and K for a closed shell only; an open shell would run
      ! exact or not at all, and neither is what the deck asked for.
      if (fragment%multiplicity /= 1 .or. settings%unrestricted) then
         call error%set(ERROR_VALIDATION, "keywords.scf.density_fitting on an "// &
                        "unrestricted reference: terco fits J and K for a restricted "// &
                        "closed shell only. Drop the fitting, or ask for backend 'libcint'.")
         return
      end if
      call build_czt_molecule(fragment%element_numbers, session%symbols, &
                              fragment%coordinates, trim(settings%aux_basis_set), aux, error, &
                              ghost=fragment%ghost_mask(), &
                              force_cartesian=settings%cartesian)
      if (error%has_error()) return
      call segment_general_contractions(aux%bas, aux%nbas, aux_bas_c, naux_bas_c)
      rc = trc_set_jkfit_libcint(session%handle, int(aux%atm, c_int), int(aux%natm, c_int), &
                                 aux_bas_c, naux_bas_c, real(aux%env, c_double), &
                                 int(size(aux%env), c_int), cartesian_flag(aux))
      call aux%destroy()
      ! A fitted build is a full build every iteration, so terco refuses it
      ! beside incremental building rather than ignoring one of the two.
      if (rc == TRC_OK) rc = trc_set_df(session%handle, 1_c_int)
      if (rc == TRC_OK) rc = trc_set_incremental(session%handle, 0_c_int)
      if (rc /= TRC_OK) call set_terco_error(session, rc, "the fitting basis '"// &
                                             trim(settings%aux_basis_set)//"' was refused", error)
   end subroutine set_fitting_basis

   subroutine set_continuum(settings, fragment, session, error)
      !! The continuum, over the CPU backend's own cavity radii
      !!
      !! terco's own table is modified Bondi, with hydrogen at 1.10 Angstrom;
      !! mqc's is Bondi's, hydrogen at 1.20. Handing over the final radii makes
      !! the two backends build one cavity rather than two.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      type(terco_session_t), intent(inout) :: session
      type(error_t), intent(inout) :: error

      real(c_double), allocatable, target :: radii(:)
      real(dp) :: radius
      integer(c_int) :: rc
      integer :: iatom

      allocate (radii(fragment%n_atoms))
      do iatom = 1, fragment%n_atoms
         call cavity_radius(fragment%element_numbers(iatom), settings%pcm%radii_scale, &
                            radius, error)
         if (error%has_error()) return
         radii(iatom) = real(radius, c_double)
      end do
      rc = trc_set_pcm(session%handle, c_string(trim(settings%pcm%method)), &
                       real(settings%pcm%dielectric, c_double), &
                       int(settings%pcm%angular_points, c_int), &
                       real(settings%pcm%radii_scale, c_double))
      if (rc == TRC_OK) rc = trc_set_pcm_radii(session%handle, int(fragment%n_atoms, c_int), &
                                               c_loc(radii))
      if (rc /= TRC_OK) call set_terco_error(session, rc, "the continuum was refused", error)
   end subroutine set_continuum

   subroutine describe_functional(name, session, error)
      !! What terco knows about a functional, before anything is built
      !!
      !! A double hybrid's PT2 weights come from terco's table and are checked
      !! against mqc's, which the CPU backend would apply to the same deck.
      character(len=*), intent(in) :: name
      type(terco_session_t), intent(inout) :: session
      type(error_t), intent(inout) :: error

      integer(c_int) :: rc, flags, needed
      real(c_double) :: exx, c_os, c_ss
      character(kind=c_char), allocatable :: list_c(:)
      character(len=:), allocatable :: list
      type(xc_spec_t) :: spec
      type(error_t) :: spec_error
      integer :: i

      rc = trc_functional_info(c_string(name), flags, exx, c_os, c_ss)
      if (rc /= TRC_OK .or. iand(flags, FUNCTIONAL_RUNNABLE) == 0) then
         list = ""
         allocate (list_c(1))
         rc = trc_functional_list(list_c, 0_c_int, needed)
         deallocate (list_c)
         allocate (list_c(max(needed, 1_c_int)))
         if (trc_functional_list(list_c, needed, needed) == TRC_OK) then
            do i = 1, size(list_c)
               if (list_c(i) == c_null_char) exit
               list = list//list_c(i)
            end do
         end if
         call error%set(ERROR_VALIDATION, "terco cannot run the functional '"//name// &
                        "'. It runs: "//list//". Ask for backend 'libcint', which goes "// &
                        "through libxc.")
         return
      end if

      session%functional_flags = flags
      session%double_hybrid = iand(flags, FUNCTIONAL_DOUBLE_HYBRID) /= 0
      if (.not. session%double_hybrid) return
      session%c_os = real(c_os, dp)
      session%c_ss = real(c_ss, dp)
      call xc_spec_from_name(name, spec, spec_error)
      if (spec_error%has_error()) return
      if (abs(session%c_os - spec%pt2_fraction) > DH_WEIGHT_AGREEMENT .or. &
          abs(session%c_ss - spec%pt2_fraction) > DH_WEIGHT_AGREEMENT) then
         call error%set(ERROR_VALIDATION, "terco and mqc weight the perturbative term "// &
                        "of '"//name//"' differently, so the two backends would report "// &
                        "different energies for it. That is a bug in one functional "// &
                        "table, not in the deck.")
      end if
   end subroutine describe_functional

   subroutine refuse_gradient(settings, fragment, session, error)
      !! What terco's analytic gradient does not cover
      !!
      !! Refused rather than returned without the missing term: a gradient
      !! short of its correlation or solvent part is converged, plausible and
      !! wrong, and an optimiser steps on it.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      type(terco_session_t), intent(in) :: session
      type(error_t), intent(inout) :: error

      if (session%needs_rccsd) then
         call refuse_rccsd_gradient(settings, fragment, session, error)
      else if (session%needs_rimp2) then
         call refuse_rimp2_gradient(settings, fragment, session, error)
      else if (settings%pcm%enabled) then
         call error%set(ERROR_VALIDATION, "a gradient was asked for under keywords.pcm, "// &
                        "and terco has no continuum gradient. Ask for backend 'cuest', "// &
                        "or request an energy.")
      end if
   end subroutine refuse_gradient

   subroutine refuse_rimp2_gradient(settings, fragment, session, error)
      !! What the RI-MP2 and double-hybrid gradients do not cover, before the SCF
      !!
      !! As `refuse_rccsd_gradient`: the deck's own words for what the deck
      !! can change, and terco's for the rest, such as a functional it has no
      !! response kernel for.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      type(terco_session_t), intent(in) :: session
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: reason, instead
      integer(c_int) :: rc

      ! What to do instead is said only where it is true: the CPU backend has
      ! the unrestricted RI-MP2 gradient and none of the others.
      reason = ""
      instead = "Request an energy, or change that."
      if (fragment%multiplicity /= 1 .or. settings%unrestricted) then
         reason = "an open-shell or unrestricted reference"
         if (settings%run_mp2) instead = "Ask for backend 'libcint', or request an energy."
      else if (settings%pcm%enabled) then
         reason = "a continuum (keywords.pcm)"
      else if (settings%run_mp2 .and. (settings%scs_ss /= 1.0_dp .or. &
                                       settings%scs_os /= 1.0_dp)) then
         ! terco differentiates the energy it holds, which is the unscaled
         ! one: the scaling is applied to the two parts on this side.
         reason = "spin-component scaling, which terco's gradient does not carry"
      else if (session%n_frozen >= occupied_count(session, fragment)) then
         reason = "every occupied orbital frozen (keywords.correlation)"
      end if
      if (len(reason) > 0) then
         call error%set(ERROR_VALIDATION, "the RI-MP2 and double-hybrid gradients run "// &
                        "on terco for a closed-shell reference in vacuum, and not with "// &
                        reason//". "//instead)
         return
      end if

      rc = trc_check_rimp2_gradient(session%handle)
      if (rc /= TRC_OK) call set_terco_error(session, rc, "the RI-MP2 gradient was refused", &
                                             error)
   end subroutine refuse_rimp2_gradient

   subroutine refuse_rccsd_gradient(settings, fragment, session, error)
      !! What the RI-CCSD and RI-CCSD(T) gradients do not cover, before the SCF
      !!
      !! What the deck can change is named in the deck's own words. terco is
      !! asked for the rest, such as an angular momentum its derivative
      !! kernels stop below. What only a finished run knows, a degeneracy or
      !! too little memory, comes back from the gradient itself.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      type(terco_session_t), intent(in) :: session
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: reason
      integer :: n_occupied
      integer(c_int) :: rc

      n_occupied = occupied_count(session, fragment)
      reason = ""
      if (fragment%multiplicity /= 1 .or. settings%unrestricted) then
         reason = "an open-shell or unrestricted reference"
      else if (settings%density_fitting) then
         reason = "a density-fitted reference (keywords.scf.density_fitting)"
      else if (settings%pcm%enabled) then
         reason = "a continuum (keywords.pcm)"
      else if (session%n_frozen >= n_occupied) then
         reason = "every occupied orbital frozen (keywords.correlation)"
      end if
      if (len(reason) > 0) then
         call error%set(ERROR_VALIDATION, "the RI-CCSD and RI-CCSD(T) gradients are "// &
                        "implemented for a closed-shell Hartree-Fock reference with exact "// &
                        "integrals, in vacuum, and not with "//reason//". Request an "// &
                        "energy, or change that.")
         return
      end if

      rc = trc_check_rccsd_gradient(session%handle)
      if (rc /= TRC_OK) call set_terco_error(session, rc, "the RI-CCSD gradient was refused", &
                                             error)
   end subroutine refuse_rccsd_gradient

   subroutine run_gradient(session, result, error)
      !! terco's analytic nuclear gradient of the state just converged
      !!
      !! Of the energy terco holds: the SCF's, or the total once RI-MP2, a
      !! double hybrid's perturbative term, RI-CCSD or RI-CCSD(T) has run,
      !! which is the total `result%energy` carries.
      !!
      !! `(3, n_atoms)` in hartree per bohr, in the fragment's atom order, caps
      !! included, as the CPU backend returns it. One rank: terco refuses more.
      type(terco_session_t), intent(inout) :: session
      type(calculation_result_t), intent(inout) :: result
      type(error_t), intent(inout) :: error

      real(c_double), allocatable :: gradient(:, :)
      integer(c_int) :: rc

      rc = trc_run_gradient(session%handle)
      if (rc /= TRC_OK) then
         call set_terco_error(session, rc, "the gradient failed", error)
         return
      end if
      allocate (gradient(3, session%mol%natm))
      rc = trc_gradient(session%handle, gradient)
      if (rc /= TRC_OK) then
         call set_terco_error(session, rc, "the gradient could not be read", error)
         return
      end if
      result%gradient = real(gradient, dp)
      result%has_gradient = .true.
   end subroutine run_gradient

   subroutine set_excited_states(settings, fragment, session, error)
      !! Hand `keywords.excited_states` to terco, or refuse it, before the SCF
      !!
      !! What the deck can change is named in the deck's own words. terco is
      !! asked for the rest: the functional, whose kernel it may not have, and
      !! the angular momentum its transition dipoles stop at.
      !!
      !! `max_subspace` and `batch` size the CPU backend's own solver and have
      !! no counterpart; neither moves a root.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      type(terco_session_t), intent(inout) :: session
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: reason
      integer(c_int) :: rc, singlet
      integer :: n_pairs, n_alpha, n_beta
      logical :: open_shell, occupations_ok

      open_shell = fragment%multiplicity /= 1 .or. settings%unrestricted
      call terco_spin_manifold(trim(settings%excited%method), trim(settings%excited%spin), &
                               settings%excited%spin_set, open_shell, singlet, reason)
      session%spin_flip = singlet == TDDFT_SPIN_FLIP
      if (session%wants_gradient) then
         ! After an excited-state run terco's gradient is the excited state's.
         reason = "a gradient, which would be asked of the ground state and "// &
                  "answered for an excited one"
      else if (settings%run_mp2 .or. settings%run_cc) then
         reason = "a reference followed by a correlated method, whose excited states "// &
                  "would be an EOM treatment rather than a linear response of the SCF"
      else if (settings%pcm%enabled) then
         reason = "a continuum (keywords.pcm), whose response to a transition density "// &
                  "terco does not have"
      else if (fragment%n_caps > 0) then
         reason = "hydrogen caps on the fragment, whose response has nowhere to be "// &
                  "redistributed to"
      else if (trim(settings%excited%spin_orbit) /= "none") then
         reason = "spin-orbit coupling (keywords.excited_states.spin_orbit)"
      end if
      if (len(reason) > 0) then
         call error%set(ERROR_VALIDATION, "keywords.excited_states runs on terco for "// &
                        "the TDA and RPA roots of a Hartree-Fock or Kohn-Sham reference, "// &
                        "and spin-flip TDA out of a high-spin one, in vacuum, and not "// &
                        "with "//reason//". Ask for backend 'libcint', or change that.")
         return
      end if
      ! Spin-flip needs an alpha electron to move into an orbital beta leaves
      ! empty: a triplet or higher.
      if (session%spin_flip .and. fragment%multiplicity < 3) then
         call error%set(ERROR_VALIDATION, "keywords.excited_states.method 'sf-tda' "// &
                        "flips an alpha electron of a high-spin reference, and this one "// &
                        "has multiplicity "//int_text(fragment%multiplicity)//". Set "// &
                        "molecular_multiplicity to 3 (or higher) to reach the states one "// &
                        "flip below it.")
         return
      end if

      call spin_occupations(nint(sum(session%mol%charges)) - fragment%charge, &
                            fragment%multiplicity, n_alpha, n_beta, occupations_ok)
      if (.not. occupations_ok) then
         call error%set(ERROR_VALIDATION, "a multiplicity of "// &
                        int_text(fragment%multiplicity)//" cannot be built at charge "// &
                        int_text(fragment%charge)//".")
         return
      end if
      if (session%spin_flip) then
         n_pairs = n_alpha*(session%nao - n_beta)
      else if (open_shell) then
         n_pairs = n_alpha*(session%nao - n_alpha) + n_beta*(session%nao - n_beta)
      else
         n_pairs = n_alpha*(session%nao - n_alpha)
      end if
      if (settings%excited%n_states > n_pairs) then
         call error%set(ERROR_VALIDATION, "keywords.excited_states asked for "// &
                        int_text(settings%excited%n_states)//" roots, but this reference "// &
                        "has only "//int_text(n_pairs)//" single excitations to build "// &
                        "them from.")
         return
      end if
      if (settings%excited%max_subspace > 0) then
         call logger%warning("  keywords.excited_states.max_subspace has no terco "// &
                             "counterpart and is ignored; it sizes the solver, not the roots")
      end if

      rc = trc_set_tddft(session%handle, int(settings%excited%n_states, c_int), &
                         int(merge(1, 0, trim(settings%excited%method) /= "rpa"), c_int), &
                         singlet, 1_c_int, 1_c_int)
      if (rc == TRC_OK) then
         rc = trc_set_tddft_convergence(session%handle, &
                                        real(settings%excited%tolerance, c_double), &
                                        int(settings%excited%max_iter, c_int), &
                                        0.0_c_double, 0_c_int, 0_c_int)
      end if
      if (rc == TRC_OK) then
         rc = trc_set_tddft_missed_root_iterations(session%handle, &
                                                   int(MISSED_ROOT_ITERATIONS, c_int))
      end if
      if (rc == TRC_OK) rc = trc_check_tddft(session%handle, 0_c_int)
      if (rc /= TRC_OK) then
         call set_terco_error(session, rc, "keywords.excited_states was refused", error)
      end if
   end subroutine set_excited_states

   subroutine terco_spin_manifold(method, spin, spin_set, open_shell, singlet, reason)
      !! `keywords.excited_states` as terco's `singlet` argument
      !!
      !! The one place the two spellings meet. `reason` is empty where terco
      !! has what was asked. `both` is `n_states` roots of each manifold in
      !! one list ordered by energy, on either backend.
      character(len=*), intent(in) :: method
      character(len=*), intent(in) :: spin
      logical, intent(in) :: spin_set   !! The deck named `spin`, rather than leaving its default
      logical, intent(in) :: open_shell
      integer(c_int), intent(out) :: singlet
      character(len=:), allocatable, intent(out) :: reason

      singlet = TDDFT_SINGLETS
      reason = ""
      if (method == "sf-tda") then
         singlet = TDDFT_SPIN_FLIP
         if (spin_set) then
            reason = "keywords.excited_states.spin '"//spin//"' beside method 'sf-tda', "// &
                     "whose roots are not chosen by spin: each comes back with its "// &
                     "<S^2>. Remove the key"
         end if
      else if (method /= "tda" .and. method /= "rpa") then
         reason = "keywords.excited_states.method '"//method//"'"
      else if (open_shell) then
         ! `spin_set` and not the value: `singlet` is the field's default, and
         ! a deck that named no manifold gets the one spectrum there is.
         if (spin_set) then
            reason = "keywords.excited_states.spin '"//spin//"' over an unrestricted "// &
                     "reference, whose roots are not spin eigenstates and so are "// &
                     "neither singlets nor triplets. Remove the key to get the "// &
                     "unrestricted spectrum"
         end if
      else
         select case (spin)
         case ("singlet")
            singlet = TDDFT_SINGLETS
         case ("triplet")
            singlet = TDDFT_TRIPLETS
         case ("both")
            singlet = TDDFT_BOTH
         case default
            reason = "keywords.excited_states.spin '"//spin//"'"
         end select
      end if
   end subroutine terco_spin_manifold

   subroutine run_excited_states(fragment, session, state, result, error)
      !! The roots `set_excited_states` asked for, on the SCF just converged
      !!
      !! terco normalises to `X.X - Y.Y = 1` where the CPU backend has one half,
      !! and carries the other factor in its transition dipole, so the dipoles
      !! and strengths it returns are the CPU backend's up to a root's phase.
      !! They are measured from the coordinate origin, which a transition
      !! density of zero charge does not see. The velocity gauge and the natural
      !! transition orbitals terco does not have; both stay unallocated, which
      !! leaves them out of the output.
      !!
      !! A spin-flip root has `<S^2>` and no transition moment, as on the CPU
      !! backend: between the reference and a state one unit of `M_S` below it
      !! the dipole vanishes by spin.
      type(physical_fragment_t), intent(in) :: fragment
      type(terco_session_t), intent(inout) :: session
      type(terco_state_t), intent(in) :: state
      type(calculation_result_t), intent(inout) :: result
      type(error_t), intent(inout) :: error

      real(c_double), allocatable :: omega(:), strength(:), y_norm(:), dipole(:, :), weight(:)
      real(c_double), allocatable :: spin_square(:)
      integer(c_int), allocatable :: hole(:), particle(:), root_spin(:)
      integer(c_int), allocatable :: hole_spin(:), particle_spin(:)
      integer(c_int) :: rc, n_roots, n_open
      type(excited_properties_t) :: props
      character(len=128) :: line
      integer :: k, n_alpha, n_beta, n_hole, n_particle
      logical :: occupations_ok, mislabelled

      rc = trc_run_tddft(session%handle)
      if (rc /= TRC_OK) then
         call set_terco_error(session, rc, "the excited-state solve failed", error)
         return
      end if
      rc = trc_tddft_nroots(session%handle, n_roots)
      if (rc == TRC_OK) then
         allocate (omega(n_roots), strength(n_roots), y_norm(n_roots), dipole(3, n_roots))
         allocate (weight(n_roots), hole(n_roots), particle(n_roots), root_spin(n_roots))
         allocate (hole_spin(n_roots), particle_spin(n_roots))
         rc = trc_tddft_energies(session%handle, n_roots, omega, strength, y_norm, dipole)
      end if
      if (rc == TRC_OK) rc = trc_tddft_character(session%handle, n_roots, hole, particle, weight)
      if (rc == TRC_OK) then
         rc = trc_tddft_character_spins(session%handle, n_roots, hole_spin, particle_spin)
      end if
      if (rc == TRC_OK) rc = trc_tddft_spins(session%handle, n_roots, root_spin)
      if (rc == TRC_OK .and. session%spin_flip) then
         allocate (spin_square(n_roots))
         rc = trc_tddft_spin_squares(session%handle, n_roots, spin_square)
      end if
      if (rc == TRC_OK) rc = trc_tddft_window_open(session%handle, n_open)
      if (rc /= TRC_OK) then
         call set_terco_error(session, rc, "the excited states could not be read", error)
         return
      end if
      if (n_open > 0) then
         call logger%warning("  the search for a missed root ended with "// &
                             int_text(int(n_open))//" candidate(s) open: every root "// &
                             "below is converged, and one lower than the last of them "// &
                             "may be missing. Ask for more keywords.excited_states.n_states.")
      end if

      allocate (result%state_spin(n_roots))
      do k = 1, n_roots
         select case (root_spin(k))
         case (ROOT_SINGLET)
            result%state_spin(k) = STATE_SPIN_SINGLET
         case (ROOT_TRIPLET)
            result%state_spin(k) = STATE_SPIN_TRIPLET
         case (ROOT_UNRESTRICTED)
            result%state_spin(k) = STATE_SPIN_UNRESTRICTED
         case (ROOT_SPIN_FLIP)
            result%state_spin(k) = STATE_SPIN_SPIN_FLIP
         case default
            call error%set(ERROR_VALIDATION, "terco labelled root "//int_text(k)// &
                           " with the spin code "//int_text(int(root_spin(k)))// &
                           ", which this bridge does not know. That is a bug in the "// &
                           "adapter, not in the deck.")
            return
         end select
      end do
      ! A spin-flip run that came back labelled anything else would be stored
      ! without the `<S^2>` that is the only thing saying what each root is,
      ! and a spin-flip root in any other run with a strength it does not have.
      if (session%spin_flip) then
         mislabelled = .not. all(root_spin == ROOT_SPIN_FLIP)
      else
         mislabelled = any(root_spin == ROOT_SPIN_FLIP)
      end if
      if (mislabelled) then
         call error%set(ERROR_VALIDATION, "terco's roots are not the kind that was "// &
                        "asked for: spin-flip and other roots came back mixed. That is "// &
                        "a bug in the adapter, not in the deck.")
         return
      end if

      result%excitation_energies = real(omega, dp)
      result%excited_total_energies = state%energy_scf + result%excitation_energies
      if (session%spin_flip) then
         result%excited_spin_square = real(spin_square, dp)
      else
         result%oscillator_strengths = real(strength, dp)
         result%transition_dipoles = real(dipole, dp)
         result%transition_dipole_origin = [0.0_dp, 0.0_dp, 0.0_dp]
      end if
      result%has_excited_states = .true.

      call spin_occupations(nint(sum(session%mol%charges)) - fragment%charge, &
                            fragment%multiplicity, n_alpha, n_beta, occupations_ok)
      call logger%info("   state          spin       hartree           eV          "// &
                       "|Y|^2   leading pair, its share of the root")
      do k = 1, n_roots
         ! terco counts the hole down from the highest occupied orbital of its
         ! spin and the particle up from the lowest empty one of its own.
         n_hole = merge(n_beta, n_alpha, hole_spin(k) == ORBITAL_BETA)
         n_particle = merge(n_beta, n_alpha, particle_spin(k) == ORBITAL_BETA)
         write (line, "(a,i4,a14,f16.9,f13.4,f15.9,3x,a,a,a,a,f6.3,a)") "   ", k, &
            spin_label(result%state_spin(k)), omega(k), omega(k)*HARTREE_TO_EV, y_norm(k), &
            orbital_label(n_hole + 1 - int(hole(k)), hole_spin(k)), " -> ", &
            orbital_label(n_particle + int(particle(k)), particle_spin(k)), " (", &
            weight(k), ")"
         call logger%info(trim(line))
      end do
      if (session%spin_flip) then
         call logger%info("   state     <S^2>   (0 a singlet, 2 a triplet, between them "// &
                          "a mixture)")
         do k = 1, n_roots
            write (line, "(a,i4,f10.4)") "   ", k, spin_square(k)
            call logger%info(trim(line))
         end do
         return
      end if
      props%total_energy = result%excited_total_energies
      props%f_length = result%oscillator_strengths
      props%transition_dipole = result%transition_dipoles
      props%origin_name = "the coordinate origin"
      call log_property_table(props, result%excitation_energies, result%state_spin)
      call props%destroy()
   end subroutine run_excited_states

   pure function spin_label(state_spin) result(label)
      !! A `STATE_SPIN_*` code as the word the output file uses
      integer, intent(in) :: state_spin
      character(len=:), allocatable :: label

      select case (state_spin)
      case (STATE_SPIN_SINGLET)
         label = "singlet"
      case (STATE_SPIN_TRIPLET)
         label = "triplet"
      case (STATE_SPIN_UNRESTRICTED)
         label = "unrestricted"
      case (STATE_SPIN_SPIN_FLIP)
         label = "spin-flip"
      case default
         label = "unknown"
      end select
   end function spin_label

   pure function orbital_label(index, orbital_spin) result(label)
      !! An orbital number, 1-based, with `a` or `b` when its spin is named
      integer, intent(in) :: index
      integer(c_int), intent(in) :: orbital_spin
         !! `trc_tddft_character_spins`' code: 1 alpha, 2 beta, 0 a closed shell's
      character(len=:), allocatable :: label

      select case (orbital_spin)
      case (ORBITAL_ALPHA)
         label = int_text(index)//"a"
      case (ORBITAL_BETA)
         label = int_text(index)//"b"
      case default
         label = int_text(index)
      end select
   end function orbital_label

   subroutine refuse_polarizability(settings, fragment, session, error)
      !! What terco's static polarizability does not cover, before the SCF
      !!
      !! terco has no check to ask, as `trc_check_tddft` is for the excited
      !! states, and names these only once the SCF is paid for.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      type(terco_session_t), intent(in) :: session
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: reason

      reason = ""
      if (settings%run_mp2 .or. settings%run_cc .or. session%double_hybrid) then
         reason = "a correlated polarizability needs that method's own response"
      else if (settings%density_fitting) then
         reason = "the response is not built from the fitted tensor the reference was "// &
                  "converged with"
      else if (settings%pcm%enabled) then
         reason = "the surface charges respond to the field and that response is not in "// &
                  "the operator"
      else if (session%functional_flags /= 0 .and. &
               (fragment%multiplicity /= 1 .or. settings%unrestricted)) then
         reason = "an unrestricted Kohn-Sham reference needs a spin-resolved kernel"
      else if (iand(session%functional_flags, FUNCTIONAL_RANGE_SEPARATED) /= 0) then
         reason = "a range-separated functional needs a second, attenuated exchange term"
      else if (iand(session%functional_flags, FUNCTIONAL_META_GGA) /= 0) then
         reason = "a meta-GGA functional has no kernel there"
      else if (iand(session%functional_flags, FUNCTIONAL_VV10) /= 0) then
         reason = "VV10 non-local correlation has no kernel there"
      else if (max_ao_l(session%mol) > DIPOLE_LMAX) then
         reason = "this basis carries angular momentum "//int_text(max_ao_l(session%mol))// &
                  ", and its dipole integrals stop at "//int_text(DIPOLE_LMAX)
      else if (max_ao_l(session%mol) > 1 .and. .not. session%mol%cartesian) then
         reason = "this basis has spherical d shells and the response takes Cartesian "// &
                  "ones only. model.cartesian true reads it that way, which is a "// &
                  "slightly larger basis and another energy"
      end if
      if (len(reason) > 0) then
         call error%set(ERROR_VALIDATION, "properties.polarizability runs on terco for "// &
                        "Hartree-Fock and for closed-shell LDA, GGA and global-hybrid "// &
                        "Kohn-Sham, with exact integrals in the gas phase: "//reason// &
                        ". Ask for backend 'libcint', or change that.")
      end if
   end subroutine refuse_polarizability

   subroutine run_polarizability(session, result)
      !! The static polarizability, from the SCF just converged
      !!
      !! A failure is a warning, as on the CPU backend: the energy stands.
      type(terco_session_t), intent(inout) :: session
      type(calculation_result_t), intent(inout) :: result

      real(c_double) :: alpha(3, 3)
      type(error_t) :: alpha_error
      integer(c_int) :: rc

      rc = trc_run_polarizability(session%handle)
      if (rc == TRC_OK) rc = trc_polarizability(session%handle, alpha)
      if (rc /= TRC_OK) then
         call set_terco_error(session, rc, "the response failed", alpha_error)
         call logger%warning("  the polarizability could not be computed: "// &
                             alpha_error%get_message())
         return
      end if
      result%polarizability = real(alpha, dp)
      result%has_polarizability = .true.
      call print_polarizability_report(result%polarizability)
   end subroutine run_polarizability

   subroutine refuse_shieldings(session, error)
      !! What terco's shieldings do not cover, before the SCF
      !!
      !! terco is asked for everything it can know from the settings. A
      !! correlated method it learns of only once that method has run, after
      !! the SCF is paid for, so that one is named here.
      type(terco_session_t), intent(in) :: session
      type(error_t), intent(inout) :: error

      integer(c_int) :: rc

      if (session%needs_rimp2 .or. session%needs_rccsd) then
         call error%set(ERROR_VALIDATION, "properties.nmr runs on terco for closed-shell "// &
                        "Hartree-Fock and Kohn-Sham with exact integrals: a correlated "// &
                        "shielding needs that method's own response to the field.")
         return
      end if
      rc = trc_check_nmr(session%handle)
      if (rc /= TRC_OK) call set_terco_error(session, rc, "properties.nmr was refused", error)
   end subroutine refuse_shieldings

   subroutine run_shieldings(session, result)
      !! The shielding tensors of every atom, from the SCF just converged
      !!
      !! A failure is a warning, as on the CPU backend: the energy stands.
      type(terco_session_t), intent(inout) :: session
      type(calculation_result_t), intent(inout) :: result

      real(c_double), allocatable :: sigma(:, :, :), diamagnetic(:, :, :), paramagnetic(:, :, :)
      real(c_double), allocatable :: isotropic(:), anisotropy(:)
      type(error_t) :: nmr_error
      integer(c_int) :: rc
      integer :: n_atoms

      n_atoms = session%mol%natm
      ! (field, moment, atom): terco's Fortran order and `result%nmr_shielding`'s.
      allocate (sigma(3, 3, n_atoms), diamagnetic(3, 3, n_atoms), paramagnetic(3, 3, n_atoms))
      allocate (isotropic(n_atoms), anisotropy(n_atoms))
      rc = trc_run_nmr(session%handle)
      if (rc == TRC_OK) then
         rc = trc_nmr_shieldings(session%handle, int(n_atoms, c_int), sigma, diamagnetic, &
                                 paramagnetic, isotropic, anisotropy)
      end if
      if (rc /= TRC_OK) then
         call set_terco_error(session, rc, "the response failed", nmr_error)
         call logger%warning("  shieldings could not be computed: "//nmr_error%get_message())
         return
      end if
      result%nmr_shielding = real(sigma, dp)
      result%nmr_diamagnetic = real(diamagnetic, dp)
      result%nmr_paramagnetic = real(paramagnetic, dp)
      call print_shielding_report(result%nmr_shielding, session%symbols)
   end subroutine run_shieldings

   subroutine refuse_spin_coupling(fragment, session, error)
      !! What terco's Fermi-contact couplings do not cover, before the SCF
      !!
      !! As `refuse_shieldings`. Caps and ghosts are refused as the CPU backend
      !! refuses them: the output names an isotope by element, and terco gives
      !! a ghost centre none.
      type(physical_fragment_t), intent(in) :: fragment
      type(terco_session_t), intent(in) :: session
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: why
      integer(c_int) :: rc

      why = ""
      if (session%needs_rimp2 .or. session%needs_rccsd) then
         why = "a correlated coupling needs that method's own response"
      else if (fragment%n_caps > 0 .or. any(fragment%ghost_mask())) then
         why = "capped and ghosted fragments are not handled"
      end if
      if (len(why) > 0) then
         call error%set(ERROR_VALIDATION, "properties.spin_spin_coupling runs on terco "// &
                        "for closed-shell Hartree-Fock and Kohn-Sham with exact "// &
                        "integrals: "//why//".")
         return
      end if
      rc = trc_check_spin_coupling(session%handle)
      if (rc /= TRC_OK) then
         call set_terco_error(session, rc, "properties.spin_spin_coupling was refused", error)
      end if
   end subroutine refuse_spin_coupling

   subroutine run_spin_coupling(fragment, session, result)
      !! The Fermi-contact reduced couplings, from the SCF just converged
      !!
      !! The contact term alone: no spin-dipole and no spin-orbit terms, which
      !! the CPU backend has. terco returns the reduced coupling in 10^19 T^2/J;
      !! `result%spin_spin_coupling` holds it in atomic units, which is what
      !! the writer converts for each pair of isotopes. A failure is a warning,
      !! and a triplet instability of the reference is the usual one.
      type(physical_fragment_t), intent(in) :: fragment
      type(terco_session_t), intent(inout) :: session
      type(calculation_result_t), intent(inout) :: result

      real(c_double), allocatable :: j_hz(:, :), k_si(:, :), g_factor(:)
      integer(c_int), allocatable :: mass(:)
      real(dp), allocatable :: reduced(:, :)
      character(len=ISOTOPE_LABEL_LEN) :: label
      real(dp) :: g_a, g_b, ours, worst
      type(error_t) :: coupling_error
      integer(c_int) :: rc
      integer :: n_atoms, ia, ib

      n_atoms = session%mol%natm
      allocate (j_hz(n_atoms, n_atoms), k_si(n_atoms, n_atoms))
      allocate (mass(n_atoms), g_factor(n_atoms))
      rc = trc_run_spin_coupling(session%handle)
      if (rc == TRC_OK) rc = trc_spin_coupling_matrices(session%handle, j_hz, k_si)
      if (rc == TRC_OK) rc = trc_spin_coupling_isotopes(session%handle, mass, g_factor)
      if (rc /= TRC_OK) then
         call set_terco_error(session, rc, "the response failed", coupling_error)
         call logger%warning("  spin-spin couplings could not be computed: "// &
                             coupling_error%get_message())
         return
      end if
      reduced = real(k_si, dp)/reduced_to_si(1.0_dp)

      ! The output file's hertz are this program's isotopes times the reduced
      ! coupling. Where terco has an isotope for both atoms they have to be
      ! the hertz terco reported, or the two tables name different nuclei.
      worst = 0.0_dp
      do ia = 1, n_atoms
         call nmr_isotope(fragment%element_numbers(ia), label, g_a)
         do ib = ia + 1, n_atoms
            call nmr_isotope(fragment%element_numbers(ib), label, g_b)
            if (g_a == 0.0_dp .or. g_b == 0.0_dp) cycle
            if (g_factor(ia) == 0.0_c_double .or. g_factor(ib) == 0.0_c_double) cycle
            ours = reduced_to_hertz(reduced(ia, ib), g_a, g_b)
            worst = max(worst, abs(ours - real(j_hz(ia, ib), dp))/ &
                        max(abs(ours), SMALLEST_COUPLING))
         end do
      end do
      if (worst > ISOTOPE_AGREEMENT) then
         call logger%warning("  terco's couplings in hertz are not this program's for the "// &
                             "same reduced couplings: the two isotope tables differ. The "// &
                             "hertz below are for this program's isotopes.")
      end if

      call print_coupling_report(reduced, fragment%element_numbers, session%symbols)
      call move_alloc(reduced, result%spin_spin_coupling)
   end subroutine run_spin_coupling

   subroutine set_hessian(settings, session, error)
      !! Ask for terco's analytic Hessian and what comes with it, before the SCF
      !!
      !! terco has no check for the Hessian itself: what it does not cover
      !! comes back from `trc_run_hessian`, after the SCF. The dipole and
      !! polarizability derivatives it can be asked about now.
      !!
      !! Infrared intensities come with the Hessian where terco has the dipole
      !! derivatives, and are left out with a line saying why where it has not.
      !! Raman activities were asked for by name, so there a refusal is an
      !! error.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(terco_session_t), intent(inout) :: session
      type(error_t), intent(inout) :: error

      type(error_t) :: field_error
      integer(c_int) :: rc

      if (settings%raman) then
         if (.not. session%wants_hessian) then
            call error%set(ERROR_VALIDATION, "properties.raman is computed beside "// &
                           "terco's analytic Hessian, and this run differences "// &
                           "gradients or energies instead: keywords.hessian.method "// &
                           "asks for that, and a dispersion correction always does. "// &
                           "Ask for backend 'libcint', or change that.")
            return
         end if
         if (settings%raman_method /= RAMAN_METHOD_ANALYTIC) then
            call error%set(ERROR_VALIDATION, "properties.raman.method asks for the "// &
                           "finite-field or the displaced route, and terco has the "// &
                           "analytic one only. Drop the key, or ask for backend "// &
                           "'libcint'.")
            return
         end if
         if (session%needs_rimp2 .or. session%needs_rccsd) then
            call error%set(ERROR_VALIDATION, "properties.raman runs on terco for "// &
                           "closed-shell Hartree-Fock and Kohn-Sham: a correlated "// &
                           "activity needs that method's own response.")
            return
         end if
      end if

      rc = trc_set_hessian_method(session%handle, TRC_HESSIAN_ANALYTIC)
      if (rc /= TRC_OK) then
         call set_terco_error(session, rc, "the analytic Hessian was refused", error)
         return
      end if
      if (settings%hessian_response_tol /= DEFAULT_RESPONSE_TOL .or. &
          settings%hessian_response_max_iter /= DEFAULT_RESPONSE_MAX_ITER) then
         call logger%warning("  keywords.hessian.response_tolerance and response_max_iter "// &
                             "have no terco counterpart and are ignored; terco converges "// &
                             "its Hessian's response to its own thresholds")
      end if

      ! Of the reference alone, so not beside a correlated Hessian.
      if (session%needs_rimp2 .or. session%needs_rccsd) return
      rc = trc_check_field_derivatives(session%handle, int(merge(1, 0, settings%raman), c_int))
      if (rc == TRC_OK) then
         session%wants_dipole_derivatives = .true.
      else if (settings%raman) then
         call set_terco_error(session, rc, "properties.raman was refused", error)
      else
         call set_terco_error(session, rc, "terco has no dipole derivatives for this "// &
                              "reference", field_error)
         call logger%info("  infrared intensities are left out: "//field_error%get_message())
      end if
   end subroutine set_hessian

   subroutine run_hessian(settings, session, result, error)
      !! terco's analytic Hessian of the state just converged
      !!
      !! `(3 n_atoms, 3 n_atoms)` in hartree per bohr squared, in the fragment's
      !! atom order, caps included, as the CPU backend returns it.
      !!
      !! What terco does not cover is declined, not failed: `has_hessian` stays
      !! false, terco's reason is logged, and the caller differences gradients.
      !! With Raman activities asked for that is an error, since they come
      !! with this Hessian or not at all.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(terco_session_t), intent(inout) :: session
      type(calculation_result_t), intent(inout) :: result
      type(error_t), intent(inout) :: error

      real(c_double), allocatable :: hessian(:, :)
      type(error_t) :: declined
      integer(c_int) :: rc
      integer :: n_coords

      rc = trc_run_hessian(session%handle)
      if (rc == TRC_ERR_UNSUPPORTED) then
         if (settings%raman) then
            call set_terco_error(session, rc, "properties.raman comes with terco's "// &
                                 "analytic Hessian, which was declined", error)
            return
         end if
         call set_terco_error(session, rc, "terco declined the analytic Hessian", declined)
         call logger%info("  "//declined%get_message()//". Gradients are differenced "// &
                          "instead.")
         return
      end if
      if (rc /= TRC_OK) then
         call set_terco_error(session, rc, "the analytic Hessian failed", error)
         return
      end if
      n_coords = 3*session%mol%natm
      allocate (hessian(n_coords, n_coords))
      rc = trc_hessian(session%handle, hessian)
      if (rc /= TRC_OK) then
         call set_terco_error(session, rc, "the Hessian could not be read", error)
         return
      end if
      result%hessian = real(hessian, dp)
      result%has_hessian = .true.

      if (session%wants_dipole_derivatives) then
         call run_field_derivatives(settings, session, result)
      else if (session%needs_rimp2 .or. session%needs_rccsd) then
         call logger%info("  infrared intensities are left out: terco's dipole "// &
                          "derivatives are the reference's, and this Hessian is a "// &
                          "correlated method's.")
      end if
   end subroutine run_hessian

   subroutine run_field_derivatives(settings, session, result)
      !! Dipole derivatives, and the polarizability's when Raman was asked
      !!
      !! `(3, 3 n_atoms)` in atomic units and `(6, 3 n_atoms)` in bohr squared,
      !! components xx, yy, zz, xy, xz, yz: terco's layouts and the result's.
      !! The vibrational analysis projects them on the normal modes.
      !!
      !! A failure is a warning, as on the CPU backend: the frequencies do not
      !! depend on it. Failed polarizability derivatives leave the dipole ones.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(terco_session_t), intent(inout) :: session
      type(calculation_result_t), intent(inout) :: result

      real(c_double), allocatable :: dipole_derivatives(:, :), alpha_derivatives(:, :)
      real(c_double) :: alpha(3, 3)
      type(error_t) :: field_error
      integer(c_int) :: rc
      integer :: n_coords
      logical :: with_raman

      n_coords = 3*session%mol%natm
      allocate (dipole_derivatives(3, n_coords))
      with_raman = settings%raman
      rc = trc_run_field_derivatives(session%handle, int(merge(1, 0, with_raman), c_int))
      if (rc == TRC_OK .and. with_raman) then
         allocate (alpha_derivatives(6, n_coords))
         rc = trc_polarizability_derivatives(session%handle, alpha_derivatives)
         if (rc == TRC_OK) rc = trc_polarizability(session%handle, alpha)
      end if
      if (rc /= TRC_OK .and. with_raman) then
         ! The dipole derivatives are asked for again alone: they need fewer
         ! response solves and do not have to fail with the rest.
         call set_terco_error(session, rc, "the response failed", field_error)
         call logger%warning("  Raman activities could not be computed: "// &
                             field_error%get_message())
         call field_error%clear()
         with_raman = .false.
         rc = trc_run_field_derivatives(session%handle, 0_c_int)
      end if
      if (rc == TRC_OK) rc = trc_dipole_derivatives(session%handle, dipole_derivatives)
      if (rc /= TRC_OK) then
         call set_terco_error(session, rc, "the response failed", field_error)
         call logger%warning("  infrared intensities could not be computed: "// &
                             field_error%get_message())
         return
      end if
      result%dipole_derivatives = real(dipole_derivatives, dp)
      result%has_dipole_derivatives = .true.
      if (with_raman) then
         result%polarizability_derivatives = real(alpha_derivatives, dp)
         result%polarizability = real(alpha, dp)
         result%has_polarizability = .true.
      end if
   end subroutine run_field_derivatives

   pure function occupied_count(session, fragment) result(n_occupied)
      !! Doubly occupied orbitals of a closed shell
      type(terco_session_t), intent(in) :: session
      type(physical_fragment_t), intent(in) :: fragment
      integer :: n_occupied

      n_occupied = (nint(sum(session%mol%charges)) - fragment%charge)/2
   end function occupied_count

   subroutine select_device(node_rank)
      !! Spread this node's ranks over its GPUs, once per process
      !!
      !! One fragment per rank runs on a single-rank context, which terco
      !! would otherwise put on device 0 for every rank. `node_rank` is the
      !! node-local rank, so the device is `mod(node_rank, devices)`. A launcher
      !! that already gives each rank one GPU (srun --gpus-per-task) leaves one
      !! device visible, and every rank takes it.
      integer, intent(in) :: node_rank

      integer(c_int) :: rc, device

      if (device_selected) return
      rc = trc_select_device(int(node_rank, c_int), device)
      device_selected = .true.
      call logger%debug("backend 'terco': node rank "//int_text(node_rank)// &
                        " runs on device "//int_text(int(device)))
   end subroutine select_device

   pure function asks_for_gdm(settings) result(asked)
      !! Whether the deck asked for geometric direct minimisation, by either
      !! spelling: `keywords.scf.gdm` or `keywords.scf.accelerator: "gdm"`
      type(cuest_scf_settings_t), intent(in) :: settings
      logical :: asked

      character(len=len(settings%accelerator)) :: name
      integer :: i, c

      name = adjustl(settings%accelerator)
      do i = 1, len_trim(name)
         c = iachar(name(i:i))
         if (c >= iachar("A") .and. c <= iachar("Z")) name(i:i) = achar(c + 32)
      end do
      asked = settings%gdm .or. trim(name) == "gdm"
   end function asks_for_gdm

   subroutine refuse_unsupported(settings, error)
      !! What the deck asked for that terco has no counterpart for
      !!
      !! Each of these would otherwise be dropped on the way to the device, and
      !! the run would report an answer to a different question.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(error_t), intent(inout) :: error

      if (trim(settings%relativistic) /= "none") then
         call error%set(ERROR_VALIDATION, "model.relativistic '"// &
                        trim(settings%relativistic)//"' has no terco counterpart: "// &
                        "terco builds its own core Hamiltonian, which would be the "// &
                        "non-relativistic one. Ask for backend 'libcint'.")
      else if (settings%run_cc .and. .not. settings%corr_density_fitting) then
         call error%set(ERROR_VALIDATION, "terco carries RI-CCSD and RI-CCSD(T) only: "// &
                        "ask for method 'ri-ccsd' or 'ri-ccsd(t)' with model.aux_basis, "// &
                        "or for backend 'auto' to run the conventional one on the CPU.")
      else if (settings%run_cc .and. allocated(settings%fukui_population)) then
         call error%set(ERROR_VALIDATION, "Fukui functions with coupled cluster have no "// &
                        "terco counterpart: the ions are open shells, and terco's "// &
                        "RI-CCSD is closed-shell. Ask for backend 'libcint'.")
      else if (settings%run_f12) then
         call error%set(ERROR_VALIDATION, "the F12 methods have no terco implementation: terco "// &
                        "has no Slater-geminal integrals. Ask for backend 'libcint'.")
      else if (settings%run_mp2 .and. .not. settings%corr_density_fitting) then
         call error%set(ERROR_VALIDATION, "terco carries RI-MP2 only: ask for method "// &
                        "'ri-mp2' with model.aux_basis, or for backend 'auto' to run "// &
                        "exact MP2 on the CPU.")
      else if (settings%stability) then
         call error%set(ERROR_VALIDATION, "keywords.scf.stability has no terco "// &
                        "implementation. Ask for backend 'libcint', or drop it.")
      else if (settings%second_order) then
         call error%set(ERROR_VALIDATION, "the second-order SCF has no terco "// &
                        "implementation; terco converges by DIIS. Ask for backend "// &
                        "'libcint', or drop it.")
      else if (.not. settings%use_diis .or. .not. (trim(settings%accelerator) == "diis" &
                                                   .or. asks_for_gdm(settings))) then
         call error%set(ERROR_VALIDATION, "terco converges by DIIS, or by DIIS and then "// &
                        "geometric direct minimisation ('gdm'), and nothing else, so "// &
                        "keywords.scf.accelerator '"//trim(settings%accelerator)// &
                        "' has no terco counterpart. Ask for backend 'libcint'.")
      else if (settings%linear_dependence > 0.0_dp) then
         call error%set(ERROR_VALIDATION, "keywords.scf.linear_dependence_threshold "// &
                        "has no terco counterpart. Drop it, or ask for backend 'libcint'.")
      else if (settings%grid_level < 0 .and. len_trim(settings%functional) > 0) then
         call error%set(ERROR_VALIDATION, "keywords.dft.radial_points/angular_points "// &
                        "have no terco counterpart; terco takes a grid level. Give "// &
                        "keywords.dft.grid_level instead.")
      else if (settings%electric_field_gradient) then
         call error%set(ERROR_VALIDATION, "properties.electric_field_gradient has no terco "// &
                        "implementation. Ask for backend 'libcint'.")
      else if (settings%nmr_shielding .and. allocated(settings%nmr_probes)) then
         call error%set(ERROR_VALIDATION, "properties.nmr.probes has no terco counterpart: "// &
                        "terco returns the shieldings of the nuclei alone. Ask for "// &
                        "backend 'libcint', or drop the probes.")
      else if (settings%spin_spin_coupling .and. settings%spin_spin_terms_named .and. &
               (count(settings%spin_spin_terms) > 1 &
                .or. .not. settings%spin_spin_terms(COUPLING_FC))) then
         call error%set(ERROR_VALIDATION, "properties.spin_spin_coupling.terms names a "// &
                        "term other than the Fermi-contact one, which is the only one "// &
                        "terco computes. Ask for backend 'libcint' for the others, or "// &
                        "name 'fermi_contact' alone.")
      else if (allocated(settings%guess_steps)) then
         if (size(settings%guess_steps) > 0) then
            call error%set(ERROR_VALIDATION, "a basis-set projection guess runs its "// &
                           "smaller-basis SCFs on the CPU and has no terco counterpart. "// &
                           "Use 'sad', 'sap', 'minao', 'sac', 'core' or 'gwh'.")
         end if
      end if
   end subroutine refuse_unsupported

   subroutine set_correlation_basis(settings, fragment, session, error)
      !! The RI-MP2 fitting basis and frozen core, for RI-MP2 or a double hybrid
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      type(terco_session_t), intent(inout) :: session
      type(error_t), intent(inout) :: error

      type(czt_molecule_t) :: aux
      integer(c_int), allocatable :: aux_bas_c(:, :)
      integer(c_int) :: naux_bas_c, rc
      character(len=:), allocatable :: aux_name
      real(dp) :: energy_tol, amplitude_tol
      integer :: frozen

      aux_name = trim(settings%aux_basis_set)
      if (len_trim(aux_name) == 0) then
         call error%set(ERROR_VALIDATION, "a fitted correlation method needs an "// &
                        "auxiliary basis: set model.aux_basis")
         return
      end if
      if (index(aux_name, "rifit") == 0 .and. index(aux_name, "-ri") == 0) then
         call logger%warning("bad basis set, calculations will be poor: '"//aux_name// &
                             "' is not a correlation-fitting (RIFIT) set")
      end if
      call build_czt_molecule(fragment%element_numbers, session%symbols, &
                              fragment%coordinates, aux_name, aux, error, &
                              ghost=fragment%ghost_mask(), &
                              force_cartesian=settings%cartesian)
      if (error%has_error()) return
      call segment_general_contractions(aux%bas, aux%nbas, aux_bas_c, naux_bas_c)
      rc = trc_set_aux_libcint(session%handle, int(aux%atm, c_int), int(aux%natm, c_int), &
                               aux_bas_c, naux_bas_c, real(aux%env, c_double), &
                               int(size(aux%env), c_int), cartesian_flag(aux))
      call aux%destroy()
      if (rc /= TRC_OK) then
         call set_terco_error(session, rc, "the auxiliary basis was refused", error)
         return
      end if

      frozen = settings%n_frozen_core
      if (frozen < 0) frozen = core_orbital_count(fragment%real_element_numbers())
      if (.not. settings%freeze_core) frozen = 0
      session%n_frozen = frozen
      if (session%needs_rccsd) then
         ! The amplitude threshold and anything the deck does not state are
         ! left at terco's defaults, which a zero asks for. A gradient is first
         ! order in the amplitudes' error where the energy is second, so both
         ! thresholds are tightened for one: 2e-9 to 9e-11 hartree/bohr from
         ! PySCF on water/cc-pVDZ.
         energy_tol = settings%cc_tolerance
         amplitude_tol = 0.0_dp
         if (session%wants_gradient) then
            energy_tol = min(energy_tol, CC_GRADIENT_ENERGY_TOL)
            amplitude_tol = CC_GRADIENT_AMPLITUDE_RATIO*energy_tol
         end if
         rc = trc_set_rccsd(session%handle, int(merge(1, 0, settings%cc_triples), c_int), &
                            int(frozen, c_int), int(AUX_BLOCK, c_int))
         if (rc == TRC_OK) then
            rc = trc_set_rccsd_convergence(session%handle, &
                                           real(energy_tol, c_double), &
                                           real(amplitude_tol, c_double), &
                                           int(settings%cc_max_iter, c_int), &
                                           int(settings%cc_diis_size, c_int))
         end if
         if (rc /= TRC_OK) then
            call set_terco_error(session, rc, "the RI-CCSD settings were refused", error)
         end if
         return
      end if
      rc = trc_set_rimp2(session%handle, int(frozen, c_int), int(AUX_BLOCK, c_int))
      if (rc /= TRC_OK) then
         call set_terco_error(session, rc, "the RI-MP2 settings were refused", error)
      end if
   end subroutine set_correlation_basis

   subroutine set_guess(session, guess_name, charge, multiplicity, error)
      !! A named guess, for the next state the session runs
      !!
      !! terco builds core, GWH, SAD and SAP itself, on the device. SAC and
      !! MINAO it does not have, so mqc builds them here and hands the density
      !! over.
      type(terco_session_t), intent(inout) :: session
      character(len=*), intent(in) :: guess_name
      integer, intent(in) :: charge, multiplicity
      type(error_t), intent(inout) :: error

      integer :: guess_kind, n_alpha, n_beta
      integer(c_int) :: rc
      real(dp), allocatable :: d_alpha(:, :), d_beta(:, :)
      logical :: occupations_ok

      call parse_guess_name(guess_name, guess_kind, error)
      if (error%has_error()) return

      select case (guess_kind)
      case (SCF_GUESS_CORE)
         rc = trc_set_guess(session%handle, TRC_GUESS_CORE, c_null_ptr, 1_c_int)
      case (SCF_GUESS_GWH)
         rc = trc_set_guess(session%handle, TRC_GUESS_GWH, c_null_ptr, 1_c_int)
      case (SCF_GUESS_SAD)
         rc = trc_set_guess(session%handle, TRC_GUESS_SAD, c_null_ptr, 1_c_int)
      case (SCF_GUESS_SAP)
         rc = trc_set_guess(session%handle, TRC_GUESS_SAP, c_null_ptr, 1_c_int)
      case (SCF_GUESS_SAC, SCF_GUESS_MINAO)
         call build_atomic_guess(session%mol, guess_kind, d_alpha, d_beta, error)
         if (error%has_error()) return
         call spin_occupations(nint(sum(session%mol%charges)) - charge, multiplicity, &
                               n_alpha, n_beta, occupations_ok)
         if (.not. occupations_ok) then
            call error%set(ERROR_VALIDATION, "a multiplicity of "//int_text(multiplicity)// &
                           " cannot be built at charge "//int_text(charge)//".")
            return
         end if
         call give_density(session, d_alpha, d_beta, n_alpha /= n_beta .or. session%unrestricted, &
                           error)
         return
      case default
         call error%set(ERROR_VALIDATION, "guess '"//trim(guess_name)//"' has no "// &
                        "terco counterpart; use 'sad', 'sap', 'minao', 'sac', 'core' "// &
                        "or 'gwh'.")
         return
      end select
      if (rc /= TRC_OK) call set_terco_error(session, rc, "the guess was refused", error)
   end subroutine set_guess

   subroutine give_density(session, d_alpha, d_beta, open_shell, error)
      !! Hand terco a starting density built on the CPU
      type(terco_session_t), intent(inout) :: session
      real(dp), intent(in) :: d_alpha(:, :), d_beta(:, :)
      logical, intent(in) :: open_shell
      type(error_t), intent(inout) :: error

      real(c_double), allocatable, target :: given(:, :, :)
      integer(c_int) :: rc

      ! Restricted takes the total, unrestricted alpha then beta. terco copies
      ! it at this call, so the buffer is free on return.
      if (open_shell) then
         allocate (given(session%nao, session%nao, 2))
         given(:, :, 1) = d_alpha
         given(:, :, 2) = d_beta
         rc = trc_set_guess(session%handle, TRC_GUESS_GIVEN, c_loc(given), 2_c_int)
      else
         allocate (given(session%nao, session%nao, 1))
         given(:, :, 1) = d_alpha + d_beta
         rc = trc_set_guess(session%handle, TRC_GUESS_GIVEN, c_loc(given), 1_c_int)
      end if
      if (rc /= TRC_OK) call set_terco_error(session, rc, "the guess density was refused", error)
   end subroutine give_density

   subroutine set_state_molecule(session, charge, multiplicity, error)
      !! The atoms, once, before any basis is set
      !!
      !! Charges and elements go separately. The charges are the molecule's
      !! own, zero on a ghost, and are what terco's nuclear terms and electron
      !! count read. The elements are every atom's, a ghost's included, and
      !! are what its basis lookup, grids and guess shapes read. So a ghost
      !! reaches terco as a centre with basis functions and no nucleus. A later
      !! electron count goes through `set_state_charge`, which keeps both.
      type(terco_session_t), intent(inout) :: session
      integer, intent(in) :: charge, multiplicity
      type(error_t), intent(inout) :: error

      integer(c_int) :: rc

      rc = trc_set_molecule(session%handle, int(session%mol%natm, c_int), &
                            real(session%mol%charges, c_double), &
                            real(reshape(session%mol%coords, [3*session%mol%natm]), c_double), &
                            int(charge, c_int), int(multiplicity, c_int))
      if (rc /= TRC_OK) then
         call set_terco_error(session, rc, "the molecule was refused", error)
         return
      end if
      ! After `trc_set_molecule`, which resets the elements to the charges,
      ! and before any basis, which terco looks up by element.
      rc = trc_set_elements(session%handle, int(session%mol%natm, c_int), &
                            int(session%mol%atomic_numbers, c_int))
      if (rc /= TRC_OK) call set_terco_error(session, rc, "the elements were refused", error)
   end subroutine set_state_molecule

   subroutine set_state_charge(session, charge, multiplicity, error)
      !! Point an open session at another electron count
      !!
      !! Keeps the molecule, the bases, the fit and the cavity radii. terco
      !! drops a guess density given for the old count, so the next state's
      !! guess is set after this, never before.
      type(terco_session_t), intent(inout) :: session
      integer, intent(in) :: charge, multiplicity
      type(error_t), intent(inout) :: error

      integer(c_int) :: rc

      rc = trc_set_charge(session%handle, int(charge, c_int), int(multiplicity, c_int))
      if (rc /= TRC_OK) call set_terco_error(session, rc, "the charge was refused", error)
   end subroutine set_state_charge

   subroutine run_state(settings, session, charge, multiplicity, keep_unconverged, state, error)
      !! One electron count on an open session: SCF, then RI-MP2 if it is owed
      !!
      !! The session must already be at `charge` and `multiplicity`, and the
      !! guess is whatever it was last given. A state that did not converge is
      !! an error unless `keep_unconverged`.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(terco_session_t), intent(inout) :: session
      integer, intent(in) :: charge, multiplicity
      logical, intent(in) :: keep_unconverged
      type(terco_state_t), intent(out) :: state
      type(error_t), intent(inout) :: error

      integer(c_int) :: rc, niter_c, flag_c, npoints_c, nmo_c
      real(c_double) :: energy_c, e_os_c, e_ss_c, total_c, e_diel_c, q_c
      integer :: n_alpha, n_beta
      logical :: occupations_ok

      call spin_occupations(nint(sum(session%mol%charges)) - charge, multiplicity, &
                            n_alpha, n_beta, occupations_ok)
      if (.not. occupations_ok) then
         call error%set(ERROR_VALIDATION, "a multiplicity of "//int_text(multiplicity)// &
                        " cannot be built at charge "//int_text(charge)//".")
         return
      end if
      state%nspin = merge(2, 1, n_alpha /= n_beta .or. settings%unrestricted)

      rc = trc_run_scf(session%handle)
      if (rc /= TRC_OK .and. rc /= TRC_ERR_NOCONV) then
         call set_terco_error(session, rc, "the SCF failed", error)
         return
      end if
      niter_c = 0
      if (trc_iterations(session%handle, niter_c) == TRC_OK) state%iterations = int(niter_c)
      flag_c = 0
      if (trc_converged(session%handle, flag_c) == TRC_OK) state%converged = flag_c /= 0
      if (rc == TRC_ERR_NOCONV) state%converged = .false.
      if (.not. state%converged .and. .not. keep_unconverged) then
         call error%set(ERROR_VALIDATION, "the SCF did not converge in the iterations "// &
                        "allowed. Raise 'keywords.scf.max_iter', or set "// &
                        "'allow_crap_scf' to keep the last iterate.")
         return
      end if
      if (trc_energy(session%handle, energy_c) /= TRC_OK) then
         call error%set(ERROR_VALIDATION, "terco ran the SCF and would not report its energy")
         return
      end if
      state%energy_scf = real(energy_c, dp)

      if (settings%pcm%enabled) then
         if (trc_pcm_energy(session%handle, e_diel_c, q_c, npoints_c) == TRC_OK) then
            state%e_diel = real(e_diel_c, dp)
            state%q_surface = real(q_c, dp)
         end if
      end if

      allocate (state%density(session%nao, session%nao, state%nspin))
      allocate (state%mo_energies(session%nao, state%nspin))
      allocate (state%orbitals(session%nao, session%nao, state%nspin))
      rc = trc_density(session%handle, state%density)
      if (rc == TRC_OK) rc = trc_mo_energies(session%handle, state%mo_energies)
      if (rc == TRC_OK) rc = trc_mo_coefficients(session%handle, state%orbitals)
      if (rc == TRC_OK) rc = trc_nmo(session%handle, nmo_c)
      if (rc == TRC_OK) then
         allocate (state%occupations(int(nmo_c), state%nspin))
         rc = trc_mo_occupations(session%handle, state%occupations)
      end if
      if (rc /= TRC_OK) then
         call set_terco_error(session, rc, "the converged density could not be read", error)
         return
      end if

      if (session%needs_rccsd) then
         call run_coupled_cluster(session, state, error)
         return
      end if
      if (.not. session%needs_rimp2) return

      rc = trc_run_rimp2(session%handle)
      if (rc == TRC_OK) rc = trc_rimp2_energy(session%handle, e_os_c, e_ss_c)
      if (rc /= TRC_OK) then
         call set_terco_error(session, rc, "RI-MP2 failed", error)
         return
      end if
      state%e_os = real(e_os_c, dp)
      state%e_ss = real(e_ss_c, dp)
      state%c_os = session%c_os
      state%c_ss = session%c_ss

      ! terco weights a double hybrid's total itself; it has to be the number
      ! formed here from the parts it reported.
      if (session%double_hybrid) then
         if (trc_energy(session%handle, total_c) /= TRC_OK) then
            call error%set(ERROR_VALIDATION, "terco ran RI-MP2 and would not report "// &
                           "the double hybrid's total")
            return
         end if
         if (abs(real(total_c, dp) - state%total()) > 1.0e-10_dp*max(1.0_dp, abs(state%total()))) then
            call error%set(ERROR_VALIDATION, "terco's double-hybrid total is not its "// &
                           "SCF energy plus its own weighted RI-MP2 components. That is "// &
                           "a bug in the adapter, not in the deck.")
            return
         end if
      end if
   end subroutine run_state

   subroutine run_coupled_cluster(session, state, error)
      !! RI-CCSD, and (T) when it was asked for, on the SCF just converged
      !!
      !! terco refuses what it cannot do -- an open shell, a Kohn-Sham
      !! reference, an effective core potential -- with its own message, which
      !! is passed on. An iteration that does not converge is an error here, as
      !! it is on the CPU backend, with the last correlation energy named.
      type(terco_session_t), intent(inout) :: session
      type(terco_state_t), intent(inout) :: state
      type(error_t), intent(inout) :: error

      real(c_double) :: e_mp2_c, e_ccsd_c, e_t_c, t1_c, total_c, e_singles_c, e_doubles_c
      integer(c_int) :: rc, read_rc, iterations_c, converged_c, has_triples_c
      character(len=64) :: number

      rc = trc_run_rccsd(session%handle)
      if (rc /= TRC_OK .and. rc /= TRC_ERR_NOCONV) then
         call set_terco_error(session, rc, "RI-CCSD failed", error)
         return
      end if
      read_rc = trc_rccsd_energy(session%handle, e_mp2_c, e_ccsd_c, e_t_c, t1_c, &
                                 iterations_c, converged_c, has_triples_c)
      if (read_rc /= TRC_OK) then
         call set_terco_error(session, read_rc, "the RI-CCSD energies could not be read", &
                              error)
         return
      end if
      if (rc == TRC_ERR_NOCONV .or. converged_c == 0) then
         write (number, "(f18.12)") real(e_ccsd_c, dp)
         call error%set(ERROR_VALIDATION, "RI-CCSD did not converge in "// &
                        int_text(int(iterations_c))//" iterations; the last "// &
                        "correlation energy was "//trim(adjustl(number))// &
                        ". Raise keywords.cc.max_iter.")
         return
      end if
      ! A run that was asked for (T) and came back without it would be stored
      ! as a CCSD energy under a CCSD(T) method name.
      if (session%wants_triples .and. has_triples_c == 0) then
         call error%set(ERROR_VALIDATION, "RI-CCSD converged but terco did not run the "// &
                        "(T) correction that was asked for: "//session%message())
         return
      end if
      read_rc = trc_rccsd_energy_parts(session%handle, e_singles_c, e_doubles_c)
      if (read_rc /= TRC_OK) then
         call set_terco_error(session, read_rc, "the parts of the RI-CCSD energy could "// &
                              "not be read", error)
         return
      end if
      ! Stored separately and summed again by `energy_t`, so they have to be
      ! the same number terco calls the CCSD energy.
      if (abs(real(e_singles_c + e_doubles_c - e_ccsd_c, dp)) &
          > 1.0e-12_dp*max(1.0_dp, abs(real(e_ccsd_c, dp)))) then
         call error%set(ERROR_VALIDATION, "terco's singles and doubles parts do not add "// &
                        "up to the RI-CCSD correlation energy it reported. That is a "// &
                        "bug in the adapter, not in the deck.")
         return
      end if
      state%e_cc_singles = real(e_singles_c, dp)
      state%e_cc_doubles = real(e_doubles_c, dp)
      state%e_cc_mp2 = real(e_mp2_c, dp)
      state%e_ccsd = real(e_ccsd_c, dp)
      state%e_triples = real(e_t_c, dp)
      state%t1_diagnostic = real(t1_c, dp)
      state%cc_iterations = int(iterations_c)

      ! terco's own total has to be the SCF plus the parts it reported, or the
      ! energy this hands back is not the one terco computed.
      if (trc_energy(session%handle, total_c) /= TRC_OK) then
         call error%set(ERROR_VALIDATION, "terco ran RI-CCSD and would not report "// &
                        "its total")
         return
      end if
      if (abs(real(total_c, dp) - (state%energy_scf + state%e_ccsd + state%e_triples)) &
          > 1.0e-10_dp*max(1.0_dp, abs(real(total_c, dp)))) then
         call error%set(ERROR_VALIDATION, "terco's coupled-cluster total is not its SCF "// &
                        "energy plus the correlation energies it reported. That is a "// &
                        "bug in the adapter, not in the deck.")
      end if
   end subroutine run_coupled_cluster

   subroutine report_frontier(state, result)
      !! HOMO and LUMO from the orbital energies and occupations terco returned
      type(terco_state_t), intent(in) :: state
      type(calculation_result_t), intent(inout) :: result

      integer :: nmo

      if (.not. allocated(state%occupations)) return
      nmo = size(state%occupations, 1)
      call frontier_orbitals(state%mo_energies(1:nmo, 1), state%occupations(:, 1), &
                             result%homo, result%lumo, result%has_orbitals)
   end subroutine report_frontier

   subroutine analyse_density(settings, fragment, session, state, result)
      !! Charges and bond orders of the density terco converged
      !!
      !! Through the CPU backend's own routines, in the same AO basis. A failure
      !! here is a warning, as it is on every backend: the energy stands.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      type(terco_session_t), intent(in) :: session
      type(terco_state_t), intent(in) :: state
      type(calculation_result_t), intent(inout) :: result

      real(dp), allocatable :: total(:, :), spin(:, :), s_ao(:, :)
      real(dp), allocatable :: orders(:, :), valences(:)
      type(error_t) :: analysis_error
      logical :: open_shell

      if (.not. allocated(settings%charges_scheme) .and. &
          .not. allocated(settings%bond_order_scheme)) return

      open_shell = state%nspin == 2
      if (open_shell) then
         total = state%density(:, :, 1) + state%density(:, :, 2)
         spin = state%density(:, :, 1) - state%density(:, :, 2)
      else
         total = state%density(:, :, 1)
      end if

      if (allocated(settings%charges_scheme)) then
         if (open_shell) then
            call run_czt_atomic_charges(settings, session%mol, fragment%charge, total, result, &
                                        spin_density=spin)
         else
            call run_czt_atomic_charges(settings, session%mol, fragment%charge, total, result)
         end if
      end if

      if (allocated(settings%bond_order_scheme)) then
         call analysis_error%clear()
         call session%mol%overlap(s_ao)
         if (open_shell) then
            call scheme_bond_orders(session%mol, settings%bond_order_scheme, &
                                    state%density(:, :, 1), s_ao, orders, analysis_error, &
                                    density_beta=state%density(:, :, 2))
         else
            call scheme_bond_orders(session%mol, settings%bond_order_scheme, total, s_ao, &
                                    orders, analysis_error)
         end if
         if (analysis_error%has_error()) then
            call logger%warning("  bond orders could not be computed: "// &
                                analysis_error%get_message())
         else
            call mayer_valences(orders, valences)
            call print_mayer_report(orders, valences, session%symbols, &
                                    scheme=bond_order_heading(settings%bond_order_scheme))
            call move_alloc(orders, result%bond_orders)
            call move_alloc(valences, result%bond_order_valences)
            result%bond_order_scheme = trim(settings%bond_order_scheme)
            result%has_bond_orders = .true.
         end if
      end if
   end subroutine analyse_density

   subroutine run_fukui(settings, fragment, session, neutral, result)
      !! Fukui indices from the neutral just converged and two ions run here
      !!
      !! Both ions run on the session the neutral ran on, so the three share
      !! the basis, the grid, the frozen core, the RI-MP2 basis and the cavity,
      !! and IP and EA are differences of like with like. A failure here is a
      !! warning, as on the CPU backend: the energy stands.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      type(terco_session_t), intent(inout) :: session
      type(terco_state_t), intent(in) :: neutral
      type(calculation_result_t), intent(inout) :: result

      type(terco_state_t) :: anion, cation
      type(fukui_result_t) :: fukui
      type(error_t) :: fukui_error
      character(len=:), allocatable :: mode
      integer :: nelec

      nelec = nint(sum(session%mol%charges)) - fragment%charge
      if (fragment%multiplicity /= 1 .or. nelec < 2) then
         call fukui_error%set(ERROR_VALIDATION, "Fukui indices are computed for a "// &
                              "closed-shell molecule, whose ions are both doublets.")
      end if
      if (.not. fukui_error%has_error()) call set_ion_numerics(settings, session, fukui_error)

      mode = "neutral"
      if (allocated(settings%fukui_guess)) mode = trim(settings%fukui_guess)

      if (settings%verbose) call logger%info("  Fukui: anion SCF, N+1 electrons")
      if (.not. fukui_error%has_error()) then
         call set_state_charge(session, fragment%charge - 1, 2, fukui_error)
      end if
      if (.not. fukui_error%has_error()) then
         call seed_ion(settings, session, neutral, mode, fragment%charge - 1, nelec/2 + 1, &
                       nelec/2, fukui_error)
      end if
      if (.not. fukui_error%has_error()) then
         call run_state(settings, session, fragment%charge - 1, 2, &
                        settings%fukui_scf%allow_crap_scf, anion, fukui_error)
         if (fukui_error%has_error()) call fukui_error%add_context("the anion")
      end if

      if (settings%verbose) call logger%info("  Fukui: cation SCF, N-1 electrons")
      if (.not. fukui_error%has_error()) then
         call set_state_charge(session, fragment%charge + 1, 2, fukui_error)
      end if
      if (.not. fukui_error%has_error()) then
         call seed_ion(settings, session, neutral, mode, fragment%charge + 1, nelec/2, &
                       nelec/2 - 1, fukui_error)
      end if
      if (.not. fukui_error%has_error()) then
         call run_state(settings, session, fragment%charge + 1, 2, &
                        settings%fukui_scf%allow_crap_scf, cation, fukui_error)
         if (fukui_error%has_error()) call fukui_error%add_context("the cation")
      end if

      if (.not. fukui_error%has_error()) then
         if (.not. (anion%converged .and. cation%converged)) then
            call logger%warning("  Fukui: an ion did not converge, and allow_crap_scf "// &
                                "kept it. Every index below is built from it and is a "// &
                                "result to follow up.")
         end if
         call fukui_from_states(session%mol, settings%fukui_population, fragment%charge, &
                                neutral%density(:, :, 1), &
                                anion%density(:, :, 1) + anion%density(:, :, 2), &
                                cation%density(:, :, 1) + cation%density(:, :, 2), &
                                neutral%total(), anion%total(), cation%total(), &
                                fukui, fukui_error)
      end if
      if (fukui_error%has_error()) then
         call logger%warning("  the Fukui analysis could not run: "// &
                             fukui_error%get_message())
         return
      end if

      fukui%functional = trim(settings%functional)
      fukui%iterations_anion = anion%iterations
      fukui%iterations_cation = cation%iterations
      call print_fukui_report(fukui, session%symbols)
      result%fukui_plus = fukui%f_plus
      result%fukui_minus = fukui%f_minus
      result%fukui_dual = fukui%dual
      result%fukui_ip = fukui%ionisation_potential
      result%fukui_ea = fukui%electron_affinity
      result%fukui_hardness = fukui%hardness
      result%fukui_electrophilicity = fukui%electrophilicity
      result%fukui_anion_bound = fukui%anion_bound
      result%fukui_scheme = fukui%scheme
      result%has_fukui = .true.
   end subroutine run_fukui

   subroutine set_ion_numerics(settings, session, error)
      !! `properties.fukui.scf`, for the two ion SCFs
      type(cuest_scf_settings_t), intent(in) :: settings
      type(terco_session_t), intent(inout) :: session
      type(error_t), intent(inout) :: error

      integer(c_int) :: rc
      real(dp) :: gate

      ! The same refusals the neutral gets, for the ions' own copy of the
      ! numerics: each would otherwise be dropped on the way to the device.
      if (.not. settings%fukui_scf%use_diis .or. &
          trim(settings%fukui_scf%accelerator) /= "diis" .or. &
          settings%fukui_scf%second_order .or. settings%fukui_scf%gdm) then
         call error%set(ERROR_VALIDATION, "terco converges the ions by DIIS and "// &
                        "nothing else; properties.fukui.scf asks for something else. "// &
                        "Run on backend 'libcint'.")
         return
      end if
      if (settings%fukui_scf%linear_dependence > 0.0_dp) then
         call error%set(ERROR_VALIDATION, "properties.fukui.scf."// &
                        "linear_dependence_threshold has no terco counterpart. Drop "// &
                        "it, or run on backend 'libcint'.")
         return
      end if

      gate = settings%fukui_scf%grad_tol
      if (gate <= 0.0_dp) gate = sqrt(settings%fukui_scf%energy_tol)
      rc = trc_set_convergence(session%handle, real(settings%fukui_scf%energy_tol, c_double), &
                               real(gate, c_double), int(settings%fukui_scf%max_iter, c_int), &
                               int(settings%fukui_scf%diis_size, c_int))
      if (rc == TRC_OK) rc = trc_set_level_shift(session%handle, &
                                                 real(settings%fukui_scf%level_shift, c_double))
      if (rc == TRC_OK .and. .not. settings%density_fitting) then
         rc = trc_set_incremental(session%handle, &
                                  int(merge(1, 0, settings%fukui_scf%incremental_fock), c_int))
      end if
      if (rc /= TRC_OK) call set_terco_error(session, rc, "the ions' SCF settings were refused", error)
   end subroutine set_ion_numerics

   subroutine seed_ion(settings, session, neutral, mode, charge, n_alpha, n_beta, error)
      !! The starting density of one ion
      !!
      !! "neutral" fills the neutral's own orbitals at the ion's occupation,
      !! which has the ion's electron count and spin where a halved neutral
      !! density has neither. "independent" takes `properties.fukui.scf.guess`,
      !! GWH when that is `auto`, as on the CPU backend.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(terco_session_t), intent(inout) :: session
      type(terco_state_t), intent(in) :: neutral
      character(len=*), intent(in) :: mode
      integer, intent(in) :: charge, n_alpha, n_beta
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: d_alpha(:, :), d_beta(:, :)

      if (mode == "independent") then
         if (trim(settings%fukui_scf%guess) == "auto") then
            call set_guess(session, "gwh", charge, 2, error)
         else
            call set_guess(session, settings%fukui_scf%guess, charge, 2, error)
         end if
         return
      end if
      allocate (d_alpha(session%nao, session%nao), d_beta(session%nao, session%nao))
      call build_density_spin(neutral%orbitals(:, :, 1), n_alpha, d_alpha)
      call build_density_spin(neutral%orbitals(:, :, 1), n_beta, d_beta)
      call give_density(session, d_alpha, d_beta, .true., error)
   end subroutine seed_ion

   pure function state_total(this) result(energy)
      !! The state's total energy: the SCF, and a double hybrid's weighted PT2
      class(terco_state_t), intent(in) :: this
      real(dp) :: energy

      energy = this%energy_scf + this%c_os*this%e_os + this%c_ss*this%e_ss
   end function state_total

   subroutine session_close(this)
      !! Release the context and the molecule; safe to call twice
      class(terco_session_t), intent(inout) :: this
      integer(c_int) :: rc

      if (c_associated(this%handle)) then
         rc = trc_destroy(this%handle)
         this%handle = c_null_ptr
      end if
      call this%mol%destroy()
   end subroutine session_close

   function session_message(this) result(text)
      !! terco's last message for this context, or an empty string
      class(terco_session_t), intent(in) :: this
      character(len=:), allocatable :: text

      character(kind=c_char) :: msg_c(MSG_LEN)
      integer :: i

      text = ""
      if (.not. c_associated(this%handle)) return
      if (trc_message(this%handle, msg_c, int(MSG_LEN, c_int)) /= TRC_OK) return
      do i = 1, MSG_LEN
         if (msg_c(i) == c_null_char) exit
         text = text//msg_c(i)
      end do
   end function session_message

   subroutine set_terco_error(session, rc, what, error)
      !! An error carrying terco's status and its own explanation
      type(terco_session_t), intent(in) :: session
      integer(c_int), intent(in) :: rc
      character(len=*), intent(in) :: what
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: detail

      detail = session%message()
      if (len(detail) > 0) then
         call error%set(ERROR_VALIDATION, what//" (status "//status_text(rc)//"): "//detail)
      else
         call error%set(ERROR_VALIDATION, what//" (status "//status_text(rc)//")")
      end if
   end subroutine set_terco_error

   subroutine refuse(result, why)
      !! Mark a result failed with a message
      type(calculation_result_t), intent(inout) :: result
      character(len=*), intent(in) :: why

      call result%error%set(ERROR_VALIDATION, why)
      result%has_error = .true.
      result%has_energy = .false.
   end subroutine refuse

   pure function commutator_gate(settings) result(gate)
      !! The commutator-norm threshold terco stops on, beside the energy change
      type(cuest_scf_settings_t), intent(in) :: settings
      real(dp) :: gate

      ! The norm grows with the system, so mqc's per-element density tolerance
      ! is the wrong scale for it. An explicit gradient tolerance is that norm;
      ! otherwise the square root of the energy tolerance, where PySCF puts its
      ! gradient threshold. cholesterol at 1e-6 took 41 iterations, the last
      ! dozen chasing a norm that hovered just above the gate.
      if (settings%grad_tol > 0.0_dp) then
         gate = settings%grad_tol
      else
         gate = sqrt(settings%energy_tol)
      end if
   end function commutator_gate

   pure function cartesian_flag(mol) result(flag)
      !! terco's `cartesian` argument for a basis built here
      type(czt_molecule_t), intent(in) :: mol
      integer(c_int) :: flag

      flag = int(merge(1, 0, mol%cartesian), c_int)
   end function cartesian_flag

   pure subroutine segment_general_contractions(bas, nbas, bas_out, nbas_out)
      !! One `bas` row per contracted function, which is all terco can read
      !!
      !! A generally contracted shell stores an `(nprim, nctr)` coefficient
      !! matrix; terco reads `NPRIM_OF` coefficients from `PTR_COEFF` and has
      !! no notion of `NCTR_OF`. Each column becomes its own shell over the
      !! same exponents, with `PTR_COEFF` advanced to that column.
      !!
      !! AO order is preserved: libcint numbers a shell's functions with the
      !! contraction index slowest, so consecutive split shells occupy exactly
      !! the positions the one general shell did.
      integer, intent(in) :: bas(:, :)
      integer, intent(in) :: nbas
      integer(c_int), allocatable, intent(out) :: bas_out(:, :)
      integer(c_int), intent(out) :: nbas_out

      integer :: ish, ictr, nprim, nctr, row

      ! Splitting repeats the primitive work the columns used to share and
      ! grows the shell-pair count with it. Correct and slower beats refused.
      nbas_out = 0
      do ish = 1, nbas
         nbas_out = nbas_out + int(max(bas(LIBCINT_NCTR_OF, ish), 1), c_int)
      end do

      allocate (bas_out(size(bas, 1), nbas_out))
      row = 0
      do ish = 1, nbas
         nprim = bas(LIBCINT_NPRIM_OF, ish)
         nctr = max(bas(LIBCINT_NCTR_OF, ish), 1)
         do ictr = 1, nctr
            row = row + 1
            bas_out(:, row) = int(bas(:, ish), c_int)
            bas_out(LIBCINT_NCTR_OF, row) = 1_c_int
            bas_out(LIBCINT_PTR_COEFF, row) = &
               int(bas(LIBCINT_PTR_COEFF, ish) + (ictr - 1)*nprim, c_int)
         end do
      end do
   end subroutine segment_general_contractions

   pure subroutine spin_occupations(n_electrons, multiplicity, n_alpha, n_beta, ok)
      !! Alpha and beta counts from an electron count and a multiplicity
      integer, intent(in) :: n_electrons, multiplicity
      integer, intent(out) :: n_alpha, n_beta
      logical, intent(out) :: ok

      integer :: unpaired

      ! Written here rather than taken from the cuEST backend: this backend
      ! must build in a tree where cuEST is switched off.
      n_alpha = 0
      n_beta = 0
      ok = .false.
      if (multiplicity < 1 .or. n_electrons < 0) return

      unpaired = multiplicity - 1
      if (mod(n_electrons - unpaired, 2) /= 0) return
      if (n_electrons < unpaired) return

      n_beta = (n_electrons - unpaired)/2
      n_alpha = n_beta + unpaired
      ok = .true.
   end subroutine spin_occupations

   pure function c_string(text) result(buffer)
      !! A Fortran string as a NUL-terminated C one
      character(len=*), intent(in) :: text
      character(kind=c_char), allocatable :: buffer(:)

      integer :: i

      allocate (buffer(len(text) + 1))
      do i = 1, len(text)
         buffer(i) = text(i:i)
      end do
      buffer(len(text) + 1) = c_null_char
   end function c_string

   pure function int_text(value) result(text)
      !! An integer without padding
      integer, intent(in) :: value
      character(len=:), allocatable :: text

      character(len=16) :: buffer

      write (buffer, "(i0)") value
      text = trim(buffer)
   end function int_text

   pure function status_text(rc) result(text)
      !! A terco status code as something a user can act on
      integer(c_int), intent(in) :: rc
      character(len=:), allocatable :: text

      select case (rc)
      case (TRC_ERR_UNSUPPORTED)
         text = "unsupported"
      case (TRC_ERR_NOCONV)
         text = "not converged"
      case default
         text = "internal"
      end select
   end function status_text

end module mqc_terco_driver
