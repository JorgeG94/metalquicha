!! One fragment into the CPU SCF and back out
module mqc_czt_bridge
   !! Turns a `physical_fragment_t` into a cenzontle molecule, runs RHF over it,
   !! and fills in the result the rest of the program reads.
   !!
   !! The mirror of `mqc_cuest_bridge`, and the same shape: one entry point
   !! taking the settings the method already assembled.
   !!
   !! Caps are ordinary atoms here. A capped fragment arrives with its cap
   !! hydrogens already in `element_numbers` and `coordinates`; the
   !! redistribution of forces back onto the heavy atoms happens elsewhere.
   use pic_logger, only: logger => global_logger
   use mqc_string_utils, only: int_to_text
   use pic_types, only: dp
   use mqc_physical_constants, only: HARTREE_TO_EV, HARTREE_TO_CM1
   use pic_timer, only: timer_type
   use mqc_timing, only: timing_report_t
   use mqc_physical_fragment, only: physical_fragment_t
   use mqc_result_types, only: calculation_result_t, SCF_CONVERGED, SCF_NOT_CONVERGED, &
                               STATE_SPIN_SPIN_FLIP, &
                               scf_not_converged_message
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_elements, only: element_number_to_symbol, core_orbital_count
   use mqc_memory, only: available_memory_bytes
   use mqc_program_limits, only: MAX_ELEMENT_SYMBOL_LEN, MAX_LINE_LENGTH, &
                                 ERI_CORE_BUDGET_CAP, ERI_CORE_BUDGET_SHARE, &
                                 ERI_CORE_BUDGET_BLIND, SAPT_CORE_BUDGET_SHARE
   use mqc_cuest_iface, only: cuest_scf_settings_t, pt2_is_fitted, &
                              correlation_fitting_set
   use mqc_calculation_defaults, only: HESSIAN_METHOD_ANALYTIC, RAMAN_METHOD_ANALYTIC, &
                                       RAMAN_METHOD_DISPLACEMENTS, N_COUPLING_TERMS, &
                                       COUPLING_TERM_NAMES
   use mqc_czt_ecp, only: ecp_refuses_auto_frozen_core
   use mqc_czt_integrals, only: czt_molecule_t, build_czt_molecule, &
                                angular_form_name
   use mqc_czt_x2c, only: apply_sfx2c1e
   use mqc_czt_spin_orbit, only: spin_orbit_operator, spin_orbit_kind, spin_orbit_decline
   use mqc_czt_soc_tda, only: spin_orbit_states_t, spin_orbit_states
   use mqc_czt_rhf, only: rhf_result_t, run_czt_rhf, run_czt_uhf, &
                          SCF_GUESS_GWH, SCF_GUESS_SAC, SCF_GUESS_SAD, SCF_GUESS_PROJ, &
                          SCF_GUESS_MINAO
   use mqc_czt_restricted_open, only: restricted_open_orbitals
   use mqc_czt_projection, only: climb_basis_ladder
   use mqc_diis, only: parse_accelerator_name, accelerator_name, ACCEL_DIIS
   use mqc_scf_types, only: scf_numerics_t
   use mqc_scf_convergence, only: scf_convergence_t, parse_convergence_metric, &
                                  CONV_METRIC_ENERGY
   use mqc_settled_vectors, only: settle_vectors
   use mqc_czt_atomic_guess, only: build_atomic_guess, parse_guess_name, &
                                   guess_display_name
   use mqc_czt_xc, only: xc_context_t, xc_context_create, xc_available, xc_reference_t, &
                         xc_functional_references
   use mqc_czt_ov_hessian, only: stability_result_t
   use mqc_czt_native_stability, only: native_scf_stability
   use mqc_czt_pcm, only: pcm_context_t
   use mqc_czt_gradient, only: czt_scf_gradient
   use mqc_czt_multipole, only: multipole_matrices
   use mqc_czt_hessian, only: rhf_hessian, ks_hessian, hessian_to_matrix, &
                              nuclear_repulsion_hessian, response_hessian, &
                              df_rhf_hessian, response_controls_t
   use mqc_czt_df_hessian, only: df_metric_dropped
   use mqc_czt_tddft, only: response_excitations, response_excitations_uhf, &
                            excitation_spectrum_t
   use mqc_czt_tddft_properties, only: excited_properties_t, excited_properties, &
                                       log_property_table, leading_weight
   use mqc_czt_mp2_hessian, only: mp2_correlation_hessian
   use mqc_czt_ri_mp2_hessian, only: ri_mp2_correlation_hessian, ri_hessian_metric_dropped
   use mqc_czt_mp2_gradient, only: czt_mp2_gradient
   use mqc_czt_uri_mp2_gradient, only: czt_uri_mp2_gradient
   use mqc_czt_raman, only: polarizability_derivatives, polarizability_derivatives_field, &
                            polarizability_derivatives_analytic
   use mqc_czt_nmr, only: czt_nmr_shielding, print_shielding_report
   use mqc_czt_spin_coupling, only: czt_spin_spin_coupling, print_coupling_report
   use mqc_czt_efg, only: czt_field_gradient, print_field_gradient_report
   use mqc_czt_sf_tda, only: spin_flip_excitations
   use mqc_czt_cphf, only: static_polarizability
   use mqc_czt_ri_mp2_gradient, only: czt_ri_mp2_gradient
   use mqc_czt_rcc_f12, only: rcc_f12_t, f12_variant_from_name, F12_PERTURBATIVE
   use mqc_czt_ri_f12, only: run_czt_ri_f12, f12_reference_t, f12_result_t
   use mqc_czt_f12_integrals, only: f12_integrals_available
   use mqc_czt_dlpno_mp2, only: dlpno_reference_t, run_czt_dlpno_mp2
   use mqc_czt_mp2, only: mp2_result_t, run_czt_mp2, run_czt_ri_mp2, &
                          run_czt_ump2, run_czt_uri_mp2
   use mqc_czt_cc, only: cc_result_t, run_czt_ccsd
   use mqc_czt_rcc, only: rcc_eris_t, rcc_result_t, rcc_state_t, run_czt_rccsd
   use mqc_czt_ucc, only: ucc_result_t, run_czt_uccsd
   use mqc_czt_rcc_lambda, only: rcc_lambda_t, run_czt_rccsd_lambda
   use mqc_czt_rcc_triples_terms, only: rcc_triples_terms_t, rccsd_triples_terms
   use mqc_czt_ri_ccsd_gradient, only: czt_ri_ccsd_gradient
   use mqc_cube_config, only: cube_config_t
   use mqc_czt_molden, only: check_molden_basis
   use mqc_aambs, only: aambs_dimensions, aambs_dimensions_t, aambs_set_name
   use mqc_io_helpers, only: get_basename
   use mqc_czt_free_atom, only: FREE_ATOM_LAST_VERIFIED
   use mqc_czt_mcscf_free_atom, only: free_atom_kind, FREE_ATOM_UHF
   use mqc_czt_bonding, only: valence_wavefunction_t, check_quao_request, quao_request_t, &
                              check_complete_valence_space, &
                              refuse_resolved_restriction, no_sharing_ci_kind, &
                              NO_SHARING_CI_RESOLVE, &
                              run_quao_analysis, bonding_analysis_kind, &
                              BONDING_GMS_QUAO
   use mqc_czt_casci, only: casci_result_t, run_czt_casci, &
                            run_czt_ormas_ci
   use mqc_czt_confinement, only: confinement_t, valence_reference_t, confine_reference, &
                                  check_confinement
   use mqc_czt_iao, only: lowdin_orthonormalize
   use mqc_czt_avas, only: avas_select, avas_result_t, valence_select, &
                           lone_pair_partition, partition_windows_t
   use mqc_czt_atomic_partition, only: atomic_partition_t, open_atomic_partition
   use mqc_czt_mcscf, only: casscf_result_t, run_czt_casscf, casscf_shortfall, &
                            natural_orbitals
   use mqc_czt_orbital_file, only: read_orbital_file
   use mqc_ormas_memory, only: drop_ormas_plan
   use mqc_czt_mcscf_gradient, only: czt_mcscf_gradient
   use mqc_czt_nevpt2, only: run_czt_nevpt2, nevpt2_result_t, cas_reference_t
   use mqc_czt_sa_gradient, only: UNEQUAL_WEIGHT_TOL
   use mqc_czt_sa_nac, only: czt_sa_casscf_gradients_nacs
   implicit none
   private

   public :: run_czt_hf
   public :: core_orbital_count   !! the terco backend counts its frozen core the same way, and EFMO its fragments'
   public :: run_czt_mcscf
   public :: run_czt_fmo
   public :: run_czt_efmo
   public :: run_czt_makefp
   public :: run_czt_neo
   public :: run_czt_charges
   public :: run_czt_mayer_bond_orders
   public :: run_czt_bonding_analysis   !! the terco backend analyses its own orbitals with it
   public :: run_czt_atomic_charges     !! and partitions its own density with it
   public :: print_polarizability_report   !! and reports its polarizability with it
   public :: run_czt_efp
   public :: run_czt_sapt0
   public :: run_czt_sapt2
   public :: czt_backend_available
   public :: xc_available
   public :: f12_backend_available
   public :: ecp_backend_available
   public :: czt_set_eri_path
      !! Re-exported so a caller that cannot see `mqc_czt_xc` can still ask
      !! whether a functional can be evaluated.

   real(dp), parameter :: CI_TOLERANCE = 1.0e-11_dp
      !! Residual the CASCI Davidson is driven to on the CASCI-only path.
   real(dp), parameter :: FORMATION_ORBITAL_TOL = 1.0e-8_dp
      !! Largest element of a CASSCF's orbital gradient under the resolution of
      !! the energy of formation, unless the deck names its own
   ! The rows are first order in the orbitals and the energy second. Ethane in
   ! 6-311++G(3df,3pd) stopped at 5e-7 had rows 0.11 millihartree from where
   ! they settle. That is linear in the gradient, so about 0.002 here.
   real(dp), parameter :: CC_GRADIENT_ENERGY_TOL = 1.0e-10_dp
      !! The loosest change in the correlation energy a coupled cluster
      !! calculation may stop at when a gradient follows it, hartree
   real(dp), parameter :: CC_LAMBDA_TOL = 1.0e-8_dp
      !! Norm of the change in the Lambda amplitudes the gradient's solve stops at
      !!
      !! The same number `mqc_czt_mcscf` pins its own inner CASCI at, and
      !! deliberately not a keyword: a CASCI *is* its CI energy, so there is
      !! nothing downstream to absorb a loose solve.

   real(dp), parameter :: SAME_ORBITAL_ENERGY = 1.0e-6_dp
      !! Hartree between two orbitals that are degenerate by symmetry

contains

   function cube_file_stem(cube) result(stem)
      !! What a cube or Molden file name starts with: the deck's output stem, so
      !! the files sit beside `output_<deck>.json`, then the deck's own `prefix`
      type(cube_config_t), intent(in) :: cube
      character(len=:), allocatable :: stem

      stem = "output_"//trim(get_basename())//"_"//trim(cube%prefix)
   end function cube_file_stem

   subroutine check_molden_request(settings, mol, result)
      !! Refuse, before the SCF, a Molden file the basis cannot be written to
      type(cuest_scf_settings_t), intent(in) :: settings
      type(czt_molecule_t), intent(in) :: mol
      type(calculation_result_t), intent(inout) :: result

      type(error_t) :: error

      if (.not. settings%bonding_molden) return
      if (bonding_analysis_kind(settings%bonding_analysis) /= BONDING_GMS_QUAO) return
      call check_molden_basis(mol, error)
      if (error%has_error()) then
         call result%error%set(ERROR_VALIDATION, "properties.bonding_analysis.molden: "// &
                               error%get_message())
         result%has_error = .true.
      end if
   end subroutine check_molden_request

   pure function ecp_backend_available() result(available)
      !! Whether this build can evaluate an effective core potential
      !!
      !! Always true here: the ECP integrals are libfint's, and this module is
      !! only built with it. The stub answers false.
      logical :: available
      available = .true.
   end function ecp_backend_available

   function sapt_core_bytes(nao, want_sapt2) result(bytes)
      !! Roughly what the SAPT caches will ask for at their peak, in bytes
      !!
      !! The dimer `eri` is the full `nao**4` -- no eightfold folding, since
      !! every SAPT term addresses it as four indices -- with `eri_packed` at
      !! `n_pair**2` beside it, `n_pair = nao(nao+1)/2`. SAPT2 adds one more
      !! `n_pair**2` for the copy `build_sapt2_cache` diagonalizes. Smaller
      !! intermediates are not counted, so this is a floor rather than an
      !! estimate.
      !!
      !! `real` throughout: `nao**4` at four hundred functions overflows a
      !! 32-bit integer, and the symptom would be a large basis quietly
      !! deciding it fitted.
      integer, intent(in) :: nao
      logical, intent(in) :: want_sapt2
      real(dp) :: bytes
      real(dp) :: n, n_pair

      n = real(nao, dp)
      n_pair = n*(n + 1.0_dp)/2.0_dp
      bytes = 8.0_dp*(n**4 + n_pair**2)
      if (want_sapt2) bytes = bytes + 8.0_dp*n_pair**2
   end function sapt_core_bytes

   subroutine check_sapt_fits_in_core(nao, want_sapt2, error)
      !! Refuse a SAPT run whose stored integrals cannot fit in memory
      !!
      !! Where memory cannot be read -- anything that is not Linux -- this says
      !! nothing rather than guessing.
      integer, intent(in) :: nao
      logical, intent(in) :: want_sapt2
      type(error_t), intent(inout) :: error
      real(dp) :: needed, available

      available = available_memory_bytes()
      if (available <= 0.0_dp) return

      needed = sapt_core_bytes(nao, want_sapt2)
      if (needed <= SAPT_CORE_BUDGET_SHARE*available) return

      call error%set(ERROR_VALIDATION, &
                     "sapt: the dimer basis has "//int_to_text(nao)// &
                     " functions, whose stored integrals need at least "// &
                     int_to_text(nint(needed/1.0e6_dp))//" MB, and this "// &
                     "machine has "//int_to_text(nint(available/1.0e6_dp))// &
                     " MB available. Every SAPT term contracts over the full "// &
                     "dimer tensor, so there is no direct fallback to drop to "// &
                     "-- use a smaller basis.")
   end subroutine check_sapt_fits_in_core

   pure function reuse_scf_fit(settings) result(reuse)
      !! Whether the SCF should hand its fitted tensor to the correlated step
      !!
      !! The MO transform acts on the pair index and the metric on the
      !! auxiliary one, so they commute and the SCF's fitted tensor transforms
      !! into exactly the tensor the correlation step would have built. See
      !! `build_df_mo_block`.
      !!
      !! Both halves have to be fitted, and with one auxiliary basis.
      !! Restricted, canonical MP2 only: those are the paths wired to accept it.
      !! A chain-of-spheres reference makes no such tensor.
      type(cuest_scf_settings_t), intent(in) :: settings
      logical :: reuse

      reuse = settings%density_fitting .and. settings%corr_density_fitting &
              .and. settings%run_mp2 .and. .not. settings%unrestricted &
              .and. .not. settings%local%enabled .and. .not. settings%cosx &
              .and. .not. separate_correlation_basis(settings)
   end function reuse_scf_fit

   pure function separate_correlation_basis(settings) result(separate)
      !! Whether the correlation step fits with a basis other than the reference's
      type(cuest_scf_settings_t), intent(in) :: settings
      logical :: separate

      separate = len_trim(settings%corr_aux_basis_set) > 0 .and. &
                 trim(settings%corr_aux_basis_set) /= trim(settings%aux_basis_set)
   end function separate_correlation_basis

   function eri_fits_in_core(nao) result(fits)
      !! Whether n^4 stored integrals fit in this rank's share of memory
      !!
      !! Computed in `real` rather than integer arithmetic: n^4 at four hundred
      !! functions overflows a 32-bit integer, and the symptom of that would be
      !! a large basis quietly deciding it fitted. Not `pure`: it reads the
      !! machine.
      integer, intent(in) :: nao
      logical :: fits
      real(dp) :: available, budget

      available = available_memory_bytes()
      if (available > 0.0_dp) then
         budget = min(ERI_CORE_BUDGET_CAP, ERI_CORE_BUDGET_SHARE*available)
      else
         budget = ERI_CORE_BUDGET_BLIND
      end if

      fits = 8.0_dp*real(nao, dp)**4 <= budget
   end function eri_fits_in_core

   subroutine czt_set_eri_path(name, error)
      !! Choose the four-centre integral path for the run; see `set_eri_path`
      !!
      !! Called once by the driver, on every rank, before any quartet is
      !! evaluated. The choice is global to the backend rather than carried on
      !! a settings object because every entry point here -- SCF, MakeFP,
      !! SAPT, EFP -- builds Fock matrices through the one shim.
      use mqc_czt_integrals, only: set_eri_path
      character(len=*), intent(in) :: name
      type(error_t), intent(inout) :: error

      call set_eri_path(name, error)
   end subroutine czt_set_eri_path

   pure function czt_backend_available() result(available)
      !! Whether this build can run an SCF on the CPU
      logical :: available
      available = .true.
   end function czt_backend_available

   subroutine run_czt_charges(atomic_numbers, element_symbols, coordinates, &
                              basis_name, scheme, total_charge, charges, error)
      !! Atomic charges from an RHF density, by Mulliken, CHELPG, Hirshfeld or MBIS
      !!
      !! Closed shell only; an odd electron count is refused rather than paired
      !! up.
      use pic_types, only: dp
      use mqc_czt_integrals, only: czt_molecule_t, build_czt_molecule
      use mqc_czt_charges, only: mulliken_charges, chelpg_charges
      use mqc_czt_hirshfeld, only: hirshfeld_populations
      use mqc_czt_mbis, only: mbis_populations
      use mqc_czt_rhf, only: rhf_result_t, run_czt_rhf
      integer, intent(in) :: atomic_numbers(:)
      character(len=*), intent(in) :: element_symbols(:)
      real(dp), intent(in) :: coordinates(:, :)     !! (3, n), Bohr
      character(len=*), intent(in) :: basis_name
      character(len=*), intent(in) :: scheme        !! "mulliken", "chelpg", "hirshfeld" or "mbis"
      integer, intent(in) :: total_charge
      real(dp), allocatable, intent(out) :: charges(:)
      type(error_t), intent(inout) :: error

      integer, parameter :: SCF_MAX_ITER = 100
      real(dp), parameter :: SCF_ENERGY_TOL = 1.0e-9_dp
      real(dp), parameter :: SCF_DENSITY_TOL = 1.0e-7_dp
      real(dp), parameter :: SCF_GRAD_TOL = 1.0e-7_dp
         !! Stated rather than derived from `SCF_ENERGY_TOL`, because what this
         !! routine wants is the *density* it partitions into charges, and the
         !! density error goes as the commutator rather than its square.

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      real(dp), allocatable :: overlap(:, :)
      integer :: nelec

      nelec = sum(atomic_numbers) - total_charge
      if (mod(nelec, 2) /= 0) then
         call error%set(ERROR_VALIDATION, "atomic charges come from a closed-shell "// &
                        "RHF and this system has an odd number of electrons")
         return
      end if

      call build_czt_molecule(atomic_numbers, element_symbols, coordinates, &
                              basis_name, mol, error)
      if (error%has_error()) return

      ! mqc: scf-subset -- `run_czt_charges` is a C API entry point and its
      ! signature carries no SCF settings, so there is nothing here to forward.
      ! Exposing them is an API question rather than a dropped setting; the
      ! SCF_* constants are this entry's own documented defaults.
      call run_czt_rhf(mol, nelec, SCF_MAX_ITER, SCF_ENERGY_TOL, SCF_DENSITY_TOL, &
                       .false., scf, error, grad_tol=SCF_GRAD_TOL)
      if (error%has_error()) return
      if (.not. scf%converged) then
         call error%set(ERROR_VALIDATION, "the SCF did not converge, so there is no "// &
                        "density to partition")
         return
      end if

      select case (scheme)
      case ("mulliken")
         call mol%overlap(overlap)
         call mulliken_charges(mol, scf%density, overlap, charges, error)
      case ("hirshfeld")
         call hirshfeld_populations(mol, scf%density, charges, error)
      case ("mbis")
         call mbis_populations(mol, scf%density, charges, error)
      case default
         call chelpg_charges(mol, scf%density, charges, error, &
                             total_charge=real(total_charge, dp))
      end select
   end subroutine run_czt_charges

   subroutine run_czt_mayer_bond_orders(atomic_numbers, element_symbols, coordinates, &
                                        basis_name, total_charge, orders, valences, &
                                        error)
      !! Mayer bond orders from an RHF density
      !!
      !! The ab initio counterpart to the xTB orders the same Python call
      !! offers, and the reason both exist: one is cheap enough to point at a
      !! whole system repeatedly, the other is what the cheap one is being
      !! checked against. Like `run_czt_charges` this costs a real SCF in the
      !! basis the caller names.
      !!
      !! Closed shell only; an odd electron count is refused rather than
      !! paired up. The open-shell formula is implemented and reachable from a
      !! deck -- it is this *entry* that has no unrestricted reference to hand,
      !! since it drives an RHF.
      use pic_types, only: dp
      use mqc_czt_integrals, only: czt_molecule_t, build_czt_molecule
      use mqc_czt_bond_orders, only: mayer_bond_orders, mayer_valences
      use mqc_czt_rhf, only: rhf_result_t, run_czt_rhf
      integer, intent(in) :: atomic_numbers(:)
      character(len=*), intent(in) :: element_symbols(:)
      real(dp), intent(in) :: coordinates(:, :)     !! (3, n), Bohr
      character(len=*), intent(in) :: basis_name
      integer, intent(in) :: total_charge
      real(dp), allocatable, intent(out) :: orders(:, :)
      real(dp), allocatable, intent(out) :: valences(:)
      type(error_t), intent(inout) :: error

      integer, parameter :: SCF_MAX_ITER = 100
      real(dp), parameter :: SCF_ENERGY_TOL = 1.0e-9_dp
      real(dp), parameter :: SCF_DENSITY_TOL = 1.0e-7_dp
      real(dp), parameter :: SCF_GRAD_TOL = 1.0e-7_dp
         !! Stated rather than derived, for the reason `run_czt_charges` gives:
         !! this routine consumes the density, whose error goes as the
         !! commutator and not as its square.

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      real(dp), allocatable :: overlap(:, :)
      integer :: nelec

      nelec = sum(atomic_numbers) - total_charge
      if (mod(nelec, 2) /= 0) then
         call error%set(ERROR_VALIDATION, "Mayer bond orders through this entry come "// &
                        "from a closed-shell RHF and this system has an odd number of "// &
                        "electrons")
         return
      end if

      call build_czt_molecule(atomic_numbers, element_symbols, coordinates, &
                              basis_name, mol, error)
      if (error%has_error()) return

      ! mqc: scf-subset -- a C API entry point whose signature carries no SCF
      ! settings; the SCF_* constants are this entry's documented defaults.
      call run_czt_rhf(mol, nelec, SCF_MAX_ITER, SCF_ENERGY_TOL, SCF_DENSITY_TOL, &
                       .false., scf, error, grad_tol=SCF_GRAD_TOL)
      if (error%has_error()) return
      if (.not. scf%converged) then
         call error%set(ERROR_VALIDATION, "the SCF did not converge, so there is no "// &
                        "density to take bond orders from")
         return
      end if

      call mol%overlap(overlap)
      call mayer_bond_orders(mol, scf%density, overlap, orders, error)
      if (error%has_error()) return
      call mayer_valences(orders, valences)
   end subroutine run_czt_mayer_bond_orders

   subroutine run_czt_efp(potentials, fragment_sizes, fragment_atoms, &
                          coordinates, terms, error, gradient, atom_gradient)
      !! The EFP2 interaction energy of a set of fragments the deck has placed
      !!
      !! Here rather than in the driver because every module it needs lives in
      !! the CPU backend; the stub beside this declines with the same signature.
      use pic_types, only: dp
      use mqc_program_limits, only: N_EFP_TERMS
      use mqc_czt_efp_read, only: efp_fragment_t, read_efp_potential
      use mqc_czt_efp_energy, only: efp_interaction_energy, place_fragment
      use mqc_czt_efp_rotate, only: rotate_fragment
      use mqc_czt_efp_gradient, only: efp_gradient, efp_term_values
      use mqc_rigid_gradient, only: rigid_gradient_t, shift_rotational_gradient, &
                                    spread_over_atoms
      character(len=*), intent(in) :: potentials(:)    !! One path per fragment
      integer, intent(in) :: fragment_sizes(:)
      integer, intent(in) :: fragment_atoms(:, :)      !! (max_size, n_frag), 0-based
      real(dp), intent(in) :: coordinates(:, :)        !! (3, n_atoms), Bohr
      real(dp), intent(out) :: terms(N_EFP_TERMS)
         !! electrostatics, polarization, exchange repulsion, dispersion,
         !! charge transfer, total
      type(error_t), intent(inout) :: error
      type(rigid_gradient_t), intent(out), optional :: gradient
         !! What each fragment feels, turned about its own centre of mass
      real(dp), allocatable, intent(out), optional :: atom_gradient(:, :)
         !! (3, n_atoms) the same spread over the deck's atoms; see
         !! `spread_over_atoms` for what that array is and is not

      type(efp_fragment_t), allocatable :: frags(:), as_read(:)
      real(dp), allocatable :: shifts(:, :), own(:, :)
      real(dp), allocatable :: by_term(:, :, :), by_term_turned(:, :, :)
      real(dp), allocatable :: spread_gradient(:, :), placed(:, :)
      type(rigid_gradient_t) :: rigid
      real(dp) :: rot(3, 3)
      integer :: n, k, a, natom, i, earlier

      terms = 0.0_dp
      n = size(potentials)
      allocate (frags(n), as_read(n), shifts(3, n))

      do k = 1, n
         if (len_trim(potentials(k)) == 0) then
            call error%set(ERROR_VALIDATION, "efp: a fragment carries no potential. "// &
                           "A mixed quantum/EFP system is not supported yet -- every "// &
                           "fragment needs one.")
            return
         end if
         ! A liquid names one file for every molecule. Read once and turned from
         ! there: `frags(k)` is overwritten below.
         earlier = findloc(potentials(1:k - 1) == potentials(k), .true., dim=1)
         if (earlier == 0) then
            call read_efp_potential(trim(potentials(k)), as_read(k), error)
            if (error%has_error()) return
            earlier = k
         end if
         frags(k) = as_read(earlier)

         natom = fragment_sizes(k)
         allocate (own(3, natom))
         do i = 1, natom
            a = fragment_atoms(i, k) + 1        ! stored 0-based
            own(:, i) = coordinates(:, a)
         end do
         call place_fragment(frags(k), own, rot, shifts(:, k), error)
         deallocate (own)
         if (error%has_error()) return

         ! Turn the fragment into the deck's orientation before anything reads it.
         ! Everything a potential carries is in its own frame -- the multipoles, the
         ! polarizabilities at every rank, and the localized orbitals -- so this is
         ! not optional for any term.
         call rotate_fragment(frags(k), rot, error)
         if (error%has_error()) return
      end do

      terms = efp_term_values(efp_interaction_energy(frags, shifts, error))
      if (error%has_error()) return

      if (present(gradient) .or. present(atom_gradient)) then
         call efp_gradient(frags, shifts, by_term, by_term_turned, error)
         if (error%has_error()) return
         allocate (rigid%translational(3, n), rigid%rotational(3, n), rigid%reference(3, n))
         allocate (spread_gradient(3, size(coordinates, 2)))
         spread_gradient = 0.0_dp
         do k = 1, n
            natom = fragment_sizes(k)
            placed = frags(k)%points(:, 1:natom) + spread(shifts(:, k), 2, natom)
            rigid%reference(:, k) = centre_of_mass(placed, frags(k)%mass(1:natom))
            rigid%translational(:, k) = by_term(:, N_EFP_TERMS, k)
            rigid%rotational(:, k) = &
               shift_rotational_gradient(by_term_turned(:, N_EFP_TERMS, k), &
                                         rigid%translational(:, k), shifts(:, k), &
                                         rigid%reference(:, k))
            own = spread_over_atoms(placed, rigid%translational(:, k), &
                                    rigid%rotational(:, k), rigid%reference(:, k))
            do i = 1, natom
               a = fragment_atoms(i, k) + 1
               spread_gradient(:, a) = spread_gradient(:, a) + own(:, i)
            end do
         end do
         if (present(gradient)) gradient = rigid
         if (present(atom_gradient)) call move_alloc(spread_gradient, atom_gradient)
      end if

      do k = 1, n
         call frags(k)%destroy()
      end do
      deallocate (frags, as_read, shifts)

   contains

      pure function centre_of_mass(points, mass) result(centre)
         !! Falls back on the centroid when the potential carries no mass
         real(dp), intent(in) :: points(:, :)     !! (3, n), Bohr
         real(dp), intent(in) :: mass(:)
         real(dp) :: centre(3)

         if (sum(mass) > 0.0_dp) then
            centre = matmul(points, mass)/sum(mass)
         else
            centre = sum(points, dim=2)/real(size(points, 2), dp)
         end if
      end function centre_of_mass

   end subroutine run_czt_efp
   subroutine run_czt_sapt0(z_a, sym_a, xyz_a, z_b, sym_b, xyz_b, basis_name, &
                            charge_a, charge_b, terms, error)
      !! SAPT0 between two monomers, as named physical terms
      !!
      !! Here rather than in the driver because every module it needs lives in
      !! the CPU backend; the stub beside this declines with the same signature.
      use pic_types, only: dp
      use mqc_program_limits, only: N_SAPT_TERMS
      use mqc_czt_sapt, only: sapt_molecules_t, build_sapt_molecules, sapt_terms_t, &
                              run_sapt0
      integer, intent(in) :: z_a(:), z_b(:)
      character(len=*), intent(in) :: sym_a(:), sym_b(:)
      real(dp), intent(in) :: xyz_a(:, :), xyz_b(:, :)   !! (3, n), Bohr
      character(len=*), intent(in) :: basis_name
      integer, intent(in) :: charge_a, charge_b
         !! The monomers' own charges. Required rather than optional: a caller
         !! that forgets them gets a neutral monomer and a wrong number.
      real(dp), intent(out) :: terms(N_SAPT_TERMS)
         !! Ordered by `SAPT_TERM_NAMES`
      type(error_t), intent(inout) :: error

      type(sapt_molecules_t) :: mols
      type(sapt_terms_t) :: t

      terms = 0.0_dp
      call build_sapt_molecules(z_a, sym_a, xyz_a, z_b, sym_b, xyz_b, &
                                basis_name, mols, error, &
                                charge_a=charge_a, charge_b=charge_b)
      if (error%has_error()) return
      call check_sapt_fits_in_core(mols%dimer%nao, .false., error)
      if (error%has_error()) then
         call mols%destroy()
         return
      end if
      call run_sapt0(mols, t, error)
      if (error%has_error()) then
         call mols%destroy()
         return
      end if

      terms = [t%elst10, t%exch10_s2, t%exch10, t%ind20_u, t%ind20_r, &
               t%exch_ind20_u, t%exch_ind20_r, t%disp20, t%exch_disp20, &
               t%delta_hf, t%e_int_hf, t%total]
      call mols%destroy()
   end subroutine run_czt_sapt0

   subroutine run_czt_sapt2(z_a, sym_a, xyz_a, z_b, sym_b, xyz_b, basis_name, &
                            charge_a, charge_b, terms, error)
      !! SAPT2 between two monomers: every SAPT0 term in the same slots, plus
      !! the four intramonomer-correlation corrections, the scaled
      !! exchange-induction, and its own total
      use pic_types, only: dp
      use mqc_program_limits, only: N_SAPT2_TERMS
      use mqc_czt_sapt, only: sapt_molecules_t, build_sapt_molecules, sapt_terms_t, &
                              run_sapt2
      integer, intent(in) :: z_a(:), z_b(:)
      character(len=*), intent(in) :: sym_a(:), sym_b(:)
      real(dp), intent(in) :: xyz_a(:, :), xyz_b(:, :)   !! (3, n), Bohr
      character(len=*), intent(in) :: basis_name
      integer, intent(in) :: charge_a, charge_b   !! The monomers' own charges
      real(dp), intent(out) :: terms(N_SAPT2_TERMS)
         !! Ordered by `SAPT2_TERM_NAMES`
      type(error_t), intent(inout) :: error

      type(sapt_molecules_t) :: mols
      type(sapt_terms_t) :: t

      terms = 0.0_dp
      call build_sapt_molecules(z_a, sym_a, xyz_a, z_b, sym_b, xyz_b, &
                                basis_name, mols, error, &
                                charge_a=charge_a, charge_b=charge_b)
      if (error%has_error()) return
      call check_sapt_fits_in_core(mols%dimer%nao, .true., error)
      if (error%has_error()) then
         call mols%destroy()
         return
      end if
      call run_sapt2(mols, t, error)
      if (error%has_error()) then
         call mols%destroy()
         return
      end if

      terms = [t%elst10, t%exch10_s2, t%exch10, t%ind20_u, t%ind20_r, &
               t%exch_ind20_u, t%exch_ind20_r, t%disp20, t%exch_disp20, &
               t%delta_hf, t%e_int_hf, t%total, &
               t%elst12, t%exch11, t%exch12, t%ind22, t%exch_ind22, &
               t%total_sapt2]
      call mols%destroy()
   end subroutine run_czt_sapt2

   subroutine run_czt_makefp(atomic_numbers, element_symbols, coordinates, &
                             basis_name, name, path, error, charge, verbose, &
                             aux_basis, guess, energy_tol, density_tol, grad_tol, &
                             scf_in, max_iter_in, &
                             vdwscl, dynamic_tol, dynamic_maxiter, response, &
                             allow_crap_response, response_batch, quadrupole_blocks)
      !! Build an effective fragment potential and write it
      !!
      !! Here rather than in the driver so the driver needs no knowledge of
      !! whether this build has an integral backend; the stub next to it
      !! declines with the same signature.
      use pic_types, only: dp
      use mqc_czt_efp_potential, only: efp_potential_t, make_efp_potential, &
                                       write_efp_potential
      integer, intent(in) :: atomic_numbers(:)
      character(len=*), intent(in) :: element_symbols(:)
      real(dp), intent(in) :: coordinates(:, :)     !! (3, natm), Bohr
      character(len=*), intent(in) :: basis_name
      character(len=*), intent(in) :: name          !! Fragment name for `$FRAGNAME`
      character(len=*), intent(in) :: path
      type(error_t), intent(inout) :: error
      integer, intent(in), optional :: charge   !! Net charge; a fragment may be an ion
      logical, intent(in), optional :: verbose
      character(len=*), intent(in), optional :: aux_basis
         !! Fit the response Hessian against this basis instead of building it
         !! exactly. Absent, the build is exact.
      character(len=*), intent(in), optional :: guess
         !! Initial-guess name from the deck, forwarded to the SCF. Absent leaves
         !! `make_efp_potential` on its "auto" (SAD) default.
      real(dp), intent(in), optional :: energy_tol, density_tol
         !! SCF thresholds, present only when the deck named them. Absent leaves
         !! `make_efp_potential` on the tighter pair a fragment potential needs.
      type(scf_numerics_t), intent(in), optional :: scf_in
         !! The deck's `keywords.scf`: the level shift, accelerator, DIIS
         !! subspace, linear-dependence threshold and incremental Fock building.
      integer, intent(in), optional :: max_iter_in
         !! `keywords.scf.maxiter`, present only when the deck named it.
      real(dp), intent(in), optional :: grad_tol
         !! `keywords.scf.gradient_tolerance`, present only when the deck named
         !! it.
      real(dp), intent(in), optional :: vdwscl
         !! The screening grid's van der Waals scale. This and the ones below
         !! are the `keywords.efp` group: forwarded, not read here.
      logical, intent(in), optional :: quadrupole_blocks
      real(dp), intent(in), optional :: dynamic_tol
         !! Tolerance of the dynamic response solve.
      integer, intent(in), optional :: dynamic_maxiter
         !! Iteration cap on that solve.
      integer, intent(in), optional :: response
         !! Which route that solve takes.
      logical, intent(in), optional :: allow_crap_response
         !! Accept an unconverged response instead of refusing. The potential
         !! is wrong; see `efp_config_t`.
      integer, intent(in), optional :: response_batch
         !! Densities per integral pass. Tuning only; the answer is unchanged.

      type(efp_potential_t) :: pot

      ! One call, not one per combination of present arguments: an absent
      ! optional dummy passed on as an actual argument arrives absent at the
      ! other end.
      call make_efp_potential(atomic_numbers, element_symbols, coordinates, &
                              basis_name, name, pot, error, charge=charge, &
                              verbose=verbose, aux_basis=aux_basis, guess=guess, &
                              energy_tol=energy_tol, density_tol=density_tol, &
                              grad_tol_in=grad_tol, scf_in=scf_in, &
                              max_iter_in=max_iter_in, &
                              vdwscl=vdwscl, dynamic_tol=dynamic_tol, &
                            dynamic_maxiter=dynamic_maxiter, response=response, allow_crap_response=allow_crap_response, &
                              response_batch=response_batch, quadrupole_blocks=quadrupole_blocks)
      if (error%has_error()) return
      call write_efp_potential(pot, path, error)
      call pot%destroy()
   end subroutine run_czt_makefp

   subroutine run_czt_neo(atomic_numbers, element_symbols, coordinates, basis_name, &
                          nuclear_basis, quantum, charge, energy, error, verbose, &
                          energy_tol, density_tol, max_iter, functional, grid_level, epc, &
                          scf_in)
      !! A nuclear-electronic orbital energy for the whole system, HF or DFT
      !!
      !! See `mqc_czt_neo`. Closed-shell electrons only, and only protons are
      !! quantised so far; both are refused by name rather than run.
      use mqc_czt_neo, only: neo_result_t, run_czt_neo_hf
      use mqc_scf_types, only: scf_numerics_t
      integer, intent(in) :: atomic_numbers(:)
      character(len=*), intent(in) :: element_symbols(:)
      real(dp), intent(in) :: coordinates(:, :)     !! (3, natm), Bohr
      character(len=*), intent(in) :: basis_name
      character(len=*), intent(in) :: nuclear_basis
      logical, intent(in) :: quantum(:)             !! Which atoms get orbitals
      integer, intent(in) :: charge
      real(dp), intent(out) :: energy
      type(error_t), intent(inout) :: error
      logical, intent(in), optional :: verbose
      real(dp), intent(in), optional :: energy_tol, density_tol
      integer, intent(in), optional :: max_iter
      character(len=*), intent(in), optional :: functional  !! Empty or absent is HF
      integer, intent(in), optional :: grid_level
      character(len=*), intent(in), optional :: epc         !! "17-1", "17-2", or none
      type(scf_numerics_t), intent(in), optional :: scf_in  !! How the electronic SCFs run
      integer, parameter :: DEFAULT_MAX_ITER = 100
      real(dp), parameter :: DEFAULT_ENERGY_TOL = 1.0e-9_dp
      real(dp), parameter :: DEFAULT_DENSITY_TOL = 1.0e-7_dp
      type(neo_result_t) :: result
      integer :: nelec, iterations
      real(dp) :: e_tol, d_tol
      logical :: talk

      energy = 0.0_dp
      talk = .false.
      if (present(verbose)) talk = verbose
      iterations = DEFAULT_MAX_ITER
      if (present(max_iter)) iterations = max_iter
      e_tol = DEFAULT_ENERGY_TOL
      if (present(energy_tol)) e_tol = energy_tol
      d_tol = DEFAULT_DENSITY_TOL
      if (present(density_tol)) d_tol = density_tol

      nelec = sum(atomic_numbers) - charge
      if (mod(nelec, 2) /= 0) then
         call error%set(ERROR_VALIDATION, "NEO-HF is closed-shell for now: this system "// &
                        "has an odd number of electrons")
         return
      end if
      call run_czt_neo_hf(atomic_numbers, element_symbols, coordinates, basis_name, &
                          nuclear_basis, quantum, nelec, iterations, e_tol, d_tol, talk, &
                          result, error, functional=functional, grid_level=grid_level, &
                          epc=epc, scf=scf_in)
      if (error%has_error()) return
      energy = result%energy
   end subroutine run_czt_neo

   subroutine run_czt_fmo(atomic_numbers, element_symbols, coordinates, owner, &
                          settings, esp, expansion, far_field, resppc, &
                          level, max_outer, outer_tol, scf_max_iter, &
                          scf_energy_tol, scf_density_tol, scf_drive, &
                          bond_breaking, &
                          cap_scale, energy, error, fragment_charges, monomer_sum, pair_sum, &
                          response_sum, level_sum, pair_fragments, pair_distance, &
                          pair_energy, pair_response, pair_connected, comm, &
                          detached, afo_localization, pair_separated, resdim, &
                          pieda, pieda_hl, pair_pieda, pair_ees, pair_eex, pair_ect_mix, &
                          pair_doubly_cut_neighbor, pieda_dispersion, pair_edi, &
                          edi_in_energy, dispersion, reference_fragment, monomer_energy)
      !! Run FMO2 (or EE-MBE) over a partitioned system
      !!
      !! Options arrive as plain scalars rather than the backend's own options
      !! type, so the layer above never has to see a type it cannot compile
      !! without the backend -- except `settings`, which already lives in
      !! `src`, is what an unfragmented run of the same deck would build, and
      !! is what every fragment and n-mer is solved with. Coordinates are
      !! Bohr; `owner(i)` is atom i's fragment, numbered from one with no gaps.
      use mqc_czt_fmo, only: fmo_options_t, fmo_result_t, run_fmo2
      use pic_types, only: dp
      use mqc_error, only: error_t
      use pic_mpi_lib, only: comm_t
      integer, intent(in) :: atomic_numbers(:)
      character(len=*), intent(in) :: element_symbols(:)
      real(dp), intent(in) :: coordinates(:, :)
      integer, intent(in) :: owner(:)
      type(cuest_scf_settings_t), intent(in) :: settings
         !! What every fragment and n-mer is solved for -- the method, basis
         !! and correlation settings an unfragmented run of this deck would
         !! build. `method_backend_settings` builds it.
      character(len=*), intent(in) :: esp, expansion, far_field
      real(dp), intent(in) :: resppc
      integer, intent(in) :: level
      integer, intent(in) :: max_outer
      real(dp), intent(in) :: outer_tol
      integer, intent(in) :: scf_max_iter
      real(dp), intent(in) :: scf_energy_tol, scf_density_tol
      type(scf_numerics_t), intent(in) :: scf_drive
         !! How each fragment SCF is driven. A `scf_numerics_t` rather than more
         !! scalars: it lives in `mqc_config_types`, not in this backend, so the
         !! layer above can name it without being able to compile the backend.
      character(len=*), intent(in) :: bond_breaking
      real(dp), intent(in) :: cap_scale
      real(dp), intent(out) :: energy
      type(error_t), intent(inout) :: error
      integer, intent(in), optional :: fragment_charges(:)
         !! Each fragment's net charge, indexed as `owner` numbers them. Absent
         !! means every fragment is neutral.
      real(dp), intent(out), optional :: monomer_sum
         !! `sum_I E'_I`, or the embedded monomer energies under EE-MBE
      real(dp), intent(out), optional :: pair_sum
         !! Every term of two or more fragments. Named for the level-two case;
         !! above it this holds the larger terms too.
      real(dp), intent(out), optional :: response_sum
         !! `sum Tr(dD u)` over the n-mers, already inside `pair_sum`
      real(dp), intent(out), optional, allocatable :: level_sum(:)
         !! (level): the sum of the terms with that many members. Slot one is
         !! `monomer_sum`; the rest add up to `pair_sum`.
      integer, intent(out), optional, allocatable :: pair_fragments(:, :)
         !! (2, n_pairs), the two fragments of each two-member term, numbered
         !! from one, lower first
      real(dp), intent(out), optional, allocatable :: pair_distance(:)
         !! (n_pairs), closest interatomic approach in **Angstrom**, real atoms
         !! only
      real(dp), intent(out), optional, allocatable :: pair_energy(:)
         !! (n_pairs), each pair's term of the expansion in Hartree. The pair
         !! interaction energy under the FMO expansion, a correction under
         !! EE-MBE, and neither where `pair_connected` is true.
      real(dp), intent(out), optional, allocatable :: pair_response(:)
         !! (n_pairs), `Tr(dD_IJ u_IJ)`, already inside `pair_energy`
      logical, intent(out), optional, allocatable :: pair_connected(:)
         !! (n_pairs), true where a detached bond joins the two fragments
      type(comm_t), intent(in), optional :: comm
      integer, intent(in), optional :: detached(:)
         !! 1-based detached ends of cut bonds; see `fmo_options_t%detached`
         !! Present means distribute the fragment work over this communicator.
         !! Absent means one rank does all of it.
      character(len=*), intent(in), optional :: afo_localization
         !! "er" or "boys"; see `fmo_options_t%afo_localization`. Absent keeps
         !! that default.
      logical, intent(out), optional, allocatable :: pair_separated(:)
         !! (n_pairs), true where the pair lies beyond `resdim` and its energy
         !! is electrostatics rather than an SCF
      real(dp), intent(in), optional :: resdim
         !! See `fmo_options_t%resdim`. Absent keeps its default, every pair
         !! solved.
      logical, intent(in), optional :: pieda
         !! See `fmo_options_t%pieda`. Absent keeps its default, off.
      character(len=*), intent(in), optional :: pieda_hl
         !! See `fmo_options_t%pieda_hl`. Absent keeps its default, "gamess".
      logical, intent(out), optional, allocatable :: pair_pieda(:)
         !! (n_pairs), whether `pair_ees`/`pair_eex`/`pair_ect_mix` are
         !! meaningful for that pair
      real(dp), intent(out), optional, allocatable :: pair_ees(:)
         !! (n_pairs), electrostatics; meaningless where `pair_pieda` is false
      real(dp), intent(out), optional, allocatable :: pair_eex(:)
         !! (n_pairs), exact exchange of the pair's union state
      real(dp), intent(out), optional, allocatable :: pair_ect_mix(:)
         !! (n_pairs), the residual: charge transfer, mixing and the response
      logical, intent(out), optional, allocatable :: pair_doubly_cut_neighbor(:)
         !! (n_pairs), true where `i` and `j` sit either side of a third
         !! fragment cut at two bonded atoms, so this pair's own term omits a
         !! three-body correction FMO2 does not supply -- see
         !! `warn_adjacent_cuts`
      character(len=*), intent(in), optional :: pieda_dispersion
         !! See `fmo_options_t%pieda_dispersion`. Absent keeps its default,
         !! "none".
      real(dp), intent(out), optional, allocatable :: pair_edi(:)
         !! (n_pairs), `Edi`: the correlation interaction under an MP2-family
         !! method, else the empirical dispersion interaction. Allocated only
         !! when one of them ran; meaningless where `pair_pieda` is false
      logical, intent(out), optional :: edi_in_energy
         !! Whether `pair_edi` is inside `pair_energy`; see
         !! `fmo_result_t%edi_in_energy`
      character(len=*), intent(in), optional :: dispersion
         !! See `fmo_options_t%dispersion`: `keywords.dft.dispersion` added per
         !! fragment and n-mer. Absent keeps its default, "none".
      integer, intent(in), optional :: reference_fragment
         !! See `fmo_options_t%reference_fragment`: numbered from one, and
         !! only the pairs holding it are solved. `energy` is then zero and
         !! `pair_sum` is that fragment's interaction energy. Absent or zero
         !! solves every pair.
      real(dp), intent(out), optional, allocatable :: monomer_energy(:)
         !! (n_fragments), each monomer's term `E'_I` in Hartree, numbered as
         !! `owner` numbers them; the embedded total under EE-MBE

      type(fmo_options_t) :: opts
      type(fmo_result_t) :: res
      character(len=2), allocatable :: symbols(:)
      integer :: i, k, n_pairs

      energy = 0.0_dp
      allocate (symbols(size(atomic_numbers)))
      do i = 1, size(atomic_numbers)
         symbols(i) = adjustl(element_symbols(i))
      end do

      opts%basis = trim(settings%basis_set)
      opts%method = settings
      opts%esp = esp
      opts%expansion = expansion
      opts%far_field = far_field
      opts%resppc = resppc
      opts%level = level
      opts%max_outer = max_outer
      opts%outer_tol = outer_tol
      opts%scf_max_iter = scf_max_iter
      opts%scf_energy_tol = scf_energy_tol
      opts%scf_density_tol = scf_density_tol
      opts%scf = scf_drive
      opts%bond_breaking = bond_breaking
      opts%cap_scale = cap_scale
      if (present(fragment_charges)) opts%net_charge = fragment_charges
      if (present(detached)) opts%detached = detached
      if (present(afo_localization)) opts%afo_localization = afo_localization
      if (present(resdim)) opts%resdim = resdim
      if (present(pieda)) opts%pieda = pieda
      if (present(pieda_hl)) opts%pieda_hl = pieda_hl
      if (present(pieda_dispersion)) opts%pieda_dispersion = pieda_dispersion
      if (present(dispersion)) opts%dispersion = dispersion
      if (present(reference_fragment)) opts%reference_fragment = reference_fragment

      call run_fmo2(atomic_numbers, symbols, coordinates, owner, opts, res, error, comm)
      if (error%has_error()) return
      energy = res%energy
      if (present(monomer_sum)) monomer_sum = res%monomer_sum
      if (present(pair_sum)) pair_sum = res%pair_sum
      if (present(response_sum)) response_sum = res%response_sum
      if (present(monomer_energy)) monomer_energy = res%monomer_energy
      if (present(level_sum)) then
         if (allocated(res%level_sum)) then
            level_sum = res%level_sum
         else
            level_sum = [res%monomer_sum]
         end if
      end if

      ! The pairs, flattened to plain arrays for the reason every option above
      ! is a scalar: the layer above is compiled against the stub in a build
      ! without this backend and must not need `fmo_pair_t`.
      n_pairs = 0
      if (allocated(res%pairs)) n_pairs = size(res%pairs)
      if (present(pair_fragments)) then
         allocate (pair_fragments(2, n_pairs))
         do k = 1, n_pairs
            pair_fragments(1, k) = res%pairs(k)%i
            pair_fragments(2, k) = res%pairs(k)%j
         end do
      end if
      if (present(pair_distance)) then
         allocate (pair_distance(n_pairs))
         do k = 1, n_pairs
            pair_distance(k) = res%pairs(k)%distance
         end do
      end if
      if (present(pair_energy)) then
         allocate (pair_energy(n_pairs))
         do k = 1, n_pairs
            pair_energy(k) = res%pairs(k)%energy
         end do
      end if
      if (present(pair_response)) then
         allocate (pair_response(n_pairs))
         do k = 1, n_pairs
            pair_response(k) = res%pairs(k)%response
         end do
      end if
      if (present(pair_connected)) then
         allocate (pair_connected(n_pairs))
         do k = 1, n_pairs
            pair_connected(k) = res%pairs(k)%connected
         end do
      end if
      if (present(pair_separated)) then
         allocate (pair_separated(n_pairs))
         do k = 1, n_pairs
            pair_separated(k) = res%pairs(k)%separated
         end do
      end if
      if (present(pair_pieda)) then
         allocate (pair_pieda(n_pairs))
         do k = 1, n_pairs
            pair_pieda(k) = res%pairs(k)%pieda
         end do
      end if
      if (present(pair_ees)) then
         allocate (pair_ees(n_pairs))
         do k = 1, n_pairs
            pair_ees(k) = res%pairs(k)%ees
         end do
      end if
      if (present(pair_eex)) then
         allocate (pair_eex(n_pairs))
         do k = 1, n_pairs
            pair_eex(k) = res%pairs(k)%eex
         end do
      end if
      if (present(pair_ect_mix)) then
         allocate (pair_ect_mix(n_pairs))
         do k = 1, n_pairs
            pair_ect_mix(k) = res%pairs(k)%ect_mix
         end do
      end if
      if (present(pair_doubly_cut_neighbor)) then
         allocate (pair_doubly_cut_neighbor(n_pairs))
         do k = 1, n_pairs
            pair_doubly_cut_neighbor(k) = res%pairs(k)%doubly_cut_neighbor
         end do
      end if
      ! Allocated only when dispersion actually ran: unlike `pair_ees` and its
      ! neighbours, whose meaning turns on the per-pair `pair_pieda`, `edi`'s
      ! turns on a second, run-wide switch, and a decomposed pair's `edi` is
      ! genuinely 0 either way -- allocated-but-zero and "not asked for" are
      ! not the same fact and only the allocation state can carry it to the
      ! JSON layer.
      if (present(edi_in_energy)) edi_in_energy = res%edi_in_energy
      if (present(pair_edi) .and. (trim(opts%pieda_dispersion) /= "none" .or. &
                                   res%edi_in_energy)) then
         allocate (pair_edi(n_pairs))
         do k = 1, n_pairs
            pair_edi(k) = res%pairs(k)%edi
         end do
      end if
   end subroutine run_czt_fmo

   subroutine run_czt_efmo(atomic_numbers, element_symbols, coordinates, owner, &
                           fragment_charges, settings, rcut, level, charge_transfer, &
                           induction_damping, &
                           scf_drive, scf_max_iter, scf_energy_tol, scf_density_tol, &
                           scf_grad_tol, guess, energy, terms, n_qm_pairs, n_efp_pairs, &
                           n_qm_groups, error, verbose, aux_basis, vdwscl, &
                           quadrupole_blocks, &
                           dynamic_tol, dynamic_maxiter, response, &
                           allow_crap_response, response_batch, &
                           pair_fragments, pair_distance, pair_qm, pair_energy, &
                           pair_terms, comm, bond_breaking, &
                           detached)
      !! One effective fragment molecular orbital energy, with its breakdown
      !!
      !! Options arrive as plain scalars rather than the backend's own type, so
      !! the layer above never has to see a type it cannot compile without the
      !! backend -- except `settings`, which already lives in `src`, is what an
      !! unfragmented run of the same deck would build, and is what every
      !! monomer and near group is solved with (Hartree-Fock, or MP2/RI-MP2 on
      !! top of it). Coordinates are Bohr; `owner(i)` is atom i's fragment,
      !! numbered from one with no gaps; `fragment_charges(k)` is fragment k's
      !! net charge.
      !!
      !! `terms` comes back ordered by `EFMO_TERM_NAMES` -- the sums of the
      !! energy expression with the far half reported term by term -- and
      !! `energy` is their combination with `induction_correction` subtracted,
      !! as `run_efmo` assembles it rather than as this routine re-adds it.
      use mqc_czt_efmo, only: efmo_options_t, efmo_result_t, run_efmo, &
                              efmo_pair_contribution
      use mqc_program_limits, only: N_EFMO_TERMS
      use pic_mpi_lib, only: comm_t
      use pic_types, only: dp
      use mqc_error, only: error_t
      integer, intent(in) :: atomic_numbers(:)
      character(len=*), intent(in) :: element_symbols(:)
      real(dp), intent(in) :: coordinates(:, :)     !! (3, natm), Bohr
      integer, intent(in) :: owner(:)
      integer, intent(in) :: fragment_charges(:)
      type(cuest_scf_settings_t), intent(in) :: settings
         !! What every monomer and near group is solved for -- the method,
         !! basis and correlation settings an unfragmented run of this deck
         !! would build. `method_backend_settings` builds it.
      real(dp), intent(in) :: rcut
         !! `R_cut` of eq 2, unitless. See `efmo_config_t`.
      integer, intent(in) :: level
         !! `keywords.fragmentation.level`: how far the many-body expansion of
         !! the near groups runs. Two is EFMO as published.
      logical, intent(in) :: charge_transfer
      real(dp), intent(in) :: induction_damping
         !! `a` of the Tang-Toennies-like factor that damps every induction
         !! field, pair and total alike. Zero is undamped.
      type(scf_numerics_t), intent(in) :: scf_drive
         !! How every SCF here is driven -- monomer and dimer alike. A
         !! `scf_numerics_t` rather than more scalars: it lives in
         !! `mqc_config_types`, so the layer above can name it without being
         !! able to compile this backend.
      integer, intent(in) :: scf_max_iter
      real(dp), intent(in) :: scf_energy_tol, scf_density_tol, scf_grad_tol
      character(len=*), intent(in) :: guess
      real(dp), intent(out) :: energy
      real(dp), intent(out) :: terms(N_EFMO_TERMS)
      integer, intent(out) :: n_qm_pairs, n_efp_pairs
      integer, intent(out) :: n_qm_groups
         !! Near groups of two or more fragments -- the SCFs the near half
         !! cost. Equal to `n_qm_pairs` at level two.
      type(error_t), intent(inout) :: error
      logical, intent(in), optional :: verbose
      character(len=*), intent(in), optional :: aux_basis
         !! Fit the MAKEFP response Hessian against this basis instead of
         !! building it exactly. Absent, the build is exact.
      real(dp), intent(in), optional :: vdwscl
         !! This and the ones below are the `keywords.efp` group, forwarded to
         !! every fragment's MAKEFP and not read here.
      logical, intent(in), optional :: quadrupole_blocks
      real(dp), intent(in), optional :: dynamic_tol
      integer, intent(in), optional :: dynamic_maxiter
      integer, intent(in), optional :: response
      logical, intent(in), optional :: allow_crap_response
      integer, intent(in), optional :: response_batch
      integer, intent(out), optional, allocatable :: pair_fragments(:, :)
         !! (2, n_pairs), the two fragments of each pair, **numbered from one**
         !! as the printed table and the MBE output number them. Quantum pairs
         !! first, in the order `efmo_split_pairs` built its lists.
      real(dp), intent(out), optional, allocatable :: pair_distance(:)
         !! `R_IJ`, the vdW-scaled closest approach of eq 2. Unitless.
      logical, intent(out), optional, allocatable :: pair_qm(:)
         !! True where a dimer SCF ran, false where the four effective-fragment
         !! terms were used instead.
      real(dp), intent(out), optional, allocatable :: pair_energy(:)
         !! What this pair contributed to the total, in Hartree, by the same
         !! two expressions the printed table uses: for a quantum pair
         !! `E_IJ^0 - E_I^0 - E_J^0 - E_IJ^pol`, and for a far pair the sum of
         !! its four terms. Assembled here rather than by the caller because
         !! the monomer energies the first expression needs do not leave this
         !! routine.
      real(dp), intent(out), optional, allocatable :: pair_terms(:, :)
         !! (4, n_pairs): electrostatics, dispersion, exchange repulsion and
         !! charge transfer, in that order. **Meaningful only where `pair_qm`
         !! is false**; a quantum pair has no such split and its column is
         !! zero rather than a number that could be mistaken for one.
      type(comm_t), intent(in), optional :: comm
      character(len=*), intent(in), optional :: bond_breaking
         !! `keywords.fragmentation.bond_breaking`: `"afo"` detaches each cut
         !! covalent bond with a frozen orbital, `"none"` (absent) refuses a cut.
         !! Present means spread the monomers and the quantum dimers over this
         !! communicator. Every rank gets the same total back.
      integer, intent(in), optional :: detached(:)
         !! 1-based detached ends of cut bonds

      type(efmo_options_t) :: opts
      type(efmo_result_t) :: res
      character(len=2), allocatable :: symbols(:)
      integer :: i
      integer :: k, n_pairs

      energy = 0.0_dp
      terms = 0.0_dp
      n_qm_pairs = 0
      n_efp_pairs = 0
      n_qm_groups = 0

      allocate (symbols(size(atomic_numbers)))
      do i = 1, size(atomic_numbers)
         symbols(i) = adjustl(element_symbols(i))
      end do

      opts%basis = trim(settings%basis_set)
      opts%method = settings
      opts%rcut = rcut
      opts%level = level
      opts%charge_transfer = charge_transfer
      opts%induction_damping = induction_damping
      opts%scf = scf_drive
      opts%scf_max_iter = scf_max_iter
      opts%scf_energy_tol = scf_energy_tol
      opts%scf_density_tol = scf_density_tol
      opts%scf_grad_tol = scf_grad_tol
      opts%guess = guess
      if (present(verbose)) opts%verbose = verbose
      if (present(aux_basis)) opts%aux_basis = aux_basis
      if (present(vdwscl)) opts%vdw_scale = vdwscl
      if (present(quadrupole_blocks)) opts%quadrupole_blocks = quadrupole_blocks
      if (present(dynamic_tol)) opts%dynamic_tolerance = dynamic_tol
      if (present(dynamic_maxiter)) opts%dynamic_maxiter = dynamic_maxiter
      if (present(response)) opts%response = response
      if (present(allow_crap_response)) opts%allow_crap_response = allow_crap_response
      if (present(response_batch)) opts%response_batch = response_batch
      if (present(bond_breaking)) opts%bond_breaking = bond_breaking
      if (present(detached)) opts%detached = detached

      if (present(comm)) then
         call run_efmo(atomic_numbers, symbols, coordinates, owner, fragment_charges, &
                       opts, res, error, comm=comm)
      else
         call run_efmo(atomic_numbers, symbols, coordinates, owner, fragment_charges, &
                       opts, res, error)
      end if
      if (error%has_error()) return

      energy = res%energy
      terms = [res%monomer_sum, res%nmer_correction, res%induction_correction, &
               res%far_electrostatics, res%far_dispersion, res%far_exchange_repulsion, &
               res%far_charge_transfer, res%polarization_total]
      n_qm_pairs = res%n_qm_pairs
      n_efp_pairs = res%n_efp_pairs
      n_qm_groups = res%n_qm_groups

      ! The per-pair map, flattened to plain arrays. `efmo_pair_t` stays inside
      ! the backend for the reason every other option here is a scalar: the
      ! layer above is compiled against the stub in a build without this
      ! backend and must not need a type that does not exist there.
      n_pairs = 0
      if (allocated(res%pairs)) n_pairs = size(res%pairs)
      if (present(pair_fragments)) then
         allocate (pair_fragments(2, n_pairs))
         do k = 1, n_pairs
            pair_fragments(1, k) = res%pairs(k)%i
            pair_fragments(2, k) = res%pairs(k)%j
         end do
      end if
      if (present(pair_distance)) then
         allocate (pair_distance(n_pairs))
         do k = 1, n_pairs
            pair_distance(k) = res%pairs(k)%r
         end do
      end if
      if (present(pair_qm)) then
         allocate (pair_qm(n_pairs))
         do k = 1, n_pairs
            pair_qm(k) = res%pairs(k)%qm
         end do
      end if
      if (present(pair_energy)) then
         allocate (pair_energy(n_pairs))
         do k = 1, n_pairs
            pair_energy(k) = efmo_pair_contribution(res, k)
         end do
      end if
      if (present(pair_terms)) then
         allocate (pair_terms(4, n_pairs), source=0.0_dp)
         do k = 1, n_pairs
            if (res%pairs(k)%qm) cycle
            pair_terms(1, k) = res%pairs(k)%electrostatics
            pair_terms(2, k) = res%pairs(k)%dispersion
            pair_terms(3, k) = res%pairs(k)%exchange_repulsion
            pair_terms(4, k) = res%pairs(k)%charge_transfer
         end do
      end if
   end subroutine run_czt_efmo
   subroutine run_czt_hf(settings, fragment, result, want_gradient, want_hessian)
      !! Closed-shell HF for one fragment, on the CPU
      use mqc_czt_bond_orders, only: mayer_valences, print_mayer_report, &
                                     scheme_bond_orders, bond_order_heading
      use mqc_czt_iao, only: build_iao, iao_charges, ibo_localize, ibo_populations, &
                             print_ibo_report
      use mqc_czt_natural_orbitals, only: natural_occupation_summary_t, &
                                          density_natural_orbitals, &
                                          summarize_natural_occupations, &
                                          print_natural_orbital_report
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      type(calculation_result_t), intent(inout) :: result
      logical, intent(in), optional :: want_gradient
      logical, intent(in), optional :: want_hessian
         !! Ask for the analytic Hessian. **Not a promise that one comes back.**
         !! A request this routine cannot honour leaves `result%has_hessian`
         !! false and sets no error; the caller is expected to fall back to
         !! finite differences.

      ! `aux` and `xc` are targets because the gradient takes both as optional
      ! arguments, and a disassociated pointer is how "this SCF fitted nothing"
      ! and "this SCF had no functional" are said.
      type(czt_molecule_t) :: mol, corr_aux
      type(czt_molecule_t), target :: aux
      type(czt_molecule_t), pointer :: aux_arg
      type(rhf_result_t) :: scf
      type(pcm_context_t) :: pcm_ctx
      type(error_t) :: error
      character(len=MAX_ELEMENT_SYMBOL_LEN), allocatable :: symbols(:)
      integer :: iatom, diis_size, guess_kind, accel_kind
      integer :: nelec        !! Valence electrons: fragment%nelec less any ECP core
      logical :: accel_ok, accel_second_order, use_second_order
      logical :: accel_gdm, use_gdm
      type(scf_convergence_t) :: scf_conv
      type(scf_numerics_t) :: ladder_scf
      logical :: conv_ok
      logical :: unrestricted, do_gradient, do_hessian, dh_analytic
      logical :: rohf
      logical :: pcm_pte, pcm_ptd
      logical :: relaxed_analysis
         !! `properties.density` is "relaxed" and charges or bond orders were asked for
         !! Which `keywords.pcm.correlation` scheme a solvated MP2 runs under
      logical :: df_analytic
      logical :: full_rank
      logical :: mp2_df_reference
         !! A fitted reference whose Hessian has an analytic route
      character(len=:), allocatable :: hessian_fallback
         !! Set when a covered analytic Hessian could not be built and the
         !! semi-numerical path takes over; the reason, for the one warning
      ! Left unallocated for the guesses that need no free-atom solutions. An
      ! unallocated allocatable passed to an optional dummy is an absent
      ! argument, so the SCF calls below need no branching on which guess ran.
      real(dp), allocatable :: guess_a(:, :), guess_b(:, :), guess_total(:, :)
      type(error_t) :: guess_error
      type(error_t) :: analysis_error
      type(xc_context_t), target :: xc
      type(xc_context_t), pointer :: xc_arg
      type(xc_reference_t), allocatable :: xc_refs(:)
      integer :: iref
      logical :: kohn_sham
      type(timer_type) :: grad_clock
      type(timing_report_t) :: cc_grad_phases
         !! The coupled cluster gradient's three phases, for one table
      real(dp), allocatable :: scf_b_ao(:, :)
         !! The SCF's fitted tensor, taken over rather than freed when a fitted
         !! correlated step follows. See `reuse_scf_fit` for when that is.
      logical :: keep_fit

      character(len=MAX_LINE_LENGTH) :: line

      do_gradient = .false.
      if (present(want_gradient)) do_gradient = want_gradient
      do_hessian = .false.
      if (present(want_hessian)) do_hessian = want_hessian

      ! A coupled cluster gradient exists for one combination, and the rest
      ! are refused once the reference is known, a few lines down.
      ! An MP2 gradient is never refused here, frozen core or not. Four
      ! combinations of what is fitted, each a different energy with a
      ! different gradient, and all four implemented: exact reference with
      ! exact correlation is `czt_mp2_gradient`, exact reference with
      ! fitted correlation is an `ri-mp2` deck and `czt_ri_mp2_gradient`,
      ! and `keywords.scf.density_fitting` on either fits the reference too.
      ! The frozen count is resolved in the MP2 block below and passed to
      ! whichever routine the deck selects.

      ! Same rule the GPU backend applies: an odd electron count or a
      ! multiplicity above one has no restricted solution to find, whatever the
      ! keyword says.
      unrestricted = (fragment%multiplicity /= 1) .or. (mod(fragment%nelec, 2) /= 0) &
                     .or. settings%unrestricted
      ! A restricted open shell runs through the unrestricted driver and comes
      ! back shaped as an unrestricted result, so `unrestricted` stays true
      ! and everything that reads two spin densities reads these. On a closed
      ! shell the keyword asks for what the restricted path already is.
      rohf = settings%restricted_open .and. &
             ((fragment%multiplicity /= 1) .or. (mod(fragment%nelec, 2) /= 0))
      if (rohf) then
         block
            character(len=:), allocatable :: why

            ! Each of these would run, on the unrestricted formulas, and be
            ! wrong: they assume each spin's Fock matrix is diagonal in that
            ! spin's orbitals, which here holds only inside the occupied and
            ! virtual blocks.
            why = ""
            if (settings%run_mp2) then
               why = "MP2 over a restricted open-shell reference needs the singles "// &
                     "its off-diagonal Fock blocks bring in, which are not built"
            else if (settings%run_cc) then
               why = "coupled cluster over a restricted open-shell reference has "// &
                     "not been validated"
            else if (settings%excited%enabled) then
               why = "excited states over a restricted open-shell reference need "// &
                     "its own response equations"
            else if (settings%stability) then
               why = "the stability analysis is closed-shell only"
            else if (allocated(settings%fukui_population)) then
               why = "the Fukui functions' ionised states are run unrestricted"
            end if
            if (len(why) > 0) then
               call result%error%set(ERROR_VALIDATION, "model.restricted_open: "// &
                                     why//". Use model.unrestricted, or run the "// &
                                     "reference alone.")
               result%has_error = .true.
               return
            end if
         end block
      end if
      if (settings%run_f12) then
         block
            character(len=:), allocatable :: why

            why = f12_decline_reason(settings, unrestricted, do_gradient, do_hessian)
            if (len(why) > 0) then
               call result%error%set(ERROR_VALIDATION, "F12 methods are implemented as an "// &
                                     "energy, over a closed-shell non-relativistic "// &
                                     "all-electron reference, and not for "//why//".")
               result%has_error = .true.
               return
            end if
         end block
      end if
      if (settings%local%enabled .or. separate_correlation_basis(settings)) then
         block
            character(len=:), allocatable :: why

            why = local_correlation_refusal(settings, unrestricted, do_gradient, do_hessian)
            if (len(why) == 0) then
               why = separate_basis_refusal(settings, do_gradient, do_hessian)
            end if
            if (len(why) > 0) then
               call result%error%set(ERROR_VALIDATION, why)
               result%has_error = .true.
               return
            end if
         end block
      end if
      pcm_pte = settings%pcm%enabled .and. trim(settings%pcm%correlation) == "pte"
      pcm_ptd = settings%pcm%enabled .and. trim(settings%pcm%correlation) == "ptd"

      ! The shielding implemented is closed-shell Hartree-Fock's or
      ! Kohn-Sham's with exact integrals. Each of these would run and return
      ! that formula's number for a wave function it does not describe.
      if (settings%nmr_shielding) then
         block
            character(len=:), allocatable :: why

            why = ""
            if (unrestricted) then
               why = "an open shell needs the spin-resolved response and the "// &
                     "terms the unpaired spin adds"
            else if (settings%run_mp2 .or. settings%run_cc) then
               why = "a correlated shielding needs that method's own response "// &
                     "to the field"
            else if (settings%density_fitting) then
               why = "a density-fitted reference needs the field derivative of "// &
                     "the fitted integrals"
            else if (len_trim(settings%ecp_set) > 0) then
               why = "an effective core potential's field derivative is not built"
            end if
            if (len(why) > 0) then
               call result%error%set(ERROR_VALIDATION, "properties.nmr is implemented "// &
                                     "for closed-shell Hartree-Fock and Kohn-Sham "// &
                                     "with exact integrals: "//why//".")
               result%has_error = .true.
               return
            end if
         end block
      end if

      if (settings%spin_spin_coupling) then
         block
            character(len=:), allocatable :: why

            why = ""
            if (unrestricted) then
               why = "an open shell needs the spin-resolved response"
            else if (settings%run_mp2 .or. settings%run_cc) then
               why = "a correlated coupling needs that method's own response"
            else if (settings%density_fitting) then
               why = "the triplet response is not applied through a fitted tensor"
            else if (len_trim(settings%ecp_set) > 0) then
               why = "an effective core potential removes the core density the "// &
                     "contact term is made of"
            else if (fragment%n_caps > 0 .or. any(fragment%ghost_mask())) then
               why = "capped and ghosted fragments are not handled"
            end if
            if (len(why) > 0) then
               call result%error%set(ERROR_VALIDATION, "properties.spin_spin_coupling "// &
                                     "is implemented for closed-shell Hartree-Fock and "// &
                                     "Kohn-Sham with exact integrals: "//why//".")
               result%has_error = .true.
               return
            end if
         end block
      end if

      ! The field gradient is an expectation value of the reference's
      ! density, taken here on the closed-shell path. Each of these would
      ! run and return a number for a density, a core or a set of charges
      ! that is not the molecule's.
      if (settings%electric_field_gradient) then
         block
            character(len=:), allocatable :: why

            why = ""
            if (unrestricted) then
               why = "it is not computed on the open-shell path"
            else if (settings%run_mp2 .or. settings%run_cc) then
               why = "a correlated field gradient needs that method's relaxed density"
            else if (len_trim(settings%ecp_set) > 0) then
               why = "an effective core potential removes the core whose "// &
                     "polarisation is much of the gradient at that nucleus"
            else if (fragment%n_caps > 0 .or. any(fragment%ghost_mask())) then
               why = "capped and ghosted fragments are not handled"
            end if
            if (len(why) > 0) then
               call result%error%set(ERROR_VALIDATION, "properties.electric_field_gradient "// &
                                     "is implemented for closed-shell Hartree-Fock and "// &
                                     "Kohn-Sham: "//why//".")
               result%has_error = .true.
               return
            end if
         end block
      end if

      ! The polarizability is the closed-shell coupled-perturbed response to a
      ! uniform field, over exact integrals and in the gas phase. Each of
      ! these would run and return that response for a wave function, an
      ! operator or an environment it does not describe.
      if (settings%polarizability) then
         block
            character(len=:), allocatable :: why

            why = ""
            if (unrestricted) then
               why = "an open shell needs the spin-resolved response"
            else if (settings%run_mp2 .or. settings%run_cc) then
               why = "a correlated polarizability needs that method's own response"
            else if (settings%density_fitting) then
               why = "the response operator is not built from the fitted tensor "// &
                     "the reference was converged with"
            else if (settings%pcm%enabled) then
               why = "the surface charges respond to the field and that response "// &
                     "is not in the operator"
            else if (len_trim(settings%ecp_set) > 0) then
               why = "it has not been validated with an effective core potential"
            end if
            if (len(why) > 0) then
               call result%error%set(ERROR_VALIDATION, "properties.polarizability "// &
                                     "is implemented for closed-shell Hartree-Fock and "// &
                                     "Kohn-Sham with exact integrals in the gas phase: "// &
                                     why//".")
               result%has_error = .true.
               return
            end if
         end block
      end if

      ! Raman activities need the closed-shell polarizability's Cartesian
      ! derivatives over exact integrals, and ride on the analytic Hessian's
      ! branch below. Anything that would take the Hessian elsewhere, or that
      ! the routes to those derivatives do not carry, is refused rather than
      ! left to run without them.
      if (settings%raman) then
         block
            character(len=:), allocatable :: why

            why = ""
            if (unrestricted) then
               why = "an open shell needs an unrestricted polarizability"
            else if (settings%run_mp2 .or. settings%run_cc) then
               why = "a correlated polarizability is not built"
            else if (settings%density_fitting) then
               why = "the polarizability derivatives are not built over fitted "// &
                     "integrals"
            else if (settings%pcm%enabled) then
               why = "the polarizability derivatives carry no continuum"
            else if (len_trim(settings%ecp_set) > 0) then
               why = "the polarizability derivatives carry no effective core "// &
                     "potential"
            else if (any(fragment%ghost_mask())) then
               why = "ghosted fragments are not handled"
            else if (fragment%n_caps > 0 .and. &
                     settings%raman_method == RAMAN_METHOD_DISPLACEMENTS) then
               ! The other two routes work at the one geometry the fragment
               ! was built at, caps and all.
               why = "a capped fragment is not rebuilt at displaced geometries; "// &
                     "use the analytic or the finite-field method"
            else if (settings%hessian_method /= HESSIAN_METHOD_ANALYTIC) then
               why = "it accompanies the analytic Hessian"
            else if ((settings%second_order .or. settings%gdm) &
                     .and. (settings%raman_method /= RAMAN_METHOD_ANALYTIC &
                            .or. len_trim(settings%functional) > 0)) then
               ! The analytic route reads the reference's own orbitals and
               ! runs no further SCF; the two differenced routes do.
               why = "the differenced references are converged by DIIS alone, and "// &
                     "could land on another solution than a second-order or "// &
                     "direct-minimisation reference"
            end if
            if (len(why) > 0) then
               call result%error%set(ERROR_VALIDATION, "properties.raman is implemented "// &
                                     "for closed-shell Hartree-Fock and Kohn-Sham with "// &
                                     "exact integrals: "//why//".")
               result%has_error = .true.
               return
            end if
         end block
      end if

      ! Natural orbitals are those of the most complete one-particle density
      ! the method has, and `properties.density: "relaxed"` asks the charges
      ! and bond orders for the same one. For a correlated method that is a
      ! relaxed density, and only closed-shell RI-MP2 builds one here; the
      ! rest are refused rather than handed the reference's numbers under a
      ! correlated heading.
      ! Intrinsic orbitals are built from a set of occupied orbitals: one for a
      ! closed shell, one per spin for an unrestricted reference.
      if (settings%intrinsic_orbitals) then
         if (settings%run_mp2 .or. settings%run_cc) then
            call result%error%set(ERROR_VALIDATION, "properties.intrinsic_orbitals is "// &
                                  "implemented for a Hartree-Fock or Kohn-Sham "// &
                                  "reference: the intrinsic atomic orbitals are built "// &
                                  "from its occupied orbitals, and a correlated wave "// &
                                  "function has no such set.")
            result%has_error = .true.
            return
         end if
      end if
      relaxed_analysis = trim(settings%properties_density) == "relaxed" &
                         .and. (allocated(settings%charges_scheme) &
                                .or. allocated(settings%bond_order_scheme) &
                                .or. bonding_analysis_kind(settings%bonding_analysis) &
                                == BONDING_GMS_QUAO)
      if (trim(settings%properties_density) == "relaxed" &
          .and. bonding_analysis_kind(settings%bonding_analysis) == BONDING_GMS_QUAO &
          .and. (settings%bonding_energy .or. settings%bonding_no_sharing &
                 .or. settings%bonding_adaptation_split)) then
         ! The resolution contracts a two-particle density with the integrals,
         ! and a relaxed MP2 density is a one-particle one.
         call result%error%set(ERROR_VALIDATION, "properties.bonding_analysis."// &
                               "energy_decomposition (or no_sharing, or "// &
                               "adaptation_split) with "// &
                               "properties.density 'relaxed': the energy resolution "// &
                               "needs a two-particle density, and the relaxed MP2 "// &
                               "density is a one-particle one. The orbitals, "// &
                               "populations and bond orders run on it; the energy "// &
                               "resolution needs a CASSCF or ORMAS wave function.")
         result%has_error = .true.
         return
      end if
      if (trim(settings%properties_density) == "relaxed" .and. .not. settings%run_mp2) then
         call result%error%set(ERROR_VALIDATION, "properties.density 'relaxed' names a "// &
                               "correlated method's relaxed density, and this "// &
                               "calculation has none: it is built for closed-shell "// &
                               "'ri-mp2' only. Remove it to analyse the reference.")
         result%has_error = .true.
         return
      end if
      if (settings%natural_orbitals .or. relaxed_analysis) then
         if (settings%run_cc) then
            call result%error%set(ERROR_VALIDATION, "properties.natural_orbitals with "// &
                                  "coupled cluster: no coupled-cluster one-particle "// &
                                  "density is exposed for analysis. Use 'ri-mp2', or "// &
                                  "ask for the reference's on a Hartree-Fock deck.")
            result%has_error = .true.
            return
         end if
         if (settings%run_mp2) then
            if (.not. settings%corr_density_fitting .or. unrestricted &
                .or. settings%scs_ss /= 1.0_dp .or. settings%scs_os /= 1.0_dp) then
               call result%error%set(ERROR_VALIDATION, "an analysis of the relaxed MP2 "// &
                                     "density (properties.natural_orbitals, or "// &
                                     "properties.density 'relaxed') needs closed-shell "// &
                                     "'ri-mp2': conventional, spin-scaled and "// &
                                     "unrestricted MP2 build no relaxed density here.")
               result%has_error = .true.
               return
            end if
            if (pcm_pte) then
               call result%error%set(ERROR_VALIDATION, "an analysis of the relaxed MP2 "// &
                                     "density under keywords.pcm.correlation 'pte': "// &
                                     "the relaxed density's response equations do not "// &
                                     "carry the continuum. Use 'ptd', whose density is "// &
                                     "the gas-phase one, or no continuum.")
               result%has_error = .true.
               return
            end if
         end if
      end if

      if (do_gradient .and. settings%run_cc) then
         block
            character(len=:), allocatable :: why
            why = cc_gradient_decline_reason(settings, unrestricted)
            if (len(why) > 0) then
               call result%error%set(ERROR_VALIDATION, "the coupled cluster gradient is "// &
                                     "implemented for RI-CCSD and RI-CCSD(T) over a closed-shell "// &
                                     "reference with exact integrals, and not for "// &
                                     why//". Run that as an energy.")
               result%has_error = .true.
               return
            end if
         end block
      end if

      ! Continuum solvation on this backend is an *energy*: the surface charges
      ! enter every SCF iteration and the total, but their derivative does not
      ! exist here, so an analytic gradient would come back converged,
      ! plausible and missing the solvent's pull on every atom. Each
      ! combination is refused by name rather than run in a quietly mixed phase.
      if (settings%pcm%enabled) then
         if (do_gradient) then
            call result%error%set(ERROR_VALIDATION, "the PCM nuclear gradient is not "// &
                                  "implemented on the CPU backend -- the energy is, but "// &
                                  "its cavity and charge-response derivative terms are "// &
                                  "not built. Run the energy here, or the gradient on "// &
                                  "the cuEST backend, which has them.")
            result%has_error = .true.
            return
         end if
         if (settings%run_cc) then
            call result%error%set(ERROR_VALIDATION, "coupled cluster with a continuum "// &
                                  "solvent is not implemented on the CPU backend. "// &
                                  "keywords.pcm.correlation covers MP2 only. Run the "// &
                                  "SCF with keywords.pcm, or the correlation without it.")
            result%has_error = .true.
            return
         end if
         if (settings%run_mp2 .and. .not. (pcm_pte .or. pcm_ptd)) then
            call result%error%set(ERROR_VALIDATION, "MP2 with a continuum solvent needs "// &
                                  "the scheme named: which density the solvent responds "// &
                                  "to is a choice, and the two give different energies. "// &
                                  "Set keywords.pcm.correlation to 'pte' (solvated "// &
                                  "reference, reaction field left at the Hartree-Fock "// &
                                  "level) or 'ptd' (gas-phase MP2, solvation evaluated "// &
                                  "with its relaxed density).")
            result%has_error = .true.
            return
         end if
         if ((pcm_pte .or. pcm_ptd) .and. .not. settings%run_mp2) then
            call result%error%set(ERROR_VALIDATION, "keywords.pcm.correlation '"// &
                                  trim(settings%pcm%correlation)//"' names how a "// &
                                  "correlated method meets the continuum, and this "// &
                                  "calculation runs none. Remove it, or use an MP2 "// &
                                  "method.")
            result%has_error = .true.
            return
         end if
         if (pcm_ptd) then
            ! The relaxed density is the unscaled fitted MP2's, closed shell.
            if (.not. settings%corr_density_fitting) then
               call result%error%set(ERROR_VALIDATION, "keywords.pcm.correlation 'ptd' "// &
                                     "takes the relaxed density from the fitted MP2 "// &
                                     "gradient code. Use method 'ri-mp2' with an "// &
                                     "auxiliary basis.")
               result%has_error = .true.
               return
            end if
            if (settings%scs_ss /= 1.0_dp .or. settings%scs_os /= 1.0_dp) then
               call result%error%set(ERROR_VALIDATION, "keywords.pcm.correlation 'ptd' "// &
                                     "needs the relaxed density of the energy it "// &
                                     "solvates, and a spin-scaled MP2 has none built. "// &
                                     "Use 'ri-mp2', or 'pte', which needs no density.")
               result%has_error = .true.
               return
            end if
            if (unrestricted) then
               call result%error%set(ERROR_VALIDATION, "keywords.pcm.correlation 'ptd' "// &
                                     "needs a closed-shell reference: the unrestricted "// &
                                     "MP2 relaxed density is not built.")
               result%has_error = .true.
               return
            end if
            if (allocated(settings%fukui_population)) then
               call result%error%set(ERROR_VALIDATION, "Fukui functions with "// &
                                     "keywords.pcm.correlation 'ptd': the reference "// &
                                     "and its ions would run in the gas phase. Use "// &
                                     "'pte'.")
               result%has_error = .true.
               return
            end if
         end if
         ! The Fukui ions take the same continuum the neutral did, and it is
         ! equilibrium solvation in all three states, so what comes out is the
         ! adiabatic quantity -- the solvent relaxes around each charge state.
         ! A vertical IP would freeze the slow polarisation at the neutral's
         ! value, which needs an optical dielectric `pcm_config_t` does not
         ! carry.
         ! `no_sharing` on its own switches the atom and atom-pair tables on
         ! inside the analysis, so it is the same request as the other two.
         if (bonding_analysis_kind(settings%bonding_analysis) == BONDING_GMS_QUAO &
             .and. (settings%bonding_energy .or. settings%bonding_no_sharing &
                    .or. settings%bonding_adaptation_split)) then
            call result%error%set(ERROR_VALIDATION, "properties.bonding_analysis."// &
                                  "energy_decomposition, no_sharing and "// &
                                  "adaptation_split under keywords.pcm: the energy "// &
                                  "resolution rebuilds its atom energies from "// &
                                  "gas-phase operators and would drop the dielectric "// &
                                  "term without saying so. Not wired up; run it "// &
                                  "without keywords.pcm.")
            result%has_error = .true.
            return
         end if
      end if

      ! Chain-of-spheres exchange is an energy of a restricted reference and
      ! nothing more yet. Each thing downstream of the SCF that would rebuild
      ! an exchange matrix its own way is refused here rather than left to mix
      ! two different exchanges in one number.
      if (settings%cosx) then
         block
            character(len=:), allocatable :: why
            why = cosx_decline_reason(settings, unrestricted, do_gradient, do_hessian)
            if (len(why) > 0) then
               call result%error%set(ERROR_VALIDATION, "chain-of-spheres exchange "// &
                                     "(keywords.scf.exchange 'cosx') is not "// &
                                     "implemented with "//why//". Set "// &
                                     "keywords.scf.exchange to 'exact' for this run.")
               result%has_error = .true.
               return
            end if
         end block
      end if

      ! A fitted unrestricted reference is an SCF and its gradient. Nothing
      ! correlated has been run over one, so those are refused by name rather
      ! than handed orbitals whose Fock matrix they would rebuild from exact
      ! integrals.
      if (unrestricted .and. settings%density_fitting .and. settings%run_cc) then
         call result%error%set(ERROR_VALIDATION, "coupled cluster over a density-fitted "// &
                               "unrestricted reference is not implemented. Run the "// &
                               "reference without keywords.scf.density_fitting.")
         result%has_error = .true.
         return
      end if

      ! One unrestricted MP2 gradient exists: fitted correlation over an exact
      ! reference, `czt_uri_mp2_gradient`. The conventional one would need the
      ! four-index two-particle density per spin pair, and a fitted reference
      ! a fitted coupled-perturbed operator for two spins; neither is built.
      ! The semi-numerical Hessian differences whichever gradient there is.
      if (settings%run_mp2 .and. unrestricted .and. (do_gradient .or. do_hessian)) then
         if (.not. settings%corr_density_fitting) then
            call result%error%set(ERROR_VALIDATION, "the gradient of conventional MP2 "// &
                                  "over an unrestricted reference is not implemented. "// &
                                  "Ask for 'ri-mp2', whose unrestricted gradient is, "// &
                                  "or set driver to 'Energy'.")
            result%has_error = .true.
            return
         end if
         if (settings%density_fitting) then
            call result%error%set(ERROR_VALIDATION, "the gradient of RI-MP2 over a "// &
                                  "density-fitted unrestricted reference is not "// &
                                  "implemented: its response equations would need the "// &
                                  "fitted unrestricted operator. Run the reference "// &
                                  "without keywords.scf.density_fitting, or set driver "// &
                                  "to 'Energy'.")
            result%has_error = .true.
            return
         end if
      end if
      ! sf-X2C-1e changes the core Hamiltonian and nothing else, which the SCF
      ! and the correlated energies built on it take as they are. What needs
      ! the Hamiltonian's derivative, or a property operator transformed to
      ! the same picture, would run and return a non-relativistic answer.
      if (trim(settings%relativistic) == "sfx2c1e") then
         block
            character(len=:), allocatable :: what

            what = ""
            ! No gradient and no Hessian is refused here: the analytic Hessian
            ! declines below (it needs the second derivative of the X2C core
            ! Hamiltonian, which is not built) and the caller differences the
            ! analytic gradient, which is.
            if (settings%nmr_shielding .or. settings%spin_spin_coupling) then
               what = "NMR properties (the magnetic operators are not transformed "// &
                      "to the X2C picture)"
            else if (settings%electric_field_gradient) then
               what = "the electric field gradient (its operator is not "// &
                      "transformed to the X2C picture)"
            else if (settings%polarizability .or. settings%raman) then
               what = "the polarizability or Raman activities (not validated with "// &
                      "the X2C Hamiltonian)"
            else if (settings%excited%enabled .and. &
                     trim(settings%excited%method) == "sf-tda") then
               ! TDA and RPA, restricted and unrestricted, hold PySCF references
               ! over X2C; spin-flip TDA has none yet.
               what = "spin-flip TDA (not validated with the X2C Hamiltonian)"
            else if (settings%bonding_energy .or. settings%bonding_no_sharing &
                     .or. settings%bonding_adaptation_split) then
               ! The orbitals, populations and bond orders are overlaps and
               ! run as they are, against a minimal basis made with the same
               ! Hamiltonian; the kinetic bond orders take the X2C kinetic
               ! energy from the molecule. The energy resolution is different:
               ! it needs each nucleus's attraction in the X2C picture.
               what = "the energy resolution of the bonding analysis "// &
                      "(properties.bonding_analysis.energy_decomposition, "// &
                      "no_sharing and adaptation_split: the nuclear attraction "// &
                      "is not resolved nucleus "// &
                      "by nucleus in the X2C picture)"
            else if (allocated(settings%charges_scheme)) then
               if (trim(settings%charges_scheme) == "hirshfeld") then
                  what = "Hirshfeld charges (the free-atom densities are "// &
                         "non-relativistic)"
               end if
            end if
            ! Apart from the chain above, since both can be asked for at once
            ! and the Fukui indices take Hirshfeld by default.
            if (len(what) == 0 .and. allocated(settings%fukui_population)) then
               if (trim(settings%fukui_population) == "hirshfeld") then
                  what = "Fukui indices over Hirshfeld populations (the free-atom "// &
                         "densities are non-relativistic; 'chelpg' and 'mulliken' "// &
                         "use none)"
               end if
            end if
            if (len(what) > 0) then
               call result%error%set(ERROR_VALIDATION, "model.relativistic 'sfx2c1e' "// &
                                     "gives energies from Hartree-Fock, DFT and the "// &
                                     "correlated methods on them; "//what// &
                                     " is not implemented with it.")
               result%has_error = .true.
               return
            end if
         end block
      end if

      allocate (symbols(fragment%n_atoms))
      do iatom = 1, fragment%n_atoms
         symbols(iatom) = element_number_to_symbol(fragment%element_numbers(iatom))
      end do

      ! `ghost` present and all-false is the same molecule as no ghost at all,
      ! so an ordinary fragment is unaffected -- and the AO count and ordering
      ! are identical either way, which is what makes the counterpoise
      ! difference meaningful.
      call build_czt_molecule(fragment%element_numbers, symbols, &
                              fragment%coordinates, trim(settings%basis_set), &
                              mol, error, ghost=fragment%ghost_mask(), &
                              force_cartesian=settings%cartesian, &
                              ecp_name=trim(settings%ecp_set))
      if (error%has_error()) then
         call result%error%set(ERROR_VALIDATION, error%get_message())
         result%has_error = .true.
         return
      end if
      call check_molden_request(settings, mol, result)
      if (result%has_error) then
         call mol%destroy()
         return
      end if
      if (trim(settings%relativistic) == "sfx2c1e") then
         ! From here on `mol%core_hamiltonian` is the X2C one, for the SCF and
         ! for every correlated method that reads it.
         call apply_sfx2c1e(mol, error)
         if (error%has_error()) then
            call result%error%set(ERROR_VALIDATION, error%get_message())
            result%has_error = .true.
            call mol%destroy()
            return
         end if
         call logger%info("Scalar relativity: spin-free X2C-1e core Hamiltonian")
      end if

      ! The electrons the SCF actually solves for: an ECP replaced the core, and
      ! `fragment` cannot know that, being built before any basis or potential
      ! is read.
      !
      ! Every use below this point is the valence count. The parity test further
      ! up is not, and does not need to be: a core is a closed shell, so
      ! `core_electrons` is always even.
      nelec = fragment%nelec - sum(mol%core_electrons)
      if (nelec < 0) then
         call result%error%set(ERROR_VALIDATION, "the effective core potential "// &
                               "replaces more electrons than the fragment has")
         result%has_error = .true.
         call mol%destroy()
         return
      end if

      ! The SCF banner below reports the basis but not who it is solving for,
      ! so a charged or open-shell fragment would read identically to a neutral
      ! one. Same integers the breakdown CSV carries.
      call logger%verbose("charge "//int_to_text(fragment%charge)// &
                          ", multiplicity "//int_to_text(fragment%multiplicity)// &
                          ", electrons "//int_to_text(nelec))

      ! ---- can the bonding analysis this deck asks for run at all? ----------
      !
      ! Asked here, with the molecule built and nothing converged: whether the
      ! minimal basis exists, holds these elements and shares the molecule's
      ! Hamiltonian, and whether the adaptation split can take this molecule,
      ! are all settled by the deck. Left to the analysis they came back as a
      ! warning after a converged SCF, on a run that then exited cleanly
      ! without the thing it was asked for.
      if (bonding_analysis_kind(settings%bonding_analysis) == BONDING_GMS_QUAO) then
         call check_bonding_request(settings, fragment, mol, nelec, &
                                    is_open_shell(fragment) .and. &
                                    .not. takes_open_shell(settings, fragment), error)
         if (error%has_error()) then
            call result%error%set(ERROR_VALIDATION, error%get_message())
            result%has_error = .true.
            call mol%destroy()
            return
         end if
      end if

      diis_size = settings%diis_size
      if (.not. settings%use_diis) diis_size = 0

      ! ---- which accelerator, and does it finish second order? --------------
      !
      ! Parsed here rather than beside the other SCF settings because the
      ! refusals below need the answer: `accelerator: soscf` is the same
      ! request as `second_order: true`, so it has to be visible before
      ! anything decides whether this reference can take a Newton step. The
      ! name itself is refused further down, where every other misspelled
      ! keyword is, so the order the messages come out in does not move.
      call parse_accelerator_name(settings%accelerator, accel_kind, accel_ok, &
                                  accel_second_order, accel_gdm)
      use_second_order = settings%second_order .or. accel_second_order
      use_gdm = settings%gdm .or. accel_gdm

      ! ---- can this reference answer the stability question? ----------------
      !
      ! Refused here rather than where the analysis runs, which is after the
      ! SCF: a deck that asked for something this binary cannot do should not
      ! find that out at the end of a converged calculation. The failure below
      ! is the one knowable in advance; a Fock build that fails during the
      ! analysis itself is warned about and dropped, further down, because by
      ! then the energy is already right.
      if (settings%stability) then
         if (unrestricted) then
            call result%error%set(ERROR_VALIDATION, "keywords.scf.stability examines "// &
                                  "the closed-shell orbital-rotation Hessian, and this "// &
                                  "reference is unrestricted; the open-shell rotation "// &
                                  "space is larger and is not implemented")
            result%has_error = .true.
            call mol%destroy()
            return
         end if
      end if

      ! ---- can this reference take a second-order step? ---------------------
      !
      ! Refused before the SCF, for the reason the stability refusals above are:
      ! a deck should not discover at the end of a converged calculation that
      ! the thing it asked for was never possible.
      if (use_second_order .and. unrestricted .and. settings%density_fitting) then
         call result%error%set(ERROR_VALIDATION, "the second-order SCF over an "// &
                               "unrestricted reference takes its Hessian-vector "// &
                               "products from the direct build, which over a fitted "// &
                               "SCF would be the curvature of a different energy. "// &
                               "Run without keywords.scf.density_fitting, or "// &
                               "converge this one by DIIS or keywords.scf.gdm.")
         result%has_error = .true.
         call mol%destroy()
         return
      end if

      ! ---- Kohn-Sham or Hartree-Fock? ---------------------------------------
      !
      ! A named functional is the whole difference: the SCF takes the context as
      ! one optional argument, so Hartree-Fock is the case where there is no
      ! functional to build one from.
      kohn_sham = len_trim(settings%functional) > 0
      if (kohn_sham) then
         if (.not. xc_available()) then
            call result%error%set(ERROR_VALIDATION, "a functional was requested ('"// &
                                  trim(settings%functional)//"') but this build has no "// &
                                  "libxc: configure with -DMQC_ENABLE_LIBXC=ON")
            result%has_error = .true.
            call mol%destroy()
            return
         end if
         ! Spin-polarised exactly when the SCF is. libxc fixes the spin channel
         ! when a functional is initialised, so this cannot be decided later by
         ! whoever evaluates the potential.
         call xc_context_create(mol, trim(settings%functional), xc, error, &
                                level=settings%grid_level, polarized=unrestricted, &
                                nlc_level=settings%nlc_grid_level, &
                                screen_tol=settings%screening_tolerance, &
                                point_block=settings%block_size, &
                                small_rho_cutoff=settings%small_rho_cutoff, &
                                n_radial=settings%radial_points, &
                                n_angular=settings%angular_points)
         if (error%has_error()) then
            call result%error%set(ERROR_VALIDATION, error%get_message())
            result%has_error = .true.
            call mol%destroy()
            return
         end if
         if (settings%verbose) then
            if (settings%grid_level < 0) then
               write (line, "(a,a,a,i0,a,i0)") "  functional: ", trim(settings%functional), &
                  ", grid ", settings%radial_points, " radial x ", settings%angular_points
            else
               write (line, "(a,a,a,i0)") "  functional: ", trim(settings%functional), &
                  ", grid level ", settings%grid_level
            end if
            call logger%info(trim(line))
            ! What to cite for the functional, as libxc records it rather than
            ! as anyone here remembers it.
            call xc_functional_references(xc, xc_refs)
            if (size(xc_refs) > 0) call logger%info("  functional references (from libxc):")
            do iref = 1, size(xc_refs)
               if (len(xc_refs(iref)%doi) > 0) then
                  call logger%info("    ["//xc_refs(iref)%functional//"] "// &
                                   xc_refs(iref)%citation//", doi:"//xc_refs(iref)%doi)
               else
                  call logger%info("    ["//xc_refs(iref)%functional//"] "// &
                                   xc_refs(iref)%citation)
               end if
            end do
         end if
         if ((settings%local%enabled .or. len_trim(settings%corr_aux_basis_set) > 0) &
             .and. xc%pt2_fraction == 0.0_dp) then
            call result%error%set(ERROR_VALIDATION, "keywords.correlation.local or "// &
                                  "keywords.correlation.aux_basis was given, and this "// &
                                  "functional has no second-order term for either to act "// &
                                  "on. Remove them, or name a double hybrid.")
            result%has_error = .true.
            if (kohn_sham) call xc%destroy()
            call mol%destroy()
            return
         end if
         ! Nothing in the perturbative term reads the fit, so this would run;
         ! it is refused because no number from it has been checked.
         if (rohf .and. xc%pt2_fraction /= 0.0_dp) then
            call result%error%set(ERROR_VALIDATION, "model.restricted_open with a "// &
                                  "double hybrid: its perturbative term over a "// &
                                  "restricted open-shell reference needs singles that "// &
                                  "are not built. Use model.unrestricted.")
            result%has_error = .true.
            if (kohn_sham) call xc%destroy()
            call mol%destroy()
            return
         end if
         if (unrestricted .and. settings%density_fitting .and. xc%pt2_fraction /= 0.0_dp) then
            call result%error%set(ERROR_VALIDATION, "a double hybrid over a "// &
                                  "density-fitted unrestricted reference has not been "// &
                                  "validated and is refused. Run the reference without "// &
                                  "keywords.scf.density_fitting.")
            result%has_error = .true.
            if (kohn_sham) call xc%destroy()
            call mol%destroy()
            return
         end if
         if (settings%electric_field_gradient .and. xc%pt2_fraction /= 0.0_dp) then
            call result%error%set(ERROR_VALIDATION, "properties.electric_field_gradient "// &
                                  "is not implemented with a double hybrid: the "// &
                                  "gradient would be its hybrid part's density's, "// &
                                  "without the perturbative term's relaxed one.")
            result%has_error = .true.
            if (kohn_sham) call xc%destroy()
            call mol%destroy()
            return
         end if
         if (settings%raman .and. xc%pt2_fraction /= 0.0_dp) then
            call result%error%set(ERROR_VALIDATION, "properties.raman is not "// &
                                  "implemented with a double hybrid: the "// &
                                  "polarizability differenced would be its hybrid "// &
                                  "part's, without the perturbative term.")
            result%has_error = .true.
            if (kohn_sham) call xc%destroy()
            call mol%destroy()
            return
         end if
         if (settings%pcm%enabled .and. xc%pt2_fraction /= 0.0_dp) then
            call result%error%set(ERROR_VALIDATION, "a double hybrid under continuum "// &
                                  "solvation is correlation on a solvated reference, "// &
                                  "which is not implemented on the CPU backend -- see "// &
                                  "the MP2 refusal. Use a hybrid or GGA functional "// &
                                  "with keywords.pcm.")
            result%has_error = .true.
            if (kohn_sham) call xc%destroy()
            call mol%destroy()
            return
         end if
      end if

      ! ---- excited states, or a refusal -------------------------------------
      !
      ! Before the SCF rather than after it. Unlike the Hessian, which falls
      ! back to central differences and is only warned about, an excitation
      ! this backend cannot compute has no substitute, so the run stops -- and
      ! stopping after converging an SCF nobody will read is a waste of the
      ! only expensive part. Everything the decision needs is already known
      ! here: the reference's spin, the functional, and the fragment.
      if (settings%excited%enabled) then
         block
            character(len=:), allocatable :: decline

            decline = excited_decline_reason(settings, unrestricted, kohn_sham, xc, &
                                             fragment%n_caps)
            if (len_trim(decline) == 0 .and. trim(settings%excited%spin_orbit) /= "none") then
               decline = spin_orbit_decline(mol, spin_orbit_kind(settings%excited%spin_orbit))
            end if
            if (len_trim(decline) > 0) then
               call result%error%set(ERROR_VALIDATION, "keywords.excited_states asked "// &
                                     "for "//int_to_text(settings%excited%n_states)// &
                                     " root(s), which this backend cannot compute for "// &
                                     "this calculation: "//decline//". Refused rather "// &
                                     "than approximated -- a spectrum from the wrong "// &
                                     "operator converges and looks like a spectrum.")
            else if (trim(settings%excited%method) == "sf-tda") then
               ! Spin-flip needs an alpha electron to move into an orbital
               ! beta leaves empty: a triplet or higher, unrestricted.
               if (fragment%multiplicity < 3) then
                  call result%error%set(ERROR_VALIDATION, "keywords.excited_states.method "// &
                                        "'sf-tda' flips an alpha electron of a high-spin "// &
                                        "reference, and this one has multiplicity "// &
                                        int_to_text(fragment%multiplicity)//". Set "// &
                                        "molecular_multiplicity to 3 (or higher) to reach "// &
                                        "the states one flip below it.")
               end if
            else if (trim(settings%excited%method) /= "tda" .and. &
                     trim(settings%excited%method) /= "rpa") then
               call result%error%set(ERROR_VALIDATION, "keywords.excited_states.method "// &
                                     "is '"//trim(settings%excited%method)//"', and "// &
                                     "this backend has 'tda', 'rpa' and 'sf-tda'. Refused "// &
                                     "rather than resolved to whichever is nearer: they "// &
                                     "are different eigenproblems and all converge.")
            end if
            if (result%error%has_error()) then
               result%has_error = .true.
               if (kohn_sham) call xc%destroy()
               call mol%destroy()
               return
            end if
         end block
      end if

      ! ---- which initial guess? ---------------------------------------------
      ! The convergence rule, assembled once per run rather than at each SCF
      ! call. A metric the deck misspells is refused here and named, rather than
      ! silently falling back to the default.
      !
      ! TODO(mqc): this refusal and the accelerator one below return without
      ! `mol%destroy()`, and without `xc%destroy()` on a Kohn-Sham run, where
      ! every other error path in this routine destroys both. The matching pair
      ! in `run_czt_mcscf` leaks `mol` the same way.
      call parse_convergence_metric(settings%convergence_metric, scf_conv%metric, conv_ok)
      if (.not. conv_ok) then
         call result%error%set(ERROR_VALIDATION, "keywords.scf.convergence_metric '"// &
                               trim(settings%convergence_metric)//"' is not one of "// &
                               "standard, energy, commutator, density")
         result%has_error = .true.
         return
      end if
      scf_conv%tolerance = settings%energy_tol
      scf_conv%gradient_tolerance = settings%grad_tol
      ! The energy metric is the weakest of the three and unsafe with an
      ! accelerator that interpolates: dE can sit at 1e-13 while the commutator
      ! is still at 1e-2. Warned once rather than refused -- the user named the
      ! metric and gets it.
      if (scf_conv%metric == CONV_METRIC_ENERGY .and. accel_kind /= ACCEL_DIIS) then
         call logger%warning("  convergence_metric is 'energy' and the accelerator "// &
                             "interpolates. An interpolating scheme can stall with a "// &
                             "small dE and a large commutator, and an energy-only test "// &
                             "stops there. Prefer 'commutator', or 'standard'.")
      end if
      if (.not. accel_ok) then
         call result%error%set(ERROR_VALIDATION, "keywords.scf.accelerator '"// &
                               trim(settings%accelerator)//"' is not one of diis, "// &
                               "adiis, ediis or soscf.")
         result%has_error = .true.
         return
      end if
      if (accel_kind /= ACCEL_DIIS) then
         call logger%info("    SCF accelerator: "//trim(accelerator_name(accel_kind))// &
                          " while the error is large, then DIIS")
      end if
      if (accel_second_order) then
         call logger%info("    SCF accelerator: SOSCF -- DIIS opens, then "// &
                          "trust-region Newton on the orbital rotations")
      end if
      if (accel_gdm) then
         call logger%info("    SCF accelerator: GDM -- DIIS opens, then "// &
                          "geometric direct minimisation")
      end if

      call parse_guess_name(settings%guess, guess_kind, error)
      if (error%has_error()) then
         call result%error%set(ERROR_VALIDATION, error%get_message())
         result%has_error = .true.
         call mol%destroy()
         return
      end if

      if (guess_kind == SCF_GUESS_PROJ) then
         if (.not. allocated(settings%guess_steps)) then
            call result%error%set(ERROR_VALIDATION, "guess 'basis_set_projection' needs "// &
                                  "keywords.guess.subscf.steps; the schema normally "// &
                                  "refuses a deck without them, so this settings object "// &
                                  "was built by something other than the JSON reader")
            result%has_error = .true.
            call mol%destroy()
            return
         end if
         ! How the rungs are driven comes from the deck, the same as the target
         ! SCF's. Only `maxiter` and `tolerance` stay per-rung.
         ladder_scf%level_shift = settings%level_shift
         ladder_scf%linear_dependence = settings%linear_dependence
         ladder_scf%use_diis = settings%use_diis
         ladder_scf%diis_size = settings%diis_size
         ladder_scf%incremental_fock = settings%incremental_fock
         ladder_scf%accelerator = settings%accelerator
         call climb_basis_ladder(settings%guess_steps, fragment%element_numbers, symbols, &
                                 fragment%coordinates, nelec, mol, guess_total, &
                                 guess_error, verbose=settings%verbose, &
                                 scf_in=ladder_scf, ecp_name=settings%ecp_set)
         if (guess_error%has_error()) then
            ! A guess that cannot be built is a reason to start somewhere else,
            ! not to fail the calculation. Loud, because the run is now doing
            ! something other than what the deck asked for.
            call logger%warning("basis projection guess: "//guess_error%get_message()// &
                                " -- falling back to sad")
            guess_kind = SCF_GUESS_SAD
            if (allocated(guess_total)) deallocate (guess_total)
            ! Cleared, because `build_atomic_guess` takes its error `inout` and
            ! does not reset it. Left set, the check after that call would see
            ! this failure rather than the atomic guess's own and fall back a
            ! second time.
            call guess_error%clear()
         end if
      end if

      if (guess_kind == SCF_GUESS_SAC .or. guess_kind == SCF_GUESS_SAD .or. &
          guess_kind == SCF_GUESS_MINAO) then
         call build_atomic_guess(mol, guess_kind, guess_a, guess_b, guess_error, &
                                 linear_dependence=settings%linear_dependence)
         if (guess_error%has_error()) then
            ! A free atom that will not converge is a reason to start somewhere
            ! else, not to fail a molecular calculation. A warning and not
            ! silence, because an open-shell system really can land on a
            ! different state from a different starting point.
            call logger%warning("initial guess: "//guess_error%get_message()// &
                                " -- falling back to gwh")
            guess_kind = SCF_GUESS_GWH
            if (allocated(guess_a)) deallocate (guess_a)
            if (allocated(guess_b)) deallocate (guess_b)
         else if (.not. unrestricted) then
            ! The restricted path takes one total density. Summing here rather
            ! than inside the SCF keeps the spin split where it means something.
            guess_total = guess_a + guess_b
         end if
      end if

      ! After a fallback this is the only place the substitution is visible.
      call logger%verbose("initial guess: "//guess_display_name(guess_kind))

      ! ---- the continuum, once per geometry ---------------------------------
      !
      ! Built here because this is the first point where the molecule exists;
      ! the SCF then solves the surface charges against each iteration's
      ! density. The banner mirrors the cuEST driver's.
      if (settings%pcm%enabled) then
         call pcm_ctx%build(mol, fragment%element_numbers, settings%pcm, error)
         if (error%has_error()) then
            call result%error%set(ERROR_VALIDATION, error%get_message())
            result%has_error = .true.
            call mol%destroy()
            return
         end if
         write (line, "(a,f10.4,a,i0,a,f6.3,a,a)") "    continuum: eps = ", &
            settings%pcm%dielectric, "   angular points ", settings%pcm%angular_points, &
            "   radii x ", settings%pcm%radii_scale, "   model ", trim(settings%pcm%method)
         call logger%info(trim(line))
         write (line, "(a,i0,a,i0,a)") "    continuum: ", pcm_ctx%surface%n_points, &
            " surface points kept, ", pcm_ctx%surface%n_discarded, " buried"
         call logger%info(trim(line))
         ! PTD: the cavity is built, and then kept out of the SCF. The
         ! reference and the correlation run in the gas phase and the surface
         ! charges are solved once, afterwards, against the relaxed density.
         if (pcm_ptd) then
            pcm_ctx%enabled = .false.
            call logger%info("    continuum: PTD -- gas-phase reference and MP2, "// &
                             "solvation evaluated with the relaxed MP2 density")
         else if (pcm_pte) then
            call logger%info("    continuum: PTE -- MP2 on the solvated reference, "// &
                             "reaction field left at the Hartree-Fock level")
         end if
      end if

      ! Density fitting is asked for, not inferred: `aux_basis_set` carries a
      ! default, so treating its presence as the request would mean every
      ! calculation quietly fitted.
      if (settings%density_fitting) then
         ! The auxiliary set follows the orbital set: a ghost centre carries
         ! fitting functions too, or the fitted Coulomb would see a different
         ! molecule from the one being fitted.
         call build_czt_molecule(fragment%element_numbers, symbols, &
                                 fragment%coordinates, trim(settings%aux_basis_set), &
                                 aux, error, ghost=fragment%ghost_mask(), &
                                 force_cartesian=settings%cartesian)
         if (error%has_error()) then
            call result%error%set(ERROR_VALIDATION, "auxiliary basis '"// &
                                  trim(settings%aux_basis_set)//"': "//error%get_message())
            result%has_error = .true.
            call mol%destroy()
            return
         end if

         ! Refused here because this is the only place that knows both basis set
         ! *names*, and a name is what has to change to fix it. 6-31G* is
         ! Cartesian while every JKFIT set is spherical.
         if (mol%cartesian .neqv. aux%cartesian) then
            call result%error%set(ERROR_VALIDATION, "density fitting: the orbital basis '"// &
                                  trim(settings%basis_set)//"' is "// &
                                  angular_form_name(mol%cartesian)//" and the auxiliary basis '"// &
                                  trim(settings%aux_basis_set)//"' is "// &
                                  angular_form_name(aux%cartesian)//". The fitting integrals "// &
                                  "are built in one angular form for all three centres, so "// &
                                  "the two bases have to agree.")
            result%has_error = .true.
            call mol%destroy()
            call aux%destroy()
            return
         end if

         ! Whether to carry the three-centre integrals out of the SCF. They cost
         ! a full copy of the tensor to keep, so it is asked for only when
         ! something downstream will transform them.
         keep_fit = reuse_scf_fit(settings)
         if (unrestricted) then
            call run_czt_uhf(mol, nelec, fragment%multiplicity, settings%max_iter, &
                             settings%energy_tol, settings%density_tol, settings%verbose, &
                             scf, error, diis_vectors=diis_size, guess=guess_kind, &
                             guess_density_alpha=guess_a, guess_density_beta=guess_b, &
                             xc=xc, pcm=pcm_ctx, level_shift=settings%level_shift, &
                             accelerator=accel_kind, &
                             linear_dependence=settings%linear_dependence, &
                             incremental_fock=settings%incremental_fock, &
                             grad_tol=settings%grad_tol, convergence=scf_conv, aux=aux, &
                             gdm=use_gdm, gdm_start=settings%gdm_start, &
                             gdm_max_rotation=settings%gdm_max_rotation, &
                             second_order=use_second_order, &
                             soscf_start=settings%soscf_start, restricted_open=rohf)
         else if (keep_fit) then
            call run_czt_rhf(mol, nelec, settings%max_iter, settings%energy_tol, &
                             settings%density_tol, settings%verbose, scf, error, &
                             aux=aux, diis_vectors=diis_size, guess=guess_kind, &
                             guess_density=guess_total, xc=xc, pcm=pcm_ctx, &
                             level_shift=settings%level_shift, accelerator=accel_kind, &
                             linear_dependence=settings%linear_dependence, &
                             incremental_fock=settings%incremental_fock, &
                             grad_tol=settings%grad_tol, convergence=scf_conv, &
                             second_order=use_second_order, &
                             soscf_start=settings%soscf_start, &
                             cosx=settings%cosx, cosx_grid_level=settings%cosx_grid, &
                             cosx_final_grid=settings%cosx_final_grid, &
                             b_ao_out=scf_b_ao, gdm=use_gdm, &
                             gdm_start=settings%gdm_start, &
                             gdm_max_rotation=settings%gdm_max_rotation)
         else
            call run_czt_rhf(mol, nelec, settings%max_iter, settings%energy_tol, &
                             settings%density_tol, settings%verbose, scf, error, &
                             aux=aux, diis_vectors=diis_size, guess=guess_kind, &
                             guess_density=guess_total, xc=xc, pcm=pcm_ctx, &
                             level_shift=settings%level_shift, accelerator=accel_kind, &
                             linear_dependence=settings%linear_dependence, &
                             incremental_fock=settings%incremental_fock, &
                             grad_tol=settings%grad_tol, convergence=scf_conv, &
                             second_order=use_second_order, &
                             soscf_start=settings%soscf_start, cosx=settings%cosx, &
                             cosx_grid_level=settings%cosx_grid, &
                             cosx_final_grid=settings%cosx_final_grid, gdm=use_gdm, &
                             gdm_start=settings%gdm_start, &
                             gdm_max_rotation=settings%gdm_max_rotation)
         end if
         ! Kept alive: the gradient below has to be told the same auxiliary
         ! basis this SCF fitted with. Released once past it.
      else if (unrestricted) then
         call run_czt_uhf(mol, nelec, fragment%multiplicity, settings%max_iter, &
                          settings%energy_tol, settings%density_tol, settings%verbose, &
                          scf, error, diis_vectors=diis_size, guess=guess_kind, &
                          guess_density_alpha=guess_a, guess_density_beta=guess_b, xc=xc, &
                          pcm=pcm_ctx, level_shift=settings%level_shift, accelerator=accel_kind, &
                          linear_dependence=settings%linear_dependence, &
                          incremental_fock=settings%incremental_fock, &
                          grad_tol=settings%grad_tol, convergence=scf_conv, &
                          gdm=use_gdm, gdm_start=settings%gdm_start, &
                          gdm_max_rotation=settings%gdm_max_rotation, &
                          second_order=use_second_order, &
                          soscf_start=settings%soscf_start, restricted_open=rohf)
      else
         ! Store the integrals when they fit, rather than rebuilding every
         ! quartet at every iteration. The threshold is memory alone: the stored
         ! tensor holds the same integrals the direct build would have computed.
         !
         ! Range separation is the exception, and a refusal rather than a
         ! preference -- the SCF errors out on an in-core tensor with an
         ! attenuated kernel, because the tensor is built for the full Coulomb
         ! one and the long-range exchange would be silently missing.
         call run_czt_rhf(mol, nelec, settings%max_iter, settings%energy_tol, &
                          settings%density_tol, settings%verbose, scf, error, &
                          diis_vectors=diis_size, guess=guess_kind, &
                          guess_density=guess_total, xc=xc, pcm=pcm_ctx, &
                          in_core=eri_fits_in_core(mol%nao) .and. .not. xc%range_separated, &
                          level_shift=settings%level_shift, accelerator=accel_kind, &
                          linear_dependence=settings%linear_dependence, &
                          incremental_fock=settings%incremental_fock, &
                          grad_tol=settings%grad_tol, convergence=scf_conv, &
                          second_order=use_second_order, &
                          soscf_start=settings%soscf_start, gdm=use_gdm, &
                          gdm_start=settings%gdm_start, &
                          gdm_max_rotation=settings%gdm_max_rotation)
      end if
      if (error%has_error()) then
         call result%error%set(ERROR_VALIDATION, error%get_message())
         result%has_error = .true.
         call aux%destroy()
         call mol%destroy()
         return
      end if

      ! Same policy as every other backend: a non-converged SCF is refused
      ! unless the run asked to keep it.
      if (scf%converged) then
         result%scf_status = SCF_CONVERGED
      else
         result%scf_status = SCF_NOT_CONVERGED
      end if
      result%scf_iterations = scf%iterations
      if (.not. scf%converged .and. .not. settings%allow_crap_scf) then
         call result%error%set(ERROR_VALIDATION, &
                               scf_not_converged_message(scf%iterations))
         result%has_error = .true.
         call aux%destroy()
         call mol%destroy()
         return
      end if

      result%energy%scf = scf%energy
      result%has_energy = .true.
      call frontier_summary(scf)
      if (settings%pcm%enabled .and. .not. pcm_ptd) then
         write (line, "(a,f18.10,a,f9.4)") "    continuum: E_diel = ", scf%pcm_energy, &
            "   total surface charge ", scf%pcm_charge
         call logger%info(trim(line))
      end if

      ! ---- analyses asked for alongside the energy ---------------------------
      !
      ! Run here, on the converged orbitals. A failure is reported and then
      ! dropped rather than propagated: the energy above is correct and already
      ! stored.
      !
      ! Is the converged solution a minimum? One Fock build per Davidson
      ! iteration on the electronic Hessian, so it is opt-in. Reported and
      ! dropped on failure like every other analysis here -- what a stability
      ! analysis cannot do does not make the energy above wrong -- with the two
      ! refusals knowable before the SCF handled further up.
      if (settings%stability) then
         block
            type(stability_result_t) :: stab
            type(error_t) :: stab_error

            call logger%info("  examining the stability of the converged reference")
            if (kohn_sham) then
               call native_scf_stability(mol, scf%orbitals, scf%orbital_energies, &
                                         scf%n_occupied, stab, stab_error, xc=xc, &
                                         reference=scf%density, &
                                         k_scale=xc%exx_fraction, &
                                         rs_k_lr=xc%rs_k_lr, rs_omega=xc%rs_omega, &
                                         conv_tol=settings%stability_tol, &
                                         max_iter=settings%stability_max_iter, &
                                         verbose=settings%verbose)
            else
               call native_scf_stability(mol, scf%orbitals, scf%orbital_energies, &
                                         scf%n_occupied, stab, stab_error, &
                                         conv_tol=settings%stability_tol, &
                                         max_iter=settings%stability_max_iter, &
                                         verbose=settings%verbose)
            end if
            if (stab_error%has_error()) then
               call logger%warning("  the stability analysis could not run: "// &
                                   stab_error%get_message())
            else if (stab%ran) then
               result%stability_stable = stab%stable
               result%stability_curvature = stab%lowest_curvature
               result%stability_has_curvature = stab%has_curvature
               result%stability_rotations = stab%n_parameters
               result%has_stability = .true.
            end if
         end block
      end if

      ! The linear-response spectrum, on the converged orbitals and while the
      ! exchange-correlation context is still alive -- the kernel is evaluated
      ! at this density on this grid, so there is nowhere later this could
      ! run. What this backend cannot do was refused before the SCF; what is
      ! left is a closed-shell manifold or an unrestricted spectrum,
      ! Tamm-Dancoff or paired, and a failure in it is reported and propagated
      ! rather than dropped: a deck that asked for a spectrum and got an
      ! energy has not been answered.
      !
      ! This runs once per SCF and this routine is the SCF every driver takes,
      ! so nothing here can tell a single point from the two hundredth
      ! displacement of a finite-difference Hessian. That is why the driver
      ! and the partition are gated in the reader instead
      ! (`check_excited_states_run`): by the time a fragment or a displacement
      ! reaches this line, the deck that would have paid for it has already
      ! been refused by name.
      ! Spin-flip states, out of the high-spin reference just converged. No
      ! transition moments follow: between the reference and a state one unit
      ! of `M_S` below it the dipole vanishes by spin, and the moments between
      ! two spin-flip states are not built.
      if (settings%excited%enabled .and. settings%excited%n_states > 0 &
          .and. trim(settings%excited%method) == "sf-tda" .and. .not. result%has_error) then
         block
            real(dp), allocatable :: omega(:), amplitudes(:, :), spin_square(:)
            type(error_t) :: sf_error
            real(dp) :: c_x, k_lr, rs_omega

            c_x = 1.0_dp
            k_lr = 0.0_dp
            rs_omega = 0.0_dp
            if (kohn_sham) then
               c_x = xc%exx_fraction
               if (xc%range_separated) then
                  k_lr = xc%rs_k_lr
                  rs_omega = xc%rs_omega
               end if
               if (c_x == 0.0_dp .and. k_lr == 0.0_dp) then
                  call logger%warning("  spin-flip: this functional has no exact "// &
                                      "exchange, and in the collinear approximation "// &
                                      "nothing else couples the flips. The roots are "// &
                                      "orbital-energy differences.")
               end if
            end if
            call spin_flip_excitations(mol, scf%orbitals, scf%orbital_energies, &
                                       scf%n_occupied, scf%orbitals_beta, &
                                       scf%orbital_energies_beta, scf%n_occupied_beta, &
                                       settings%excited%n_states, omega, amplitudes, &
                                       spin_square, sf_error, k_scale=c_x, &
                                       rs_k_lr=k_lr, rs_omega=rs_omega, &
                                       tolerance=settings%excited%tolerance, &
                                       max_iter=settings%excited%max_iter, &
                                       max_subspace=settings%excited%max_subspace, &
                                       batch=settings%excited%batch, &
                                       verbose=settings%verbose)
            if (sf_error%has_error()) then
               call result%error%set(ERROR_VALIDATION, "the spin-flip solve failed: "// &
                                     sf_error%get_message())
               result%has_error = .true.
               if (kohn_sham) call xc%destroy()
               call aux%destroy()
               call mol%destroy()
               return
            end if
            call print_spin_flip_report(scf%energy, omega, spin_square, amplitudes, &
                                        size(scf%orbitals_beta, 2) - scf%n_occupied_beta, &
                                        scf%n_occupied_beta)
            result%excitation_energies = omega
            result%excited_total_energies = scf%energy + omega
            result%excited_spin_square = spin_square
            allocate (result%state_spin(size(omega)))
            result%state_spin = STATE_SPIN_SPIN_FLIP
            result%has_excited_states = .true.
         end block
      end if

      if (settings%excited%enabled .and. settings%excited%n_states > 0 &
          .and. trim(settings%excited%method) /= "sf-tda" .and. .not. result%has_error) then
         block
            real(dp), allocatable :: omega(:), x_amplitudes(:, :), y_amplitudes(:, :)
            integer, allocatable :: omega_spin(:)
            type(error_t) :: td_error
            type(excitation_spectrum_t) :: spectrum
            type(excited_properties_t) :: props
            integer :: state

            ! Four call sites rather than two arguments: the unrestricted
            ! solver takes the beta orbitals as well and has no `spin`, and
            ! neither it nor the restricted one may be handed an absent
            ! optional in place of the exchange-correlation context.
            if (unrestricted .and. kohn_sham) then
               call response_excitations_uhf(mol, scf%orbitals, &
                                             scf%orbital_energies, scf%n_occupied, &
                                             scf%orbitals_beta, &
                                             scf%orbital_energies_beta, &
                                             scf%n_occupied_beta, &
                                             settings%excited%n_states, &
                                             trim(settings%excited%method), omega, &
                                             omega_spin, x_amplitudes, y_amplitudes, &
                                             td_error, xc=xc, ref_a=scf%density, &
                                             ref_b=scf%density_beta, &
                                             tolerance=settings%excited%tolerance, &
                                             max_iter=settings%excited%max_iter, &
                                             max_subspace=settings%excited%max_subspace, &
                                             batch=settings%excited%batch, &
                                             verbose=settings%verbose)
            else if (unrestricted) then
               call response_excitations_uhf(mol, scf%orbitals, &
                                             scf%orbital_energies, scf%n_occupied, &
                                             scf%orbitals_beta, &
                                             scf%orbital_energies_beta, &
                                             scf%n_occupied_beta, &
                                             settings%excited%n_states, &
                                             trim(settings%excited%method), omega, &
                                             omega_spin, x_amplitudes, y_amplitudes, &
                                             td_error, &
                                             tolerance=settings%excited%tolerance, &
                                             max_iter=settings%excited%max_iter, &
                                             max_subspace=settings%excited%max_subspace, &
                                             batch=settings%excited%batch, &
                                             verbose=settings%verbose)
            else if (kohn_sham) then
               call response_excitations(mol, scf%orbitals, scf%orbital_energies, &
                                         scf%n_occupied, settings%excited%n_states, &
                                         trim(settings%excited%method), &
                                         trim(settings%excited%spin), omega, &
                                         omega_spin, x_amplitudes, y_amplitudes, &
                                         td_error, xc=xc, reference=scf%density, &
                                         tolerance=settings%excited%tolerance, &
                                         max_iter=settings%excited%max_iter, &
                                         max_subspace=settings%excited%max_subspace, &
                                         batch=settings%excited%batch, &
                                         verbose=settings%verbose)
            else
               call response_excitations(mol, scf%orbitals, scf%orbital_energies, &
                                         scf%n_occupied, settings%excited%n_states, &
                                         trim(settings%excited%method), &
                                         trim(settings%excited%spin), omega, &
                                         omega_spin, x_amplitudes, y_amplitudes, &
                                         td_error, &
                                         tolerance=settings%excited%tolerance, &
                                         max_iter=settings%excited%max_iter, &
                                         max_subspace=settings%excited%max_subspace, &
                                         batch=settings%excited%batch, &
                                         verbose=settings%verbose)
            end if
            if (td_error%has_error()) then
               call result%error%set(ERROR_VALIDATION, "the excited-state solve "// &
                                     "failed: "//td_error%get_message())
               result%has_error = .true.
               if (kohn_sham) call xc%destroy()
               call aux%destroy()
               call mol%destroy()
               return
            end if
            result%excitation_energies = omega
            result%state_spin = omega_spin
            result%has_excited_states = size(omega) > 0

            ! The transition moments, over the same amplitudes and the same
            ! molecule. A failure here is reported rather than propagated:
            ! the spectrum is already computed and correct, and refusing to
            ! report it because a one-electron integral set could not be
            ! formed would throw away the expensive half of the answer.
            !
            ! Two call sites again, and for the same reason the solve has
            ! four: an unrestricted amplitude vector is two spin blocks over
            ! two orbital sets, and handing the beta pair across is what tells
            ! the moments to drop the closed-shell factor of two.
            if (result%has_excited_states) then
               ! The solve's four outputs travel on as one spectrum. The
               ! amplitudes are moved rather than copied: this is their last
               ! reader, and they are the largest thing in this block.
               spectrum%excitations = omega
               spectrum%state_spin = omega_spin
               call move_alloc(x_amplitudes, spectrum%x_amplitudes)
               call move_alloc(y_amplitudes, spectrum%y_amplitudes)
               if (unrestricted) then
                  call excited_properties(mol, scf%orbitals, scf%n_occupied, spectrum, &
                                          scf%energy, props, td_error, &
                                          orbitals_beta=scf%orbitals_beta, &
                                          n_occ_beta=scf%n_occupied_beta)
               else
                  call excited_properties(mol, scf%orbitals, scf%n_occupied, spectrum, &
                                          scf%energy, props, td_error)
               end if
               if (td_error%has_error()) then
                  call logger%warning("  the transition properties could not be "// &
                                      "computed: "//td_error%get_message())
               else
                  call log_property_table(props, omega, omega_spin)
                  result%excited_total_energies = props%total_energy
                  result%oscillator_strengths = props%f_length
                  result%oscillator_strengths_velocity = props%f_velocity
                  result%transition_dipoles = props%transition_dipole
                  result%transition_velocities = props%velocity_moment
                  result%transition_dipole_origin = props%origin
                  allocate (result%nto_leading_weight(size(omega)))
                  do state = 1, size(omega)
                     result%nto_leading_weight(state) = leading_weight(props, state)
                  end do
               end if
               call props%destroy()

               ! Spin-orbit coupling of the roots just found, through the
               ! reference's own density for the mean field. What could be
               ! refused was refused before the SCF; a failure here is the
               ! run's, since the deck asked for the couplings by name.
               if (trim(settings%excited%spin_orbit) /= "none") then
                  block
                     real(dp), allocatable :: hso(:, :, :), dip_ao(:, :, :)
                     type(spin_orbit_states_t) :: so
                     type(error_t) :: so_error

                     call spin_orbit_operator(mol, &
                                              spin_orbit_kind(settings%excited%spin_orbit), &
                                              hso, so_error, density=scf%density)
                     ! The non-relativistic dipole also under X2C: no picture
                     ! change, as for the spin-free oscillator strengths.
                     call multipole_matrices(mol, [0.0_dp, 0.0_dp, 0.0_dp], 1, dip_ao, so_error)
                     call spin_orbit_states(hso, scf%orbitals, scf%n_occupied, &
                                            spectrum%excitations, spectrum%state_spin, &
                                            spectrum%x_amplitudes, so, so_error, &
                                            dipole_ao=dip_ao)
                     if (so_error%has_error()) then
                        call result%error%set(ERROR_VALIDATION, "spin-orbit coupling of "// &
                                              "the excited states failed: "// &
                                              so_error%get_message())
                        result%has_error = .true.
                        if (kohn_sham) call xc%destroy()
                        call aux%destroy()
                        call mol%destroy()
                        return
                     end if
                     call log_spin_orbit(trim(settings%excited%spin_orbit), so)
                     call move_alloc(so%singlet_states, result%soc_singlet_states)
                     call move_alloc(so%triplet_states, result%soc_triplet_states)
                     call move_alloc(so%ground_triplet, result%soc_ground_triplet)
                     call move_alloc(so%singlet_triplet, result%soc_singlet_triplet)
                     call move_alloc(so%level_energies, result%soc_level_energies)
                     call move_alloc(so%level_singlet_weight, result%soc_level_singlet_weight)
                     call move_alloc(so%level_oscillator_strength, &
                                     result%soc_level_oscillator_strength)
                     result%soc_lowest_triplet = so%lowest_triplet
                     call move_alloc(so%phosphorescence_levels, result%soc_phosphorescence_levels)
                     call move_alloc(so%phosphorescence_triplet_weight, &
                                     result%soc_phosphorescence_weight)
                     call move_alloc(so%phosphorescence_rates, result%soc_phosphorescence_rates)
                     result%soc_phosphorescence_lifetime = so%phosphorescence_lifetime
                  end block
               end if
            end if
         end block
      end if

      ! The Fukui analysis below is two further SCFs on the same `mol`, so the
      ! ions see the same geometry and basis functions by construction.
      if (allocated(settings%fukui_population)) then
         block
            use mqc_czt_fukui, only: fukui_result_t, fukui_indices, print_fukui_report
            type(fukui_result_t) :: fukui
            type(error_t) :: fukui_error
            integer :: fukui_frozen
            real(dp) :: fukui_pt2
            character(len=32) :: fukui_guess_mode
            integer :: fukui_accel, fukui_diis, fukui_guess_kind
            integer, allocatable :: fukui_guess_arg
            logical :: fukui_accel_ok
            type(czt_molecule_t), target :: fukui_aux
            type(czt_molecule_t), pointer :: fukui_aux_arg
            logical :: fukui_fitted

            ! Zero unless this is a Kohn-Sham run with a perturbative term:
            ! `xc` is only built when `kohn_sham`, so reading its fraction
            ! unconditionally would read an uninitialised context.
            fukui_pt2 = 0.0_dp
            if (kohn_sham) fukui_pt2 = xc%pt2_fraction

            ! Fitted exactly when the energy's own PT2 term is fitted, so the
            ! IP and the total energy do not come from different correlation
            ! treatments.
            fukui_fitted = fukui_pt2 /= 0.0_dp .and. pt2_is_fitted(settings)
            if (fukui_fitted) then
               call correlation_aux_basis(settings, fragment, symbols, fukui_aux, fukui_error)
               if (fukui_error%has_error()) then
                  call logger%warning("  the Fukui analysis could not build its "// &
                                      "auxiliary basis: "//fukui_error%get_message())
                  fukui_fitted = .false.
                  call fukui_error%clear()
               end if
            end if
            ! Absent rather than empty when unfitted: a disassociated pointer
            ! passed to an optional dummy is not present.
            fukui_aux_arg => null()
            if (fukui_fitted) fukui_aux_arg => fukui_aux

            ! The functional by NAME, not this routine's `xc`: that context
            ! was built spin-unpolarised for the closed-shell neutral and the
            ! ions are doublets. fukui_indices builds its own polarised one.
            ! A double hybrid needs the orbitals as well as the density: its
            ! perturbative term is evaluated for all three states inside, so
            ! that the neutral's comes from the same code path the ions' do.
            ! `dh_frozen` is resolved the same way the energy's PT2 resolves
            ! it, a few hundred lines below -- a Fukui run that froze a
            ! different core than the energy would report an IP that did not
            ! match the numbers beside it.
            ! Read straight across. The fallback to the neutral's settings
            ! happened in the reader, which seeded these from `keywords.scf`
            ! before the deck was consulted, so there is nothing to resolve
            ! here and no sentinel to test.
            !
            ! What is left here is spelling, not policy: two strings the deck
            ! writes and the SCF wants as integers, and the one field whose
            ! deck spelling and internal spelling genuinely differ -- `diis:
            ! false` is a subspace of zero, which is how the SCF says "off"
            ! everywhere else. The neutral does the same three lines a few
            ! hundred lines up.
            call parse_accelerator_name(settings%fukui_scf%accelerator, &
                                        fukui_accel, fukui_accel_ok)
            if (.not. fukui_accel_ok) then
               call result%error%set(ERROR_VALIDATION, &
                                     "properties.fukui.scf.accelerator '"// &
                                     trim(settings%fukui_scf%accelerator)// &
                                     "' is not one of diis, adiis, ediis. "// &
                                     "'soscf' is not available here: the Fukui ions "// &
                                     "are open shell and the second-order phase "// &
                                     "parametrises the closed-shell rotations.")
               result%has_error = .true.
               return
            end if
            fukui_diis = settings%fukui_scf%diis_size
            if (.not. settings%fukui_scf%use_diis) fukui_diis = 0
            ! Only an explicit spelling is forwarded. `auto` is the default, and
            ! resolving it here would move every `guess: independent` deck that
            ! never named one off the GWH the ions have always used.
            fukui_guess_kind = -1
            if (trim(settings%fukui_scf%guess) /= "auto") then
               call parse_guess_name(settings%fukui_scf%guess, fukui_guess_kind, error)
               if (error%has_error()) then
                  call result%error%set(ERROR_VALIDATION, &
                                        "properties.fukui.scf.guess: "//error%get_message())
                  result%has_error = .true.
                  return
               end if
            end if
            ! Absent rather than a sentinel at the callee: an unallocated
            ! allocatable actual is not present at an optional dummy, the same
            ! idiom `fukui_aux_arg` uses above.
            if (allocated(fukui_guess_arg)) deallocate (fukui_guess_arg)
            if (fukui_guess_kind >= 0) then
               allocate (fukui_guess_arg, source=fukui_guess_kind)
            end if
            fukui_guess_mode = "neutral"
            if (allocated(settings%fukui_guess)) fukui_guess_mode = settings%fukui_guess

            fukui_frozen = settings%n_frozen_core
            if (fukui_frozen < 0) then
               if (ecp_refuses_auto_frozen_core(mol%core_electrons, error)) then
                  call result%error%set(ERROR_VALIDATION, error%get_message())
                  result%has_error = .true.
                  call mol%destroy()
                  return
               end if
               fukui_frozen = core_orbital_count(fragment%real_element_numbers())
            end if
            if (.not. settings%freeze_core) fukui_frozen = 0
            ! TODO(mqc): `fukui_indices` takes the grid level alone, so a deck
            ! that gives `keywords.dft.radial_points`/`angular_points` (grid
            ! level -1) is refused by `xc_context_create` on the Fukui path
            ! rather than run on the counts.
            call fukui_indices(mol, nelec, fragment%multiplicity, scf%density, &
                               scf%energy, settings%fukui_population, &
                               settings%fukui_scf%max_iter, &
                               settings%fukui_scf%energy_tol, &
                               settings%fukui_scf%density_tol, fukui, &
                               fukui_error, functional=trim(settings%functional), &
                               grid_level=settings%grid_level, &
                               nlc_grid_level=settings%nlc_grid_level, &
                               screening_tolerance=settings%screening_tolerance, &
                               block_size=settings%block_size, &
                               pt2_fraction=fukui_pt2, &
                               neutral_orbitals=scf%orbitals, &
                               neutral_orbital_energies=scf%orbital_energies, &
                               n_frozen=fukui_frozen, aux=fukui_aux_arg, &
                               verbose=settings%verbose, pcm=pcm_ctx, &
                               level_shift=settings%fukui_scf%level_shift, &
                               diis_vectors=fukui_diis, &
                               guess_mode=fukui_guess_mode, &
                               incremental_fock=settings%fukui_scf%incremental_fock, &
                               accelerator=fukui_accel, &
                               grad_tol=settings%fukui_scf%grad_tol, &
                               linear_dependence=settings%fukui_scf%linear_dependence, &
                               allow_unconverged=settings%fukui_scf%allow_crap_scf, &
                               unseeded_guess=fukui_guess_arg)
            if (fukui_fitted) call fukui_aux%destroy()
            if (fukui_error%has_error()) then
               call logger%warning("  the Fukui analysis could not run: "// &
                                   fukui_error%get_message())
            else
               call print_fukui_report(fukui, symbols)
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
            end if
         end block
      end if

      ! ---- atomic partial charges -------------------------------------------
      !
      ! Whatever reference just converged, partitioned. Nothing below knows or
      ! cares whether the density came from Hartree-Fock or a Kohn-Sham
      ! functional, restricted or unrestricted -- both schemes take a density
      ! matrix, and the converged one is already here. That is why this costs
      ! no second SCF: a deck asking for charges is asking for the charges *of
      ! the calculation it ran*, not of a Hartree-Fock stand-in for it.
      if (allocated(settings%charges_scheme) .and. .not. relaxed_analysis) then
         result%analysis_density = "scf"
         if (allocated(scf%density_beta)) then
            call run_czt_atomic_charges(settings, mol, fragment%charge, &
                                        scf%density + scf%density_beta, result, &
                                        spin_density=scf%density - scf%density_beta)
         else
            ! Already the total: the closed-shell build is D = 2 sum_i c_i c_i^T.
            call run_czt_atomic_charges(settings, mol, fragment%charge, scf%density, result)
         end if
      end if

      ! ---- bond orders ------------------------------------------------------
      !
      ! The same density again, asked a different question: not how much of it
      ! sits on each atom but how much of it two atoms share. Free next to the
      ! SCF -- one GEMM against the overlap -- and it needs no second
      ! calculation for the same reason the charges do not.
      !
      ! **The open-shell form is not the closed-shell one with the total
      ! density.** It is a sum over spins, doubled, and it reduces to the
      ! closed-shell expression only when the two spin densities are equal. So
      ! the branch below is on the *reference*, not on the multiplicity: an
      ! unrestricted singlet takes the open-shell entry and gets the same
      ! answer, which is the point.
      if (settings%intrinsic_orbitals) call report_intrinsic_orbitals()

      if (settings%natural_orbitals .and. .not. settings%run_mp2) then
         if (allocated(scf%density_beta)) then
            call report_natural_orbitals(scf%density + scf%density_beta, "unrestricted scf")
         else
            call report_natural_orbitals(scf%density, "scf")
         end if
      end if

      if (allocated(settings%bond_order_scheme) .and. .not. relaxed_analysis) then
         result%analysis_density = "scf"
         block
            real(dp), allocatable :: orders(:, :), valences(:), s_bond(:, :)

            call analysis_error%clear()
            call mol%overlap(s_bond)
            if (allocated(scf%density_beta)) then
               call scheme_bond_orders(mol, settings%bond_order_scheme, scf%density, s_bond, &
                                       orders, analysis_error, density_beta=scf%density_beta)
            else
               call scheme_bond_orders(mol, settings%bond_order_scheme, scf%density, s_bond, &
                                       orders, analysis_error)
            end if

            if (analysis_error%has_error()) then
               call logger%warning("  bond orders could not be computed: "// &
                                   analysis_error%get_message())
            else
               call mayer_valences(orders, valences)
               call print_mayer_report(orders, valences, symbols, &
                                       scheme=bond_order_heading(settings%bond_order_scheme))
               call move_alloc(orders, result%bond_orders)
               call move_alloc(valences, result%bond_order_valences)
               result%bond_order_scheme = trim(settings%bond_order_scheme)
               result%has_bond_orders = .true.
            end if
         end block
      end if

      ! Of the reference, unless the deck pointed the analyses at the relaxed
      ! density: then it runs on that density's natural orbitals, once the
      ! density exists.
      if (bonding_analysis_kind(settings%bonding_analysis) == BONDING_GMS_QUAO &
          .and. .not. relaxed_analysis) then
         if (rohf .and. takes_open_shell(settings, fragment)) then
            block
               real(dp), allocatable :: s_open(:, :), one_set(:, :)

               call analysis_error%clear()
               call mol%overlap(s_open)
               call restricted_open_orbitals(scf, s_open, one_set, analysis_error)
               if (analysis_error%has_error()) then
                  call logger%warning("  the bonding analysis could not run: "// &
                                      analysis_error%get_message())
               else
                  call run_czt_bonding_analysis(settings, mol, fragment, symbols, one_set, &
                                                nelec, result, open_shell_orbitals=.true.)
               end if
            end block
         else if (unrestricted .and. allocated(scf%density_beta)) then
            call run_czt_bonding_analysis(settings, mol, fragment, symbols, scf%orbitals, &
                                          nelec, result, &
                                          spin_density=maxval(abs(scf%density &
                                                                  - scf%density_beta)))
         else
            call run_czt_bonding_analysis(settings, mol, fragment, symbols, scf%orbitals, &
                                          nelec, result)
         end if
      end if

      ! The field gradient at each nucleus: the density against one
      ! integral per nucleus. A failure is a warning.
      if (settings%electric_field_gradient) then
         block
            type(error_t) :: efg_error
            real(dp), allocatable :: field_gradient(:, :, :)

            call czt_field_gradient(mol, scf%density, field_gradient, efg_error)
            if (efg_error%has_error()) then
               call logger%warning("  the electric field gradient could not be computed: "// &
                                   efg_error%get_message())
            else
               call print_field_gradient_report(field_gradient, fragment%element_numbers, &
                                                symbols)
               call move_alloc(field_gradient, result%electric_field_gradient)
            end if
         end block
      end if

      ! Nuclear magnetic shieldings: a second derivative of the reference's
      ! own energy, so it needs nothing but the converged orbitals. A failure
      ! is a warning, as for every analysis here.
      if (settings%nmr_shielding) then
         block
            type(error_t) :: nmr_error
            real(dp), allocatable :: sigma(:, :, :), sigma_dia(:, :, :), sigma_para(:, :, :)
            real(dp), allocatable :: probes(:, :), sigma_probe(:, :, :)

            ! No points is a zero-length list, so one call serves both.
            allocate (probes(3, 0))
            if (allocated(settings%nmr_probes)) probes = settings%nmr_probes
            call czt_nmr_shielding(mol, scf%orbitals, scf%orbital_energies, &
                                   scf%n_occupied, sigma, nmr_error, &
                                   diamagnetic=sigma_dia, paramagnetic=sigma_para, &
                                   xc=xc, pcm=pcm_ctx, probes=probes, &
                                   probe_shielding=sigma_probe)
            if (nmr_error%has_error()) then
               call logger%warning("  shieldings could not be computed: "// &
                                   nmr_error%get_message())
            else
               call print_shielding_report(sigma, symbols, probes=probes, &
                                           probe_shielding=sigma_probe)
               if (size(probes, 2) > 0) then
                  call move_alloc(probes, result%nmr_probes)
                  call move_alloc(sigma_probe, result%nmr_probe_shielding)
               end if
               call move_alloc(sigma, result%nmr_shielding)
               call move_alloc(sigma_dia, result%nmr_diamagnetic)
               call move_alloc(sigma_para, result%nmr_paramagnetic)
            end if
         end block
      end if

      ! Spin-spin couplings: the reference's response to each nucleus's
      ! magnetic moment, term by term. A warning on failure, and a triplet
      ! instability of the reference is the usual one.
      if (settings%spin_spin_coupling) then
         block
            type(error_t) :: coupling_error
            real(dp), allocatable :: terms(:, :, :)
            logical :: computed(N_COUPLING_TERMS)
            integer :: term

            call czt_spin_spin_coupling(mol, scf%orbitals, scf%orbital_energies, &
                                        scf%n_occupied, settings%spin_spin_terms, terms, &
                                        coupling_error, xc=xc, density=scf%density, &
                                        named=settings%spin_spin_terms_named, &
                                        computed=computed)
            if (coupling_error%has_error()) then
               call logger%warning("  spin-spin couplings could not be computed: "// &
                                   coupling_error%get_message())
            else
               ! One of the default four that this reference cannot have is
               ! left out, and the couplings are then the sum of the rest:
               ! the log and the output's `terms` both say which.
               do term = 1, N_COUPLING_TERMS
                  if (settings%spin_spin_terms(term) .and. .not. computed(term)) then
                     call logger%warning("  the "//trim(COUPLING_TERM_NAMES(term))// &
                                         " term of the spin-spin couplings is not built "// &
                                         "for this functional and is left out: the "// &
                                         "couplings are the sum of the other terms.")
                  end if
               end do
               result%spin_spin_coupling = sum(terms, dim=3)
               result%spin_spin_has = computed
               call print_coupling_report(result%spin_spin_coupling, &
                                          fragment%element_numbers, symbols, terms=terms, &
                                          computed=result%spin_spin_has)
               call move_alloc(terms, result%spin_spin_terms)
            end if
         end block
      end if

      ! The static polarizability: the response of the reference to a uniform
      ! field, three coupled-perturbed solves. A warning on failure. A Raman
      ! run fills the same two fields later, from the same response.
      if (settings%polarizability) then
         block
            type(error_t) :: alpha_error
            real(dp) :: alpha(3, 3)

            if (xc%active) then
               call static_polarizability(mol, scf%orbitals, scf%orbital_energies, &
                                          scf%n_occupied, alpha, alpha_error, xc=xc, &
                                          density=scf%density)
            else
               ! Not `xc=xc`: the routine reads a context that is present,
               ! and the one held here for Hartree-Fock is inactive.
               call static_polarizability(mol, scf%orbitals, scf%orbital_energies, &
                                          scf%n_occupied, alpha, alpha_error)
            end if
            if (alpha_error%has_error()) then
               call logger%warning("  the polarizability could not be computed: "// &
                                   alpha_error%get_message())
            else
               call print_polarizability_report(alpha)
               result%polarizability = alpha
               result%has_polarizability = .true.
            end if
         end block
      end if

      ! ---- dE/dR, analytically ----------------------------------------------
      !
      ! Differentiating the energy that was just converged, which is why the
      ! auxiliary basis handed over is the one the SCF fitted with rather than
      ! whatever the deck names: a fitted energy differentiated as an exact one
      ! is a gradient of a function nobody computed.
      if (do_gradient .and. .not. settings%run_mp2 .and. .not. settings%run_cc) then
         ! A double hybrid's energy is the Kohn-Sham part plus a scaled PT2
         ! correlation, and the call below differentiates only the first. The
         ! second is added afterwards, once the reference gradient exists --
         ! see the block after this one. What is refused here is the
         ! combination that cannot be assembled, rather than the whole
         ! functional: unchecked, this returns the hybrid's gradient against
         ! the double hybrid's energy, right in shape and wrong by a third.
         if (kohn_sham .and. xc%pt2_fraction /= 0.0_dp) then
            if (unrestricted) then
               call result%error%set(ERROR_VALIDATION, "a double hybrid gradient over "// &
                                     "an open shell needs an unrestricted MP2 relaxed "// &
                                     "density and a spin-resolved response, neither of "// &
                                     "which is implemented. Run it as an energy.")
               result%has_error = .true.
               call mol%destroy()
               return
            end if
            if (xc%range_separated) then
               call result%error%set(ERROR_VALIDATION, "a range-separated double "// &
                                     "hybrid gradient would need the response operator "// &
                                     "and the potential derivative at a screened "// &
                                     "omega, which are not built. Run it as an energy.")
               result%has_error = .true.
               call mol%destroy()
               return
            end if
            if (xc%any_mgga) then
               call result%error%set(ERROR_VALIDATION, "a meta-GGA double hybrid "// &
                                     "gradient needs the exchange-correlation kernel "// &
                                     "in tau, which is not implemented. Run it as an "// &
                                     "energy, or take the gradient at a GGA-based "// &
                                     "double hybrid.")
               result%has_error = .true.
               call mol%destroy()
               return
            end if
            ! A fitted reference is allowed: the perturbative term's response
            ! equations are solved with the operator the SCF used, and its
            ! two-electron derivative term comes off the auxiliary basis. The
            ! *correlation* is exact either way -- a double hybrid's PT2 term
            ! is a conventional MP2, and in a gradient run it stays one.
            !
            ! A frozen core is refused, though the MP2 gradient routines
            ! underneath do build the blocks it needs and a plain MP2 deck
            ! takes them. This assembly never passes the frozen count, and the
            ! occupied-frozen resolution has been validated over a
            ! Hartree-Fock reference only, not against a Kohn-Sham operator
            ! with its kernel in the response.
            if (settings%freeze_core .and. settings%n_frozen_core /= 0) then
               call result%error%set(ERROR_VALIDATION, "a double hybrid gradient is "// &
                                     "all-electron: the perturbative term's gradient "// &
                                     "has not been taught, or validated with, a frozen "// &
                                     "core over a Kohn-Sham reference -- plain MP2 has. "// &
                                     "The *energy* does honour freeze_core, so this "// &
                                     "refuses rather than returning the all-electron "// &
                                     "gradient of a frozen-core energy. Run the energy "// &
                                     "with it, or the gradient with freeze_core off.")
               result%has_error = .true.
               call mol%destroy()
               return
            end if
         end if

         call logger%info("  energy converged, computing the gradient")
         call grad_clock%start()

         aux_arg => null()
         xc_arg => null()
         if (settings%density_fitting) aux_arg => aux
         if (kohn_sham) xc_arg => xc

         if (unrestricted) then
            call czt_scf_gradient(mol, scf%density, density_beta=scf%density_beta, &
                                  orbitals=scf%orbitals, orbitals_beta=scf%orbitals_beta, &
                                  orbital_energies=scf%orbital_energies, &
                                  orbital_energies_beta=scf%orbital_energies_beta, &
                                  n_occupied=scf%n_occupied, &
                                  n_occupied_beta=scf%n_occupied_beta, &
                                  gradient=result%gradient, error=error, &
                                  aux=aux_arg, xc=xc_arg)
         else
            call czt_scf_gradient(mol, scf%density, orbitals=scf%orbitals, &
                                  orbital_energies=scf%orbital_energies, &
                                  n_occupied=scf%n_occupied, &
                                  gradient=result%gradient, error=error, &
                                  aux=aux_arg, xc=xc_arg)
         end if
         if (error%has_error()) then
            call result%error%set(ERROR_VALIDATION, "gradient: "//error%get_message())
            result%has_error = .true.
            if (kohn_sham) call xc%destroy()
            call aux%destroy()
            call mol%destroy()
            return
         end if
         result%has_gradient = .true.
         write (line, "(a,f10.2,a)") "  gradient done in ", grad_clock%get_elapsed_time(), " s"
         call logger%info(trim(line))
         if (settings%verbose) then
            write (line, "(a,f20.12)") "  |gradient|     ", sqrt(sum(result%gradient**2))
            call logger%info(trim(line))
         end if
      end if

      ! ---- the analytic Hessian, where it applies ---------------------------
      !
      ! A restricted reference over exact integrals, Hartree-Fock or Kohn-Sham.
      ! Every other case here reaches this same line and every one of them must
      ! fall through: an unrestricted reference has two densities where these
      ! assume one carrying its factor of two; a fitted SCF converged a
      ! different energy from the one these derivatives belong to; and a
      ! correlated method's Hessian needs its own response entirely. None of
      ! those would fail loudly -- each would return a plausible, converged,
      ! wrong matrix -- so the guard is a list of positives rather than a list
      ! of refusals.
      !
      ! A functional carrying VV10 takes this path too: `ks_hessian` carries
      ! the non-local term's second derivative, Fock derivative and response
      ! kernel, so a `-V` functional needs no semi-numerical fallback.
      !
      ! Hydrogen caps are excluded for a different reason: the shapes match and
      ! the numbers would be right, but a capped fragment's second derivatives
      ! have to be redistributed onto the heavy atoms the caps replaced, and
      ! that is checked for the finite-difference path and not for this one.
      ! Falling back leaves a fragmented Hessian exactly as it was.
      ! A solvated SCF also falls through: these second derivatives are the
      ! gas-phase operator's, and the finite-difference fallback is *correct*
      ! for the continuum -- each displaced energy rebuilds its own cavity.
      ! A double hybrid used to be on this list, and `settings%run_mp2` still
      ! does not stand in for one: its PT2 correlation is driven from
      ! `xc%pt2_fraction` further down and never sets that flag. What it was
      ! excluded *for* is now built -- none of the second derivatives here
      ! carried the perturbative term, so `b2plyp` taken analytically returned
      ! its underlying hybrid's Hessian, a Frobenius norm of 2.146683 against a
      ! true 2.120638 on water at STO-3G, printed beside the double hybrid's
      ! own "PT2 x 0.270" energy line with nothing to say the Hessian excluded
      ! what the energy included.
      ! That is the failure the *gradient* guard above this one already
      ! prevents, where the hybrid's number came back against the double
      ! hybrid's energy, right in shape and wrong by a third.
      !
      ! **The double hybrid is now on the list**, under the four conditions
      ! below, and its perturbative term is added inside the block rather
      ! than left out of it. The conditions are the ones the second-derivative
      ! ladder cannot yet meet, and each falls through to the semi-numerical
      ! path rather than refusing, because that path is *correct* here: it
      ! differences the double hybrid's own energy and so already carries
      ! whatever this cannot.
      !
      !   * a meta-GGA -- `xc_kernel2_apply` and `xc_kernel_deriv` are LDA and
      !     GGA only, and both say so rather than returning a partial kernel
      !   * a range-separated functional -- the correlation block scales
      !     exchange by the single `exx_fraction`, which is not what a screened
      !     omega means
      !   * VV10 -- `ks_hessian` carries the non-local term but the *kernel's*
      !     third derivative and nuclear derivative do not, and unlike the two
      !     above they would not object; this is the guard standing in for
      !     that missing refusal
      !   * a frozen core -- the blocks exist and plain MP2 uses them, but the
      !     core<->active resolution has been validated over a Hartree-Fock
      !     reference only, never against a Kohn-Sham operator carrying its
      !     kernel in the response
      !
      ! A named auxiliary basis is *not* on that list any more: the fitted
      ! perturbative term has its own block, `ri_mp2_correlation_hessian`, which
      ! differentiates the energy the deck reports. It needs a metric that drops
      ! no mode; one that does is declined at run time, below, and takes the
      ! semi-numerical path like the rest.
      dh_analytic = kohn_sham .and. xc%pt2_fraction /= 0.0_dp &
                    .and. .not. xc%any_mgga .and. .not. xc%range_separated &
                    .and. xc%nlc_b == 0.0_dp .and. xc%nlc_c == 0.0_dp &
                    .and. .not. settings%freeze_core
      ! Asked before the reference Hessian is built, so a declined metric costs
      ! one two-centre build rather than a whole coupled-perturbed solve.
      if (do_hessian .and. dh_analytic .and. pt2_is_fitted(settings) &
          .and. mol%necpbas == 0 &
          .and. settings%hessian_method == HESSIAN_METHOD_ANALYTIC) then
         call fitted_hessian_declined(settings, fragment, symbols, hessian_fallback, error)
         if (error%has_error()) then
            call result%error%set(ERROR_VALIDATION, "Hessian: "//error%get_message())
            result%has_error = .true.
            call aux%destroy()
            call mol%destroy()
            return
         end if
         if (allocated(hessian_fallback)) dh_analytic = .false.
      end if
      ! A fitted reference has an analytic Hessian when it is Hartree-Fock and
      ! its metric inverts without dropping a mode. Asked here, like the fitted
      ! correlation block above, so a declined metric costs one two-centre
      ! build.
      ! Every analytic Hessian here takes the orbitals to span the basis. Where
      ! the overlap's near-null space was projected out they do not, and the
      ! matrix that comes back is converged, symmetric and wrong: 0.13
      ! hartree/bohr^2 on HCN in cc-pVDZ with four functions removed.
      ! The analytic Hessian differentiates the core Hamiltonian twice, and
      ! the X2C one's second derivative is not built. Its gradient is, so the
      ! caller differences that instead.
      if (do_hessian .and. allocated(mol%relativistic_hcore) &
          .and. .not. allocated(hessian_fallback) &
          .and. settings%hessian_method == HESSIAN_METHOD_ANALYTIC) then
         hessian_fallback = "model.relativistic 'sfx2c1e': the second derivative of "// &
                            "the X2C core Hamiltonian is not built"
      end if
      full_rank = .true.
      if (allocated(scf%orbitals)) full_rank = size(scf%orbitals, 2) == mol%nao
      if (do_hessian .and. .not. full_rank .and. .not. allocated(hessian_fallback) &
          .and. settings%hessian_method == HESSIAN_METHOD_ANALYTIC) then
         hessian_fallback = "linear dependence removed orbitals from the basis, and "// &
                            "the response equations assume none were"
      end if
      df_analytic = .false.
      if (do_hessian .and. settings%density_fitting .and. full_rank &
          .and. .not. allocated(mol%relativistic_hcore) &
          .and. .not. (kohn_sham .and. xc%range_separated) &
          .and. (dh_analytic .or. .not. (kohn_sham .and. xc%pt2_fraction /= 0.0_dp)) &
          .and. .not. unrestricted .and. .not. settings%run_mp2 &
          .and. .not. settings%run_cc .and. mol%necpbas == 0 &
          .and. settings%hessian_method == HESSIAN_METHOD_ANALYTIC) then
         block
            integer :: n_dropped
            character(len=16) :: count_text
            call df_metric_dropped(aux, n_dropped, error)
            if (error%has_error()) then
               call result%error%set(ERROR_VALIDATION, "Hessian: "//error%get_message())
               result%has_error = .true.
               call aux%destroy()
               call mol%destroy()
               return
            end if
            df_analytic = n_dropped == 0
            if (.not. df_analytic) then
               write (count_text, "(i0)") n_dropped
               hessian_fallback = "the fitted reference: the auxiliary metric drops "// &
                                  trim(count_text)//" mode(s), and -M^-1 dM M^-1 is "// &
                                  "exact only when it drops none"
            end if
         end block
      end if
      if (do_hessian .and. settings%hessian_method == HESSIAN_METHOD_ANALYTIC &
          .and. .not. allocated(mol%relativistic_hcore) &
          .and. .not. unrestricted .and. mol%necpbas == 0 .and. full_rank &
          .and. (.not. settings%density_fitting .or. df_analytic) &
          .and. .not. settings%run_mp2 &
          .and. .not. settings%run_cc .and. .not. settings%pcm%enabled &
          .and. fragment%n_caps == 0 &
          .and. (dh_analytic .or. .not. (kohn_sham .and. xc%pt2_fraction /= 0.0_dp))) then
         block
            real(dp), allocatable :: hess4(:, :, :, :)
            real(dp), allocatable :: hess_pt2(:, :, :, :), hess_discard(:, :, :, :)
            real(dp), allocatable :: ddip(:, :), ddip_pt2(:, :)
            real(dp), allocatable :: mo1_ref(:, :, :, :)
               !! The reference's nuclear responses, kept for the
               !! perturbative term so it does not solve them again
            type(timer_type) :: hess_clock
            logical :: pt2_built, declined

            pt2_built = .true.
            declined = .false.
            call logger%info("  computing the analytic Hessian")
            call hess_clock%start()
            if (df_analytic .and. kohn_sham) then
               call df_rhf_hessian(mol, aux, scf%density, scf%orbitals, &
                                   scf%orbital_energies, scf%n_occupied, hess4, error, &
                                   controls=response_controls_t( &
                                   max_iter=settings%hessian_response_max_iter, &
                                   tol=settings%hessian_response_tol, &
                                   batch=settings%hessian_response_batch), &
                                   dipole_derivatives=ddip, xc=xc, mo1=mo1_ref)
            else if (df_analytic) then
               call df_rhf_hessian(mol, aux, scf%density, scf%orbitals, &
                                   scf%orbital_energies, scf%n_occupied, hess4, error, &
                                   controls=response_controls_t( &
                                   max_iter=settings%hessian_response_max_iter, &
                                   tol=settings%hessian_response_tol, &
                                   batch=settings%hessian_response_batch), &
                                   dipole_derivatives=ddip, mo1=mo1_ref)
            else if (kohn_sham) then
               call ks_hessian(mol, scf%density, scf%orbitals, &
                               scf%orbital_energies, scf%n_occupied, xc, xc%exx_fraction, &
                               hess4, error, max_iter=settings%hessian_response_max_iter, &
                               tol=settings%hessian_response_tol, &
                               batch=settings%hessian_response_batch, dipole_derivatives=ddip, &
                               mo1=mo1_ref)
            else
               call rhf_hessian(mol, scf%density, scf%orbitals, &
                                scf%orbital_energies, scf%n_occupied, hess4, error, &
                                max_iter=settings%hessian_response_max_iter, &
                                tol=settings%hessian_response_tol, &
                                batch=settings%hessian_response_batch, dipole_derivatives=ddip, &
                                mo1=mo1_ref)
            end if
            ! Kept only for a perturbative term to take in place of its own
            ! solve.
            if (.not. dh_analytic .and. allocated(mo1_ref)) deallocate (mo1_ref)
            ! The perturbative term, on top of the Kohn-Sham one, and the same
            ! split the gradient uses: `ks_hessian` is the whole reference --
            ! skeleton, response and nuclear repulsion -- so what is wanted from
            ! the correlation routine is its correlation block alone. Its
            ! `hess_ref` is Hartree-Fock-shaped and is discarded by contract,
            ! not by choice; taking it as well would count a reference twice
            ! and lose the functional in the copy that survived.
            !
            ! `pt2_scale` goes in rather than being applied here for the reason
            ! its own docstring gives -- the Z-vector solves are linear, so
            ! scaling inputs and scaling outputs are one operation and doing
            ! both is the error.
            if (dh_analytic .and. .not. error%has_error()) then
               call logger%info("  computing the perturbative term's Hessian")
               if (pt2_is_fitted(settings)) then
                  ! The energy above was fitted, so its Hessian is the fitted
                  ! block's: the same auxiliary basis, an exact reference, and
                  ! the PT2 coefficient applied once inside.
                  call correlation_aux_basis(settings, fragment, symbols, corr_aux, error)
                  if (.not. error%has_error() .and. df_analytic) then
                     ! Over a fitted Kohn-Sham reference the block takes the
                     ! reference's operator from that fit too.
                     call ri_mp2_correlation_hessian( &
                        mol, corr_aux, scf%orbitals, scf%orbital_energies, scf%n_occupied, &
                        hess_pt2, error, tol=settings%hessian_response_tol, &
                        max_iter=settings%hessian_response_max_iter, &
                        batch=settings%hessian_response_batch, xc=xc, &
                        scf_density=scf%density, pt2_scale=xc%pt2_fraction, &
                        dipole_derivatives=ddip_pt2, declined=declined, ref_aux=aux, &
                        mo1_in=mo1_ref)
                     call corr_aux%destroy()
                  else if (.not. error%has_error()) then
                     call ri_mp2_correlation_hessian( &
                        mol, corr_aux, scf%orbitals, scf%orbital_energies, scf%n_occupied, &
                        hess_pt2, error, tol=settings%hessian_response_tol, &
                        max_iter=settings%hessian_response_max_iter, &
                        batch=settings%hessian_response_batch, xc=xc, &
                        scf_density=scf%density, pt2_scale=xc%pt2_fraction, &
                        dipole_derivatives=ddip_pt2, declined=declined, mo1_in=mo1_ref)
                     call corr_aux%destroy()
                  end if
                  ! Only the named refusal is differenced instead; any other
                  ! error is a fault and fails the run below.
                  if (error%has_error() .and. declined) then
                     hessian_fallback = "the fitted perturbative term: "//error%get_message()
                     call error%clear()
                     pt2_built = .false.
                  end if
               else
                  call mp2_correlation_hessian(mol, scf%orbitals, scf%orbital_energies, &
                                               scf%density, scf%n_occupied, 0, &
                                               hess_pt2, hess_discard, error, &
                                               xc=xc, pt2_scale=xc%pt2_fraction, &
                                               dipole_derivatives=ddip_pt2)
               end if
               if (.not. error%has_error() .and. pt2_built) hess4 = hess4 + hess_pt2
               if (allocated(mo1_ref)) deallocate (mo1_ref)
            end if
            if (error%has_error()) then
               call result%error%set(ERROR_VALIDATION, "Hessian: "//error%get_message())
               result%has_error = .true.
               call aux%destroy()
               call mol%destroy()
               return
            end if

            if (pt2_built) then
               call hessian_to_matrix(hess4, result%hessian)
               result%has_hessian = .true.
               ! Infrared intensities, which the vibrational analysis works out
               ! from these and the normal modes. Free here in the sense that
               ! matters: the response they need was solved for the Hessian, so
               ! what this added was two one-electron integrals.
               !
               ! A double hybrid's dipole is the *relaxed* one, so its intensity
               ! needs the perturbative term's derivative added to the reference's
               ! -- the same split as the Hessian just above, where `hess_pt2` is
               ! added to `ks_hessian`. On water/6-31G that term is 1.26e-02
               ! against a dipole of order one: small, and far too large to leave
               ! out of an intensity.
               if (allocated(ddip)) then
                  if (dh_analytic) then
                     if (allocated(ddip_pt2)) ddip = ddip + ddip_pt2
                  end if
                  result%dipole_derivatives = ddip
                  result%has_dipole_derivatives = .true.
               end if
            end if
            if (settings%raman .and. .not. error%has_error()) call raman_derivatives()
            deallocate (hess4)
            write (line, "(a,f10.2,a)") "  Hessian done in ", hess_clock%get_elapsed_time(), " s"
            call logger%info(trim(line))
         end block
      end if

      ! Kept through the MP2 block when a fitted reference's Hessian may want
      ! it there; released after that block either way.
      if (.not. (settings%run_mp2 .and. do_hessian .and. settings%density_fitting)) then
         call aux%destroy()
      end if

      if (settings%run_mp2) then
         block
            type(mp2_result_t) :: mp2
            integer :: frozen

            frozen = settings%n_frozen_core
            if (frozen < 0) then
               if (ecp_refuses_auto_frozen_core(mol%core_electrons, error)) then
                  call result%error%set(ERROR_VALIDATION, error%get_message())
                  result%has_error = .true.
                  call mol%destroy()
                  return
               end if
               frozen = core_orbital_count(fragment%real_element_numbers())
            end if
            if (.not. settings%freeze_core) frozen = 0

            if (settings%corr_density_fitting) then
               call correlation_aux_basis(settings, fragment, symbols, corr_aux, error)
               if (error%has_error()) then
                  call result%error%set(ERROR_VALIDATION, error%get_message())
                  result%has_error = .true.
                  call mol%destroy()
                  return
               end if
               if (unrestricted) then
                  ! The SCF's own per-spin counts: `nelec/2` is not an occupied
                  ! count for an open shell.
                  call run_czt_uri_mp2(mol, corr_aux, scf%orbitals, scf%orbitals_beta, &
                                       scf%orbital_energies, scf%orbital_energies_beta, &
                                       scf%n_occupied, scf%n_occupied_beta, &
                                       scf%energy, mp2, error, n_frozen=frozen)
               else if (settings%local%enabled) then
                  call run_local_mp2(settings, fragment, mol, corr_aux, scf, nelec/2, frozen, &
                                     mp2, error)
               else if (allocated(scf_b_ao)) then
                  call run_czt_ri_mp2(mol, corr_aux, scf%orbitals, scf%orbital_energies, &
                                      nelec/2, scf%energy, mp2, error, &
                                      n_frozen=frozen, b_ao_in=scf_b_ao)
               else
                  call run_czt_ri_mp2(mol, corr_aux, scf%orbitals, scf%orbital_energies, &
                                      nelec/2, scf%energy, mp2, error, &
                                      n_frozen=frozen)
               end if
               ! Released as soon as it has been transformed. It is gigabytes,
               ! and the gradient below builds its own.
               if (allocated(scf_b_ao)) deallocate (scf_b_ao)
               if (settings%run_f12 .and. .not. error%has_error()) then
                  call add_f12_correction(settings, fragment, symbols, mol, corr_aux, scf, &
                                          nelec/2, frozen, result, error)
               end if
               call corr_aux%destroy()
            else if (unrestricted) then
               call run_czt_ump2(mol, scf%orbitals, scf%orbitals_beta, &
                                 scf%orbital_energies, scf%orbital_energies_beta, &
                                 scf%n_occupied, scf%n_occupied_beta, &
                                 scf%energy, mp2, error, n_frozen=frozen)
            else
               call run_czt_mp2(mol, scf%orbitals, scf%orbital_energies, &
                                nelec/2, scf%energy, mp2, error, &
                                n_frozen=frozen)
            end if
            if (error%has_error()) then
               call result%error%set(ERROR_VALIDATION, "MP2: "//error%get_message())
               result%has_error = .true.
               call mol%destroy()
               return
            end if
            ! energy_t sums scf + mp2%total(), so only the components go in.
            result%energy%mp2%ss = mp2%same_spin
            result%energy%mp2%os = mp2%opposite_spin
            result%energy%mp2%ss_scale = settings%scs_ss
            result%energy%mp2%os_scale = settings%scs_os
            ! The denominators are divided by unguarded, on the argument that a
            ! non-negative one means the reference was not a minimum and the
            ! *sum* is the useful thing to report -- see the comment in
            ! `mqc_czt_mp2`. That check existed and had unit tests but no
            ! production caller, so the sum was never actually looked at.
            call result%energy%mp2%check_stability()

            ! PTD: the solvation free energy of the relaxed MP2 density, solved
            ! once. The density is what the fitted gradient contracts
            ! one-electron derivatives with, taken from that code and stopped
            ! before any derivative integral is built.
            !
            ! The Z-vector is solved against the operator the reference was
            ! converged with -- exact for an exact reference, where the
            ! gradient's default is the fitted one. That default is worth
            ! 2.4e-7 hartree in this energy on water, and here nothing is
            ! saved by it that the exact SCF had not already spent.
            if (pcm_ptd .or. settings%natural_orbitals .or. relaxed_analysis) then
               block
                  real(dp), allocatable :: relaxed(:, :), v_solv(:, :), no_gradient(:, :)
                  real(dp) :: g_solv

                  call logger%info("  computing the relaxed MP2 density")
                  call correlation_aux_basis(settings, fragment, symbols, corr_aux, error)
                  if (.not. error%has_error()) then
                     call czt_ri_mp2_gradient(mol, corr_aux, scf%orbitals, &
                                              scf%orbital_energies, nelec/2, &
                                              no_gradient, error, n_frozen=frozen, &
                                              fitted_reference=settings%density_fitting, &
                                              fit_response=settings%density_fitting, &
                                              relaxed_density=relaxed)
                     call corr_aux%destroy()
                  end if
                  if (pcm_ptd .and. .not. error%has_error()) then
                     allocate (v_solv(mol%nao, mol%nao))
                     call pcm_ctx%operator_matrix(mol, relaxed, v_solv, g_solv, error)
                  end if
                  if (error%has_error()) then
                     call result%error%set(ERROR_VALIDATION, "relaxed MP2 density: "// &
                                           error%get_message())
                     result%has_error = .true.
                     call mol%destroy()
                     return
                  end if
                  if (pcm_ptd) then
                     result%energy%solvation = g_solv
                     write (line, "(a,f18.10,a,f9.4)") "    continuum (PTD): G_solv = ", &
                        g_solv, "   total surface charge ", pcm_ctx%q_total
                     call logger%info(trim(line))
                  end if
                  if (settings%natural_orbitals) then
                     call report_natural_orbitals(relaxed, "ri-mp2 relaxed")
                  end if
                  if (relaxed_analysis) then
                     result%analysis_density = "ri-mp2 relaxed"
                     call logger%info("  charges, bond orders and the bonding "// &
                                      "analysis below are of the relaxed MP2 density")
                     if (allocated(settings%charges_scheme)) then
                        call run_czt_atomic_charges(settings, mol, fragment%charge, &
                                                    relaxed, result)
                     end if
                     if (allocated(settings%bond_order_scheme)) then
                        call report_relaxed_bond_orders(relaxed)
                     end if
                     if (bonding_analysis_kind(settings%bonding_analysis) &
                         == BONDING_GMS_QUAO) then
                        call relaxed_bonding_analysis(relaxed)
                     end if
                  end if
                  ! The dipole of the density the MP2 energy is the derivative
                  ! of. The reference's is deliberately not published after a
                  ! correlated method -- see the dipole block below -- and this
                  ! is the one that may be.
                  call publish_dipole(relaxed)
               end block
            end if

            ! The gradient of what was just computed, and only where that is
            ! literally true: a scaled MP2 is a different energy, and its
            ! gradient is not this one scaled -- the amplitudes enter the
            ! relaxed density and the Z-vector unscaled.
            if (do_gradient) then
               if (settings%scs_ss /= 1.0_dp .or. settings%scs_os /= 1.0_dp) then
                  call result%error%set(ERROR_VALIDATION, "a spin-scaled MP2 gradient "// &
                                        "is not the unscaled one rescaled: the "// &
                                        "amplitudes enter the relaxed density and the "// &
                                        "response equations, where the two spin cases "// &
                                        "are not separable afterwards. Run SCS-MP2 as "// &
                                        "an energy.")
                  result%has_error = .true.
                  call mol%destroy()
                  return
               end if
               call logger%info("  energy converged, computing the gradient")
               call grad_clock%start()
               ! Fitted correlation gets the fitted gradient. Not a refinement:
               ! `run_czt_ri_mp2` above computed a fitted energy, and the
               ! conventional gradient is the derivative of a different one.
               ! The auxiliary basis is rebuilt here rather than held from the
               ! energy step, so each branch owns and destroys its own and no
               ! error return in between has to remember to.
               if (settings%corr_density_fitting) then
                  call correlation_aux_basis(settings, fragment, symbols, corr_aux, error)
                  if (error%has_error()) then
                     call result%error%set(ERROR_VALIDATION, error%get_message())
                     result%has_error = .true.
                     call mol%destroy()
                     return
                  end if
                  ! One auxiliary basis for both halves when both are fitted,
                  ! which is not a simplification: `model.aux_basis` is the only
                  ! place a fitting set is named, so it is the only combination
                  ! a deck can express.
                  if (unrestricted) then
                     call czt_uri_mp2_gradient(mol, corr_aux, scf%orbitals, &
                                               scf%orbitals_beta, scf%orbital_energies, &
                                               scf%orbital_energies_beta, &
                                               scf%n_occupied, scf%n_occupied_beta, &
                                               result%gradient, error, n_frozen=frozen)
                  else
                     call czt_ri_mp2_gradient(mol, corr_aux, scf%orbitals, &
                                              scf%orbital_energies, nelec/2, &
                                              result%gradient, error, n_frozen=frozen, &
                                              fitted_reference=settings%density_fitting)
                  end if
                  call corr_aux%destroy()
               else if (settings%density_fitting) then
                  ! Exact correlation over a fitted reference. The correlation's
                  ! four-centre integrals are still built -- fitting the SCF makes
                  ! this consistent rather than cheap -- and only the reference
                  ! half moves onto the auxiliary basis.
                  call correlation_aux_basis(settings, fragment, symbols, corr_aux, error)
                  if (error%has_error()) then
                     call result%error%set(ERROR_VALIDATION, error%get_message())
                     result%has_error = .true.
                     call mol%destroy()
                     return
                  end if
                  call czt_mp2_gradient(mol, scf%orbitals, scf%orbital_energies, &
                                        nelec/2, result%gradient, error, &
                                        n_frozen=frozen, aux=corr_aux)
                  call corr_aux%destroy()
               else
                  call czt_mp2_gradient(mol, scf%orbitals, scf%orbital_energies, &
                                        nelec/2, result%gradient, error, &
                                        n_frozen=frozen)
               end if
               if (error%has_error()) then
                  call result%error%set(ERROR_VALIDATION, "MP2 gradient: "// &
                                        error%get_message())
                  result%has_error = .true.
                  call mol%destroy()
                  return
               end if
               result%has_gradient = .true.
               write (line, "(a,f10.2,a)") "  gradient done in ", grad_clock%get_elapsed_time(), " s"
               call logger%info(trim(line))
               if (settings%verbose) then
                  write (line, "(a,f20.12)") "  |gradient|     ", sqrt(sum(result%gradient**2))
                  call logger%info(trim(line))
               end if
            end if

            ! ---- the analytic Hessian, where it applies ------------------
            !
            ! A positive list, because everything not on it would return a
            ! plausible, converged, wrong matrix rather than fail loudly: a
            ! restricted reference over exact integrals, unscaled MP2,
            ! all-electron or frozen-core, exact or fitted. The core count flows
            ! straight into the correlation routine, so an ordinary `freeze_core`
            ! deck takes this path rather than central differences.
            !
            ! A fitted correlation (`ri-mp2`) is the reference's `rhf_hessian`
            ! plus `ri_mp2_correlation_hessian`; the exact one is
            ! `mp2_correlation_hessian` with the reference's skeleton and
            ! response beside it. The fitted block differentiates the energy
            ! reported, whereas the gradient above uses the fitted Z-vector
            ! operator, which sits about 1e-7 from the exact-reference
            ! derivative of that same energy -- the two agree to that and
            ! not to the last digit.
            if (do_hessian .and. settings%hessian_method == HESSIAN_METHOD_ANALYTIC &
                .and. full_rank &
                .and. settings%corr_density_fitting .and. mol%necpbas == 0) then
               call fitted_hessian_declined(settings, fragment, symbols, hessian_fallback, error)
               if (error%has_error()) then
                  call result%error%set(ERROR_VALIDATION, "MP2 Hessian: "// &
                                        error%get_message())
                  result%has_error = .true.
                  call aux%destroy()
                  call mol%destroy()
                  return
               end if
            end if
            ! A fitted reference is taken under a fitted correlation, where the
            ! block has the fitted operator's derivatives to use, and only
            ! when the reference's own metric inverts whole.
            mp2_df_reference = .false.
            if (do_hessian .and. settings%hessian_method == HESSIAN_METHOD_ANALYTIC &
                .and. .not. allocated(hessian_fallback) .and. full_rank &
                .and. settings%density_fitting .and. settings%corr_density_fitting &
                .and. .not. unrestricted .and. mol%necpbas == 0) then
               block
                  integer :: n_dropped
                  call df_metric_dropped(aux, n_dropped, error)
                  if (error%has_error()) then
                     call result%error%set(ERROR_VALIDATION, "MP2 Hessian: "// &
                                           error%get_message())
                     result%has_error = .true.
                     call aux%destroy()
                     call mol%destroy()
                     return
                  end if
                  mp2_df_reference = n_dropped == 0
                  if (.not. mp2_df_reference) then
                     hessian_fallback = "the fitted reference: its auxiliary metric "// &
                                        "drops a mode"
                  end if
               end block
            end if
            if (do_hessian .and. settings%hessian_method == HESSIAN_METHOD_ANALYTIC &
                .and. .not. allocated(hessian_fallback) &
                .and. .not. unrestricted .and. mol%necpbas == 0 &
                .and. (.not. settings%density_fitting .or. mp2_df_reference) &
                .and. .not. settings%pcm%enabled .and. fragment%n_caps == 0 &
                .and. settings%scs_ss == 1.0_dp .and. settings%scs_os == 1.0_dp) then
               block
                  real(dp), allocatable :: hcorr(:, :, :, :), href(:, :, :, :)
                  real(dp), allocatable :: mo1_ref(:, :, :, :)
                     !! The reference's nuclear responses, kept for the
                     !! correlation block so it does not solve them again
                  real(dp), allocatable :: hnuc(:, :, :, :), hresp(:, :, :, :)
                  type(timer_type) :: hess_clock
                  logical :: built, declined

                  built = .true.
                  declined = .false.
                  call hess_clock%start()
                  if (settings%corr_density_fitting) then
                     call logger%info("  computing the analytic RI-MP2 Hessian")
                     ! `href` is the whole reference -- skeleton, response and
                     ! nuclear repulsion -- and `hcorr` the correlation block,
                     ! as in the exact branch below.
                     if (mp2_df_reference) then
                        call df_rhf_hessian(mol, aux, scf%density, scf%orbitals, &
                                            scf%orbital_energies, scf%n_occupied, href, error, &
                                            controls=response_controls_t( &
                                            max_iter=settings%hessian_response_max_iter, &
                                            tol=settings%hessian_response_tol, &
                                            batch=settings%hessian_response_batch), &
                                            mo1=mo1_ref)
                     else
                        call rhf_hessian(mol, scf%density, &
                                         scf%orbitals, scf%orbital_energies, scf%n_occupied, &
                                         href, error, &
                                         max_iter=settings%hessian_response_max_iter, &
                                         tol=settings%hessian_response_tol, &
                                         batch=settings%hessian_response_batch, &
                                         mo1=mo1_ref)
                     end if
                     if (.not. error%has_error()) then
                        call correlation_aux_basis(settings, fragment, symbols, corr_aux, error)
                     end if
                     if (.not. error%has_error() .and. mp2_df_reference) then
                        call ri_mp2_correlation_hessian( &
                           mol, corr_aux, scf%orbitals, scf%orbital_energies, &
                           scf%n_occupied, hcorr, error, n_frozen=frozen, &
                           tol=settings%hessian_response_tol, &
                           max_iter=settings%hessian_response_max_iter, &
                           batch=settings%hessian_response_batch, declined=declined, &
                           ref_aux=aux, mo1_in=mo1_ref)
                        call corr_aux%destroy()
                     else if (.not. error%has_error()) then
                        call ri_mp2_correlation_hessian( &
                           mol, corr_aux, scf%orbitals, scf%orbital_energies, &
                           scf%n_occupied, hcorr, error, n_frozen=frozen, &
                           tol=settings%hessian_response_tol, &
                           max_iter=settings%hessian_response_max_iter, &
                           batch=settings%hessian_response_batch, declined=declined, &
                           mo1_in=mo1_ref)
                        call corr_aux%destroy()
                     end if
                     ! A metric that drops a mode is correct by differences
                     ! instead, so not worth a failed run; any other error is a
                     ! fault and fails it below.
                     if (error%has_error() .and. declined) then
                        hessian_fallback = "the fitted correlation block: "//error%get_message()
                        call error%clear()
                        built = .false.
                     else if (.not. error%has_error()) then
                        hcorr = hcorr + href
                     end if
                  else
                     call logger%info("  computing the analytic MP2 Hessian")
                     ! The correlation block plus the reference's AO-dependent
                     ! skeleton come from one shared integral sweep; the
                     ! reference's CPHF response and the nuclear repulsion
                     ! complete the total, which is `rhf_hessian`'s own split.
                     call mp2_correlation_hessian(mol, scf%orbitals, &
                                                  scf%orbital_energies, scf%density, &
                                                  scf%n_occupied, frozen, hcorr, href, error)
                     if (.not. error%has_error()) then
                        call nuclear_repulsion_hessian(mol%charges, &
                                                       mol%coords, hnuc, error)
                     end if
                     if (.not. error%has_error()) then
                        call response_hessian(mol, scf%density, scf%orbitals, &
                                              scf%orbital_energies, scf%n_occupied, &
                                              hresp, error)
                     end if
                     if (.not. error%has_error()) hcorr = hcorr + href + hresp + hnuc
                  end if
                  if (error%has_error()) then
                     call result%error%set(ERROR_VALIDATION, "MP2 Hessian: "// &
                                           error%get_message())
                     result%has_error = .true.
                     call mol%destroy()
                     return
                  end if
                  if (built) then
                     call hessian_to_matrix(hcorr, result%hessian)
                     result%has_hessian = .true.
                     write (line, "(a,f10.2,a)") "  Hessian done in ", &
                        hess_clock%get_elapsed_time(), " s"
                     call logger%info(trim(line))
                  end if
               end block
            end if

            if (settings%verbose) then
               write (line, "(a,i0,a,i0,a,i0)") "  MP2: frozen ", mp2%n_frozen, "  occupied ", &
                  mp2%n_occupied, "  virtual ", mp2%n_virtual
               call logger%info(trim(line))
               write (line, "(a,f20.12)") "  E(OS)          ", mp2%opposite_spin
               call logger%info(trim(line))
               write (line, "(a,f20.12)") "  E(SS)          ", mp2%same_spin
               call logger%info(trim(line))
               write (line, "(a,f20.12)") "  E(corr)        ", mp2%correlation
               call logger%info(trim(line))
               if (settings%scs_ss /= 1.0_dp .or. settings%scs_os /= 1.0_dp) then
                  write (line, "(a,f6.3,a,f6.3)") "  spin scaling:  SS x", settings%scs_ss, "   OS x", settings%scs_os
                  call logger%info(trim(line))
                  write (line, "(a,f20.12)") "  E(corr) scaled ", result%energy%mp2%total()
                  call logger%info(trim(line))
               end if
               write (line, "(a,f20.12)") "  E total        ", result%energy%total()
               call logger%info(trim(line))
            end if
         end block
      end if
      call aux%destroy()

      if (settings%run_cc) then
         block
            type(cc_result_t) :: cc
            type(rcc_result_t) :: rcc
            type(ucc_result_t) :: ucc
            type(rcc_state_t) :: cc_state
            type(rcc_lambda_t) :: cc_lambda
            type(rcc_triples_terms_t), allocatable :: cc_triples_terms
            ! Allocated only for (T). Unallocated, it is an absent optional
            ! argument to everything it is passed to below.
            real(dp) :: cc_tol
            integer :: frozen, cc_iterations
            logical :: cc_converged, spin_adapted
            type(rcc_f12_t) :: f12_terms
            integer :: f12_variant
            integer :: n_alpha, n_beta
            real(dp) :: cc_mp2, cc_singles, cc_doubles, cc_triples

            ! The same frozen-core rule the MP2 block applies, deliberately
            ! duplicated rather than hoisted: the two blocks are independent.
            !
            frozen = settings%n_frozen_core
            if (frozen < 0) then
               if (ecp_refuses_auto_frozen_core(mol%core_electrons, error)) then
                  call result%error%set(ERROR_VALIDATION, error%get_message())
                  result%has_error = .true.
                  call mol%destroy()
                  return
               end if
               frozen = core_orbital_count(fragment%real_element_numbers())
            end if
            if (.not. settings%freeze_core) frozen = 0

            ! Which formulation. Both are exact for a closed shell and agree to
            ! machine precision -- that identity is asserted by
            ! `test_mqc_czt_rcc` -- so this chooses how the same number is
            ! computed, not which number.
            spin_adapted = settings%cc_spin_adapted
            f12_variant = f12_variant_from_name(settings%cc_f12_variant)
            ! Not a preference when the reference is unrestricted. The
            ! spin-adapted formulation is derived for a closed shell and has no
            ! beta orbitals to be given. Fitted, `run_czt_uccsd` takes them;
            ! with conventional integrals the spin-orbital one does.
            if (unrestricted) spin_adapted = .false.
            ! The same split the unrestricted SCF made: the excess spin is
            ! alpha, so multiplicity 2S+1 puts S more electrons there.
            n_alpha = (nelec + fragment%multiplicity - 1)/2
            n_beta = nelec - n_alpha

            if (settings%corr_density_fitting) then
               call correlation_aux_basis(settings, fragment, symbols, corr_aux, error)
               if (error%has_error()) then
                  call result%error%set(ERROR_VALIDATION, error%get_message())
                  result%has_error = .true.
                  call mol%destroy()
                  return
               end if
               if (settings%run_f12 .and. f12_variant /= F12_PERTURBATIVE) then
                  ! The geminals come first, because the equations read them.
                  f12_terms%variant = f12_variant
                  call add_f12_correction(settings, fragment, symbols, mol, corr_aux, scf, &
                                          nelec/2, frozen, result, error, dressing=f12_terms)
                  if (.not. error%has_error()) then
                     call run_czt_rccsd(mol, scf%orbitals, scf%orbital_energies, &
                                        nelec/2, frozen, settings%cc_max_iter, &
                                        settings%cc_tolerance, settings%cc_triples, &
                                        settings%verbose, rcc, error, &
                                        diis_vectors=settings%cc_diis_size, aux=corr_aux, &
                                        f12=f12_terms)
                     result%energy%f12%correction = result%energy%f12%correction + rcc%e_f12
                  end if
                  call f12_terms%destroy()
               else if (settings%run_f12) then
                  call run_czt_rccsd(mol, scf%orbitals, scf%orbital_energies, &
                                     nelec/2, frozen, settings%cc_max_iter, &
                                     settings%cc_tolerance, settings%cc_triples, &
                                     settings%verbose, rcc, error, &
                                     diis_vectors=settings%cc_diis_size, aux=corr_aux, &
                                     state=cc_state)
                  if (.not. error%has_error()) then
                     ! It reads the amplitudes alone, and the integrals are the
                     ! larger part of the memory.
                     cc_state%eris = rcc_eris_t()
                     call add_f12_correction(settings, fragment, symbols, mol, corr_aux, scf, &
                                             nelec/2, frozen, result, error, cc_state)
                  end if
                  call cc_state%destroy()
               else if (spin_adapted .and. do_gradient) then
                  ! The energy's error is second order in the amplitudes' and
                  ! the gradient's is first, so a tolerance that is ample for
                  ! one leaves the other visibly short.
                  cc_tol = min(settings%cc_tolerance, CC_GRADIENT_ENERGY_TOL)
                  call run_czt_rccsd(mol, scf%orbitals, scf%orbital_energies, &
                                     nelec/2, frozen, settings%cc_max_iter, &
                                     cc_tol, settings%cc_triples, &
                                     settings%verbose, rcc, error, &
                                     diis_vectors=settings%cc_diis_size, aux=corr_aux, &
                                     state=cc_state)
               else if (spin_adapted) then
                  call run_czt_rccsd(mol, scf%orbitals, scf%orbital_energies, &
                                     nelec/2, frozen, settings%cc_max_iter, &
                                     settings%cc_tolerance, settings%cc_triples, &
                                     settings%verbose, rcc, error, &
                                     diis_vectors=settings%cc_diis_size, aux=corr_aux)
               else if (unrestricted) then
                  call run_czt_uccsd(mol, corr_aux, scf%orbitals, scf%orbitals_beta, &
                                     scf%orbital_energies, scf%orbital_energies_beta, &
                                     n_alpha, n_beta, frozen, settings%cc_max_iter, &
                                     settings%cc_tolerance, settings%cc_triples, &
                                     settings%verbose, ucc, error, &
                                     diis_vectors=settings%cc_diis_size)
               else
                  call run_czt_ccsd(mol, scf%orbitals, scf%orbital_energies, &
                                    nelec/2, frozen, settings%cc_max_iter, &
                                    settings%cc_tolerance, settings%cc_triples, &
                                    settings%verbose, cc, error, &
                                    diis_vectors=settings%cc_diis_size, aux=corr_aux)
               end if
               call corr_aux%destroy()
            else
               if (spin_adapted) then
                  call run_czt_rccsd(mol, scf%orbitals, scf%orbital_energies, &
                                     nelec/2, frozen, settings%cc_max_iter, &
                                     settings%cc_tolerance, settings%cc_triples, &
                                     settings%verbose, rcc, error, &
                                     diis_vectors=settings%cc_diis_size)
               else if (unrestricted) then
                  call run_czt_ccsd(mol, scf%orbitals, scf%orbital_energies, &
                                    n_alpha, frozen, settings%cc_max_iter, &
                                    settings%cc_tolerance, settings%cc_triples, &
                                    settings%verbose, cc, error, &
                                    diis_vectors=settings%cc_diis_size, &
                                    coeff_b=scf%orbitals_beta, &
                                    orbital_energies_b=scf%orbital_energies_beta, &
                                    n_occ_b=n_beta)
               else
                  call run_czt_ccsd(mol, scf%orbitals, scf%orbital_energies, &
                                    nelec/2, frozen, settings%cc_max_iter, &
                                    settings%cc_tolerance, settings%cc_triples, &
                                    settings%verbose, cc, error, &
                                    diis_vectors=settings%cc_diis_size)
               end if
            end if
            if (error%has_error()) then
               call result%error%set(ERROR_VALIDATION, "CCSD: "//error%get_message())
               result%has_error = .true.
               call mol%destroy()
               return
            end if

            ! The three result types carry the same components under the same
            ! names, so everything below this line is written once.
            if (spin_adapted) then
               cc_mp2 = rcc%e_mp2
               cc_singles = rcc%e_singles
               cc_doubles = rcc%e_doubles
               cc_triples = rcc%e_triples
               cc_iterations = rcc%iterations
               cc_converged = rcc%converged
            else if (unrestricted .and. settings%corr_density_fitting) then
               cc_mp2 = ucc%e_mp2
               cc_singles = ucc%e_singles
               cc_doubles = ucc%e_doubles
               cc_triples = ucc%e_triples
               cc_iterations = ucc%iterations
               cc_converged = ucc%converged
            else
               cc_mp2 = cc%e_mp2
               cc_singles = cc%e_singles
               cc_doubles = cc%e_doubles
               cc_triples = cc%e_triples
               cc_iterations = cc%iterations
               cc_converged = cc%converged
            end if

            ! `energy_t` sums scf + mp2%total() + cc%total(), so only the
            ! components go in, and all three separately rather than a lumped
            ! correlation energy.
            result%energy%cc%singles = cc_singles
            result%energy%cc%doubles = cc_doubles
            result%energy%cc%triples = cc_triples
            if (settings%verbose) then
               ! Which formulation ran is said out loud: the two agree to
               ! machine precision, so nothing in the numbers below reveals it.
               if (spin_adapted) then
                  call logger%info("  CCSD: spin-adapted (spatial orbitals)")
               else if (unrestricted .and. settings%corr_density_fitting) then
                  call logger%info("  CCSD: unrestricted (spatial orbitals of each spin)")
               else
                  call logger%info("  CCSD: spin orbitals")
               end if
               write (line, "(a,i0,a,l1)") "  CCSD: iterations ", cc_iterations, "  converged ", cc_converged
               call logger%info(trim(line))
               write (line, "(a,f20.12)") "  E(MP2)         ", cc_mp2
               call logger%info(trim(line))
               write (line, "(a,f20.12)") "  E(singles)     ", cc_singles
               call logger%info(trim(line))
               write (line, "(a,f20.12)") "  E(doubles)     ", cc_doubles
               call logger%info(trim(line))
               if (settings%cc_triples) then
                  write (line, "(a,f20.12)") "  E(T)           ", cc_triples
                  call logger%info(trim(line))
               end if
               write (line, "(a,f20.12)") "  E(corr)        ", result%energy%cc%total()
               call logger%info(trim(line))
               write (line, "(a,f20.12)") "  E total        ", result%energy%total()
               call logger%info(trim(line))
            end if

            ! ---- dE/dR, analytically --------------------------------------
            ! Only the combination `cc_gradient_decline_reason` let through
            ! reaches here: fitted, spin-adapted CCSD or CCSD(T) over an exact
            ! closed shell.
            if (do_gradient) then
               call logger%info("  energy converged, computing the gradient")
               call grad_clock%start()
               call cc_grad_phases%start()
               if (settings%cc_triples) then
                  ! The correction's derivative with respect to the amplitudes
                  ! drives the Lambda equations, and its derivatives with
                  ! respect to the orbital energies and the integrals join the
                  ! densities. All three come from one pass.
                  call cc_grad_phases%begin("triples' terms")
                  allocate (cc_triples_terms)
                  call rccsd_triples_terms(cc_state, cc_triples_terms)
                  call cc_grad_phases%lap()
               end if
               call cc_grad_phases%begin("Lambda equations")
               call run_czt_rccsd_lambda(cc_state, settings%cc_max_iter, CC_LAMBDA_TOL, &
                                         settings%verbose, cc_lambda, error, &
                                         diis_vectors=settings%cc_diis_size, &
                                         triples=cc_triples_terms)
               call cc_grad_phases%lap()
               if (.not. error%has_error()) then
                  call correlation_aux_basis(settings, fragment, symbols, corr_aux, error)
               end if
               if (.not. error%has_error()) then
                  call cc_grad_phases%begin("densities and assembly")
                  call czt_ri_ccsd_gradient(mol, corr_aux, scf%orbitals, &
                                            scf%orbital_energies, cc_state, cc_lambda, &
                                            result%gradient, error, &
                                            triples=cc_triples_terms)
                  call cc_grad_phases%lap()
                  call corr_aux%destroy()
               end if
               if (error%has_error()) then
                  call result%error%set(ERROR_VALIDATION, "CCSD gradient: "// &
                                        error%get_message())
                  result%has_error = .true.
                  call mol%destroy()
                  return
               end if
               call cc_state%destroy()
               call cc_lambda%destroy()
               result%has_gradient = .true.
               ! Each phase beside the others, since each also prints a table
               ! of its own and none of those says what the whole cost.
               call cc_grad_phases%finish()
               call cc_grad_phases%report("coupled cluster gradient")
               write (line, "(a,f10.2,a)") "  gradient done in ", &
                  grad_clock%get_elapsed_time(), " s"
               call logger%info(trim(line))
               if (settings%verbose) then
                  write (line, "(a,f20.12)") "  |gradient|     ", sqrt(sum(result%gradient**2))
                  call logger%info(trim(line))
               end if
            end if
         end block
      end if

      ! ---- a double hybrid's perturbative term -------------------------------
      !
      ! Part of the functional, not a correction on top of it: a deck asking for
      ! B2PLYP that received only the Kohn-Sham part would get a converged energy
      ! that is wrong by tens of millihartree.
      if (kohn_sham) then
         if (xc%pt2_fraction /= 0.0_dp) then
            block
               type(mp2_result_t) :: dh_mp2
               integer :: dh_frozen

               dh_frozen = settings%n_frozen_core
               if (dh_frozen < 0) then
               if (ecp_refuses_auto_frozen_core(mol%core_electrons, error)) then
                  call result%error%set(ERROR_VALIDATION, error%get_message())
                  result%has_error = .true.
                  call xc%destroy()
                  call mol%destroy()
                  return
               end if
               dh_frozen = core_orbital_count(fragment%real_element_numbers())
               end if
               if (.not. settings%freeze_core) dh_frozen = 0

               ! Fitted when the deck *named* an auxiliary basis, exact
               ! otherwise -- `named` rather than merely present, because
               ! `scf_config_t%aux_basis_set` carries a default that cuEST needs
               ! and every deck therefore has one.
               !
               ! The gradient below makes the same choice, so that an `Energy`
               ! run and a `Gradient` run of one deck report the same energy:
               ! `czt_ri_mp2_gradient` differentiates the fitted
               ! correlation, `czt_mp2_gradient` the exact one. `nelec/2` is
               ! not an occupied count for an open shell, so the unrestricted
               ! calls take the SCF's own per-spin counts rather than deriving
               ! one.
               if (pt2_is_fitted(settings)) then
                  call correlation_aux_basis(settings, fragment, symbols, corr_aux, error)
                  if (error%has_error()) then
                     call result%error%set(ERROR_VALIDATION, error%get_message())
                     result%has_error = .true.
                     call xc%destroy()
                     call mol%destroy()
                     return
                  end if
                  if (unrestricted) then
                     call run_czt_uri_mp2(mol, corr_aux, scf%orbitals, scf%orbitals_beta, &
                                          scf%orbital_energies, scf%orbital_energies_beta, &
                                          scf%n_occupied, scf%n_occupied_beta, &
                                          scf%energy, dh_mp2, error, n_frozen=dh_frozen)
                  else if (settings%local%enabled) then
                     call run_local_mp2(settings, fragment, mol, corr_aux, scf, nelec/2, &
                                        dh_frozen, dh_mp2, error)
                  else
                     call run_czt_ri_mp2(mol, corr_aux, scf%orbitals, &
                                         scf%orbital_energies, nelec/2, &
                                         scf%energy, dh_mp2, error, n_frozen=dh_frozen)
                  end if
                  call corr_aux%destroy()
               else
                  if (unrestricted) then
                     call run_czt_ump2(mol, scf%orbitals, scf%orbitals_beta, &
                                       scf%orbital_energies, scf%orbital_energies_beta, &
                                       scf%n_occupied, scf%n_occupied_beta, &
                                       scf%energy, dh_mp2, error, n_frozen=dh_frozen)
                  else
                     call run_czt_mp2(mol, scf%orbitals, scf%orbital_energies, &
                                      nelec/2, scf%energy, dh_mp2, error, &
                                      n_frozen=dh_frozen)
                  end if
               end if
               if (error%has_error()) then
                  call result%error%set(ERROR_VALIDATION, "double hybrid: "// &
                                        error%get_message())
                  result%has_error = .true.
                  call xc%destroy()
                  call mol%destroy()
                  return
               end if

               ! Scaled here and stored already scaled, in the field `total` adds
               ! beside the SCF rather than in `mp2` -- see `energy_t`.
               result%energy%dh_pt2 = xc%pt2_fraction*dh_mp2%correlation
               if (settings%verbose) then
                  write (line, "(a,f6.3,a,f20.12)") "  double hybrid: PT2 x", xc%pt2_fraction, " = ", result%energy%dh_pt2
                  call logger%info(trim(line))
                  write (line, "(a,f20.12)") "  E total        ", result%energy%total()
                  call logger%info(trim(line))
               end if

               ! The perturbative term's gradient, on top of the Kohn-Sham one
               ! already in `result%gradient`. Two calls rather than one because
               ! only the first half is variational: the reference gradient
               ! needs no response, and this one is almost entirely response.
               !
               ! The gradient follows the energy on both axes: fitted
               ! correlation is differentiated by `czt_ri_mp2_gradient` and
               ! exact correlation by `czt_mp2_gradient`, and a fitted
               ! reference is differentiated as fitted by either.
               !
               ! `nelec/2` is an occupied count at both calls because an open
               ! shell cannot reach them: the reference gradient block above
               ! refuses an unrestricted double hybrid, and an `mp2` deck that
               ! would bypass that block is refused unrestricted earlier still.
               ! The energy a few lines up has no such gate and branches to
               ! `run_czt_ump2` instead.
               if (do_gradient) then
                  block
                     real(dp), allocatable :: dh_grad(:, :)
                     type(czt_molecule_t), target :: dh_aux
                     type(czt_molecule_t), pointer :: dh_aux_arg

                     ! One auxiliary basis, serving whichever halves are
                     ! fitted. Rebuilt here because the SCF's copy was destroyed
                     ! above.
                     dh_aux_arg => null()
                     if (pt2_is_fitted(settings) .or. settings%density_fitting) then
                        call correlation_aux_basis(settings, fragment, symbols, dh_aux, error)
                        if (error%has_error()) then
                           call result%error%set(ERROR_VALIDATION, error%get_message())
                           result%has_error = .true.
                           call xc%destroy()
                           call mol%destroy()
                           return
                        end if
                        dh_aux_arg => dh_aux
                     end if
                     if (pt2_is_fitted(settings)) then
                        call czt_ri_mp2_gradient(mol, dh_aux, scf%orbitals, &
                                                 scf%orbital_energies, &
                                                 nelec/2, dh_grad, error, &
                                                 n_frozen=dh_frozen, &
                                                 fitted_reference=settings%density_fitting, &
                                                 xc=xc, scf_density=scf%density, &
                                                 pt2_scale=xc%pt2_fraction)
                     else
                        call czt_mp2_gradient(mol, scf%orbitals, scf%orbital_energies, &
                                              nelec/2, dh_grad, error, &
                                              xc=xc, scf_density=scf%density, &
                                              pt2_scale=xc%pt2_fraction, aux=dh_aux_arg)
                     end if
                     if (associated(dh_aux_arg)) call dh_aux%destroy()
                     if (error%has_error()) then
                        call result%error%set(ERROR_VALIDATION, "double hybrid "// &
                                              "gradient: "//error%get_message())
                        result%has_error = .true.
                        call xc%destroy()
                        call mol%destroy()
                        return
                     end if
                     result%gradient = result%gradient + dh_grad
                     if (settings%verbose) then
                        write (line, "(a,f20.12)") "  |gradient|     ", &
                           sqrt(sum(result%gradient**2))
                        call logger%info(trim(line))
                     end if
                  end block
               end if
            end block
         end if
      end if

      ! The dipole moment, in atomic units, about the input frame's origin.
      !
      ! **Fixed at the origin rather than the molecule's centroid**, and that is
      ! about the derivative rather than about the dipole. The semi-numerical
      ! Hessian differences this across displaced geometries, so an origin that
      ! travelled with the nuclei would make the difference the derivative of
      ! the wrong function. For a neutral molecule the two agree anyway; for a
      ! charged one only this choice is differentiable.
      !
      ! `mol%charges` is the ECP-reduced charge, which is what pairs with the
      ! electrons actually in the density -- the same reasoning
      ! `assemble_dipole_derivatives` sets out, and the opposite of what the
      ! exchange-correlation grid needs.
      !
      ! Setting this is also what gives the *fallback* Hessian its infrared
      ! intensities. `mqc_semi_numerical_hessian` already collects a dipole at
      ! every displacement and calls `finite_diff_dipole_derivatives` when it
      ! has one at each; until now `has_dipole` was never true on this path, so
      ! it never did. Only tblite set it, which is why an xTB run printed
      ! intensities and a Hartree-Fock one did not.
      !
      ! **Not after a correlated method**, and that omission is the point rather
      ! than a gap. `scf%density` is the reference's, so what this builds is the
      ! reference's dipole -- and the semi-numerical Hessian differences
      ! `result%dipole` into infrared intensities. Publishing it from an MP2 or
      ! a double-hybrid run would report intensities from a density the energy
      ! and the gradient do not use: right in shape, wrong by the correlation,
      ! and silent about it. The analytic double-hybrid path adds the relaxed
      ! density's contribution explicitly for exactly this reason; the
      ! fallback has no way to.
      !
      ! Leaving `has_dipole` false costs a correlated run its dipole and its
      ! intensities. That is the better failure: a missing number is noticed and
      ! a plausible wrong one is not. Restoring it means computing the relaxed
      ! density here, which is the perturbative term's own machinery and belongs
      ! with it.
      block
         real(dp), allocatable :: dip_ao(:, :, :)
         real(dp) :: mu(3)
         integer :: comp, iat
         logical :: correlated

         correlated = settings%run_mp2 .or. settings%run_cc
         if (kohn_sham) correlated = correlated .or. xc%pt2_fraction /= 0.0_dp

         call multipole_matrices(mol, [0.0_dp, 0.0_dp, 0.0_dp], 1, dip_ao, error)
         if (correlated .and. .not. error%has_error()) then
            deallocate (dip_ao)
         else if (.not. error%has_error()) then
            do comp = 1, 3
               mu(comp) = -sum(scf%density*dip_ao(:, :, comp))
            end do
            if (unrestricted .and. allocated(scf%density_beta)) then
               do comp = 1, 3
                  mu(comp) = mu(comp) - sum(scf%density_beta*dip_ao(:, :, comp))
               end do
            end if
            do iat = 1, mol%natm
               mu = mu + mol%charges(iat)*mol%coords(:, iat)
            end do
            result%dipole = mu
            result%has_dipole = .true.
            deallocate (dip_ao)
         else
            ! A dipole is a convenience here, not the calculation. Losing it
            ! must not fail a run that otherwise converged.
            call error%clear()
         end if
      end block

      ! The frontier pair, from the orbital energies the SCF already produced.
      if (allocated(scf%orbital_energies)) then
         if (scf%n_occupied >= 1 .and. scf%n_occupied < size(scf%orbital_energies)) then
            result%homo = scf%orbital_energies(scf%n_occupied)
            result%lumo = scf%orbital_energies(scf%n_occupied + 1)
            result%has_orbitals = .true.
         end if
      end if

      ! Said here, once, for every reason above that left the request unmet:
      ! the caller takes a false `has_hessian` as a cue to difference the
      ! gradient, and a deck that asked for a Hessian and gets 6N gradient
      ! evaluations should be told why before they start.
      if (do_hessian .and. .not. result%has_hessian .and. .not. result%has_error) then
         if (settings%hessian_method /= HESSIAN_METHOD_ANALYTIC) then
            ! A request, not a limitation, so it is information and not a warning.
            call logger%info("  analytic Hessian skipped: keywords.hessian.method is not "// &
                             '"analytic"; using the semi-numerical path')
         else
            if (allocated(hessian_fallback)) then
               call logger%warning("no analytic Hessian for this run: "//hessian_fallback)
            else
               call logger%warning("no analytic Hessian for this run: "// &
                                   hessian_decline_reason(settings, unrestricted, kohn_sham, &
                                                          xc, fragment%n_caps, &
                                                          mol%necpbas > 0))
            end if
            call logger%warning("  taking it by central differences of the analytic gradient instead")
            ! The differenced Hessian is built by the caller from displaced
            ! gradients, none of which comes back here, so the polarizability
            ! derivatives are taken now, at the reference geometry, and the
            ! caller carries them across. The displacement route would repeat
            ! the caller's own displacements and is left out.
            if (settings%raman) then
               if (settings%raman_method == RAMAN_METHOD_DISPLACEMENTS) then
                  call logger%warning("  Raman activities by displacements accompany "// &
                                      "the analytic Hessian and are not computed on "// &
                                      "this path; the analytic and finite-field "// &
                                      "methods are")
               else
                  call raman_derivatives()
               end if
            end if
         end if
      end if

      if (kohn_sham) call xc%destroy()
      call mol%destroy()

   contains

      subroutine raman_derivatives()
         !! The polarizability's Cartesian derivatives, for Raman activities
         !!
         !! A failure is a warning: the frequencies and infrared intensities
         !! do not depend on it.
         type(error_t) :: raman_error
         real(dp), allocatable :: dalpha(:, :)
         real(dp) :: alpha0(3, 3)
         logical :: analytic_functional

         ! What the functional's third derivatives are built for.
         analytic_functional = .true.
         if (xc%active) analytic_functional = .not. (xc%any_mgga .or. xc%range_separated &
                                                     .or. xc%nlc_b /= 0.0_dp &
                                                     .or. xc%nlc_c /= 0.0_dp)

         if (settings%raman_method == RAMAN_METHOD_DISPLACEMENTS) then
            call polarizability_derivatives(settings, fragment%element_numbers, &
                                            symbols, fragment%coordinates, &
                                            nelec, scf%density, accel_kind, &
                                            diis_size, scf_conv, alpha0, &
                                            dalpha, raman_error)
         else if (settings%raman_method == RAMAN_METHOD_ANALYTIC &
                  .and. analytic_functional .and. full_rank) then
            call polarizability_derivatives_analytic(mol, scf%orbitals, &
                                                     scf%orbital_energies, &
                                                     scf%n_occupied, alpha0, &
                                                     dalpha, raman_error, xc=xc)
            if (raman_error%has_error()) then
               ! Its response solves can fail where an SCF in a field does
               ! not: a reference that is a saddle, or one with no gap.
               call logger%warning("  Raman: the analytic route failed ("// &
                                   raman_error%get_message()// &
                                   "); taking the finite-field one")
               call raman_error%clear()
               if (allocated(dalpha)) deallocate (dalpha)
               call polarizability_derivatives_field(settings, mol, nelec, &
                                                     scf%density, accel_kind, &
                                                     diis_size, scf_conv, alpha0, &
                                                     dalpha, raman_error, xc=xc)
            end if
         else
            ! The analytic route needs a functional's third derivative,
            ! built for LDA, GGA and their global hybrids, and assumes no
            ! orbital was removed from the basis, as the analytic Hessian
            ! does.
            if (settings%raman_method == RAMAN_METHOD_ANALYTIC) then
               call logger%info("  Raman: no analytic route for a meta-GGA, a "// &
                                "range-separated hybrid or non-local correlation, "// &
                                "nor with orbitals removed for linear dependence; "// &
                                "taking the finite-field one")
            end if
            call polarizability_derivatives_field(settings, mol, nelec, &
                                                  scf%density, accel_kind, &
                                                  diis_size, scf_conv, alpha0, &
                                                  dalpha, raman_error, xc=xc)
         end if
         if (raman_error%has_error()) then
            call logger%warning("  Raman activities could not be computed: "// &
                                raman_error%get_message())
         else
            call move_alloc(dalpha, result%polarizability_derivatives)
            result%polarizability = alpha0
            result%has_polarizability = .true.
         end if
      end subroutine raman_derivatives

      subroutine report_intrinsic_orbitals()
         !! IAO charges and intrinsic bond orbitals of the reference
         !!
         !! An unrestricted reference is done one spin at a time -- each spin's
         !! occupied orbitals give their own intrinsic atomic orbitals and are
         !! localised among themselves -- and the charges are the two spins'
         !! populations added. A failure is a warning, as for every analysis
         !! here.
         real(dp), allocatable :: q(:), q_beta(:), spin(:), pops(:, :), pops_beta(:, :)
         type(error_t) :: iao_error
         integer :: sweeps, sweeps_beta

         sweeps_beta = 0
         if (allocated(scf%density_beta)) then
            call intrinsic_one_spin(scf%orbitals(:, 1:scf%n_occupied), scf%density, q, &
                                    pops, sweeps, iao_error)
            call intrinsic_one_spin(scf%orbitals_beta(:, 1:scf%n_occupied_beta), &
                                    scf%density_beta, q_beta, pops_beta, sweeps_beta, &
                                    iao_error)
         else
            call intrinsic_one_spin(scf%orbitals(:, 1:scf%n_occupied), scf%density, q, &
                                    pops, sweeps, iao_error)
         end if
         if (iao_error%has_error()) then
            call logger%warning("  intrinsic orbitals could not be computed: "// &
                                iao_error%get_message())
            return
         end if
         if (allocated(q_beta)) then
            ! Each spin's charge is Z minus its population, so the nuclear
            ! charge is counted twice in the sum and not at all in the
            ! difference.
            spin = q_beta - q
            q = q + q_beta - mol%charges
            call print_ibo_report(pops, q, symbols, settings%intrinsic_exponent, &
                                  max(sweeps, sweeps_beta), spin_populations=spin, &
                                  populations_beta=pops_beta)
            call move_alloc(spin, result%iao_spin_populations)
            call move_alloc(pops_beta, result%ibo_populations_beta)
         else
            call print_ibo_report(pops, q, symbols, settings%intrinsic_exponent, sweeps)
         end if
         call move_alloc(q, result%iao_charges)
         call move_alloc(pops, result%ibo_populations)
         result%ibo_exponent = settings%intrinsic_exponent
         result%has_intrinsic_orbitals = .true.
      end subroutine report_intrinsic_orbitals

      subroutine intrinsic_one_spin(occupied, density, charges, populations, n_sweeps, iao_error)
         !! The whole analysis for one set of occupied orbitals
         real(dp), intent(in) :: occupied(:, :)   !! (n_ao, n_occ)
         real(dp), intent(in) :: density(:, :)    !! The density they make
         real(dp), allocatable, intent(out) :: charges(:)
            !! (natoms) nuclear charge minus this density's population
         real(dp), allocatable, intent(out) :: populations(:, :)
         integer, intent(out) :: n_sweeps
         type(error_t), intent(inout) :: iao_error

         real(dp), allocatable :: iao(:, :), localized(:, :)
         integer, allocatable :: owner(:)

         n_sweeps = 0
         call build_iao(mol, occupied, iao, owner, iao_error)
         call iao_charges(mol, density, iao, owner, charges, iao_error)
         call ibo_localize(mol, occupied, iao, owner, localized, iao_error, &
                           exponent=settings%intrinsic_exponent, sweeps=n_sweeps)
         call ibo_populations(mol, localized, iao, owner, populations, iao_error)
      end subroutine intrinsic_one_spin

      subroutine report_relaxed_bond_orders(total_density)
         !! Mayer bond orders of a closed-shell correlated density
         !!
         !! The closed-shell expression, `sum (DS)_mu,nu (DS)_nu,mu` over the
         !! two atoms' functions, applied to a density that is not idempotent.
         !! That is the usual definition for a correlated wave function; the
         !! orders come out below the reference's because occupation has moved
         !! into antibonding orbitals.
         real(dp), intent(in) :: total_density(:, :)

         real(dp), allocatable :: orders(:, :), valences(:), s_bond(:, :)
         type(error_t) :: bo_error

         call mol%overlap(s_bond)
         call scheme_bond_orders(mol, settings%bond_order_scheme, total_density, s_bond, &
                                 orders, bo_error)
         if (bo_error%has_error()) then
            call logger%warning("  bond orders could not be computed: "// &
                                bo_error%get_message())
            return
         end if
         call mayer_valences(orders, valences)
         call print_mayer_report(orders, valences, symbols, &
                                 scheme=bond_order_heading(settings%bond_order_scheme))
         call move_alloc(orders, result%bond_orders)
         call move_alloc(valences, result%bond_order_valences)
         result%bond_order_scheme = trim(settings%bond_order_scheme)
         result%has_bond_orders = .true.
      end subroutine report_relaxed_bond_orders

      subroutine publish_dipole(total_density)
         !! The dipole moment of a total density, in atomic units, origin at zero
         real(dp), intent(in) :: total_density(:, :)

         real(dp), allocatable :: dip_ao(:, :, :)
         real(dp) :: mu(3)
         type(error_t) :: dip_error
         integer :: comp, iat

         call multipole_matrices(mol, [0.0_dp, 0.0_dp, 0.0_dp], 1, dip_ao, dip_error)
         ! A convenience, not the calculation: losing it must not fail the run.
         if (dip_error%has_error()) return
         do comp = 1, 3
            mu(comp) = -sum(total_density*dip_ao(:, :, comp))
         end do
         do iat = 1, mol%natm
            mu = mu + mol%charges(iat)*mol%coords(:, iat)
         end do
         result%dipole = mu
         result%has_dipole = .true.
      end subroutine publish_dipole

      subroutine relaxed_bonding_analysis(total_density)
         !! The quasi-atomic analysis of a correlated one-particle density
         !!
         !! On its natural orbitals and their occupations, which is how the
         !! analysis takes any wave function that is not one determinant. No
         !! energy resolution: there is no two-particle density to contract.
         !! With a minimal basis that carries atomic correlating shells, the
         !! density outside the quasi-atomic span is assigned to atoms as well.
         real(dp), intent(in) :: total_density(:, :)

         real(dp), allocatable :: s_ao(:, :), natural(:, :), occupations(:)
         type(error_t) :: analysis_error

         call mol%overlap(s_ao)
         call density_natural_orbitals(total_density, s_ao, natural, occupations, &
                                       analysis_error)
         if (.not. analysis_error%has_error()) then
            call run_quao_analysis(mol, fragment%element_numbers, symbols, &
                                   fragment%coordinates, natural, nelec, &
                                   analysis_error, verbose=settings%verbose, &
                                   threshold=settings%bonding_threshold, &
                                   occupations=occupations, &
                                   reference_orbitals=scf%orbitals, &
                                   max_sweeps=settings%bonding_max_sweeps, &
                                   rows=result%quao_rows, &
                                   cube=settings%bonding_cube, &
                                   cube_stem=cube_file_stem(settings%bonding_cube), &
                                   molden=settings%bonding_molden, &
                                   minimal_basis=trim(settings%bonding_minimal_basis), &
                                   correlating_summary=result%quao_correlating)
         end if
         if (analysis_error%has_error()) then
            call logger%warning("  the bonding analysis could not run: "// &
                                analysis_error%get_message())
         end if
         result%has_quao_rows = allocated(result%quao_rows%atom_bond_index)
      end subroutine relaxed_bonding_analysis

      subroutine report_natural_orbitals(total_density, source)
         !! Diagonalise a total density, print its occupations and store them
         !!
         !! A failure is a warning and not an error, as for every analysis
         !! here: the energy is already right.
         real(dp), intent(in) :: total_density(:, :)
         character(len=*), intent(in) :: source
            !! Which density this is; stored beside the occupations

         real(dp), allocatable :: s_ao(:, :), natural(:, :), occupations(:)
         type(natural_occupation_summary_t) :: summary
         type(error_t) :: no_error

         call mol%overlap(s_ao)
         call density_natural_orbitals(total_density, s_ao, natural, occupations, no_error)
         if (no_error%has_error()) then
            call logger%warning("  natural orbitals could not be computed: "// &
                                no_error%get_message())
            return
         end if
         call summarize_natural_occupations(occupations, summary)
         call print_natural_orbital_report(occupations, summary, source)
         call move_alloc(occupations, result%natural_occupations)
         result%natural_orbital_density = source
         result%natural_unpaired_linear = summary%unpaired_linear
         result%natural_unpaired_quadratic = summary%unpaired_quadratic
         result%natural_fractional = summary%n_fractional
         result%has_natural_orbitals = .true.
      end subroutine report_natural_orbitals
   end subroutine run_czt_hf

   function cc_gradient_decline_reason(settings, unrestricted) result(reason)
      !! What stops a coupled cluster gradient, or an empty string
      type(cuest_scf_settings_t), intent(in) :: settings
      logical, intent(in) :: unrestricted
      character(len=:), allocatable :: reason

      if (.not. settings%corr_density_fitting) then
         reason = "conventional integrals (ask for ri-ccsd, with model.aux_basis)"
      else if (unrestricted) then
         reason = "an open shell"
      else if (.not. settings%cc_spin_adapted) then
         reason = "the spin-orbital formulation (keywords.cc.spin_adapted false)"
      else if (settings%density_fitting) then
         reason = "a density-fitted reference (keywords.scf.density_fitting)"
      else
         reason = ""
      end if
   end function cc_gradient_decline_reason

   function local_correlation_refusal(settings, unrestricted, do_gradient, do_hessian) &
      result(reason)
      !! What DLPNO-MP2 was asked for that it cannot do, or empty
      type(cuest_scf_settings_t), intent(in) :: settings
      logical, intent(in) :: unrestricted, do_gradient, do_hessian
      character(len=:), allocatable :: reason

      character(len=*), parameter :: LEAD = "DLPNO-MP2 (keywords.correlation.local) "

      reason = ""
      if (.not. settings%local%enabled) return
      if (unrestricted) then
         reason = LEAD//"is implemented for a closed-shell reference only: an open shell "// &
                  "needs localised orbitals and pair natural orbitals per spin. Use "// &
                  "'ri-mp2'."
      else if (do_gradient .or. do_hessian) then
         reason = LEAD//"has an energy only: no gradient or Hessian of it is implemented. "// &
                  "Set driver to 'Energy', or use 'ri-mp2'."
      else if (.not. settings%run_mp2 .and. .not. pt2_is_fitted(settings)) then
         reason = LEAD//"has no unfitted form, and this double hybrid names no fitting "// &
                  "basis. Set model.aux_basis or keywords.correlation.aux_basis."
      else if (settings%run_cc) then
         reason = LEAD//"is an MP2: there is no local coupled cluster here."
      else if (settings%pcm%enabled) then
         reason = LEAD//"with keywords.pcm is not implemented. Use 'ri-mp2', or run in the "// &
                  "gas phase."
      else if (len_trim(settings%ecp_set) > 0) then
         reason = LEAD//"has not been validated with an effective core potential "// &
                  "(model.ecp) and is refused. Use 'ri-mp2'."
      else if (settings%natural_orbitals .or. trim(settings%properties_density) == "relaxed") then
         reason = LEAD//"builds no relaxed density, which properties.natural_orbitals and "// &
                  "properties.density 'relaxed' need. Use 'ri-mp2'."
      else if (allocated(settings%fukui_population)) then
         reason = LEAD//"cannot supply properties.fukui: its ionised states are open "// &
                  "shells. Use 'ri-mp2'."
      end if
   end function local_correlation_refusal

   function separate_basis_refusal(settings, do_gradient, do_hessian) result(reason)
      !! What a correlation fitting set of its own cannot be combined with, or empty
      !!
      !! Over an exact reference the correlation set is the only one and
      !! everything follows it. Over a fitted reference the response equations
      !! differentiate the reference's fit too, and are written for one set.
      type(cuest_scf_settings_t), intent(in) :: settings
      logical, intent(in) :: do_gradient, do_hessian
      character(len=:), allocatable :: reason

      reason = ""
      if (.not. separate_correlation_basis(settings)) return
      if (.not. settings%density_fitting) return
      if (do_gradient .or. do_hessian .or. settings%natural_orbitals &
          .or. trim(settings%properties_density) == "relaxed" &
          .or. allocated(settings%fukui_population) &
          .or. (settings%pcm%enabled .and. trim(settings%pcm%correlation) == "ptd")) then
         reason = "keywords.correlation.aux_basis differs from the reference's "// &
                  "model.aux_basis: that is implemented for energies only, because the "// &
                  "response of a correlated energy over a fitted reference is written for "// &
                  "one fitting basis. Name one set for both, or drop "// &
                  "keywords.scf.density_fitting."
      end if
   end function separate_basis_refusal

   subroutine run_local_mp2(settings, fragment, mol, aux, scf, n_occ, n_frozen, mp2, error)
      !! DLPNO-MP2 on a converged closed-shell reference
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      type(czt_molecule_t), intent(in) :: mol, aux
      type(rhf_result_t), intent(in) :: scf
      integer, intent(in) :: n_occ, n_frozen
      type(mp2_result_t), intent(out) :: mp2
      type(error_t), intent(inout) :: error

      type(dlpno_reference_t) :: reference

      reference%coeff = scf%orbitals
      reference%eps = scf%orbital_energies
      reference%n_occ = n_occ
      reference%n_frozen = n_frozen
      reference%n_core = core_orbital_count(fragment%real_element_numbers())
      reference%scf_energy = scf%energy
      call run_czt_dlpno_mp2(mol, aux, reference, settings%local, mp2, error)
   end subroutine run_local_mp2

   function cosx_decline_reason(settings, unrestricted, do_gradient, do_hessian) result(reason)
      !! What a chain-of-spheres run was asked for that it cannot do, or empty
      !!
      !! The first condition that fails, as a phrase that completes "is not
      !! implemented with ...". A range-separated functional is refused by the
      !! SCF itself, which is the first place the functional is resolved.
      type(cuest_scf_settings_t), intent(in) :: settings
      logical, intent(in) :: unrestricted
      logical, intent(in) :: do_gradient
      logical, intent(in) :: do_hessian
      character(len=:), allocatable :: reason

      if (.not. settings%density_fitting) then
         reason = "an unfitted Coulomb matrix (it needs keywords.scf.density_fitting)"
      else if (unrestricted) then
         reason = "an unrestricted reference"
      else if (do_gradient) then
         reason = "a nuclear gradient"
      else if (do_hessian) then
         reason = "a Hessian"
      else if (settings%run_mp2 .and. .not. settings%corr_density_fitting) then
         reason = "conventional MP2 (use 'ri-mp2' or 'dlpno-mp2')"
      else if (settings%natural_orbitals .or. trim(settings%properties_density) == "relaxed") then
         ! The relaxed density's response equations rebuild the exchange.
         reason = "natural orbitals or a relaxed density"
      else if (settings%pcm%enabled .and. trim(settings%pcm%correlation) == "ptd") then
         ! The same relaxed density, handed to the continuum.
         reason = "keywords.pcm.correlation 'ptd', which needs a relaxed density"
      else if (settings%run_cc) then
         reason = "coupled cluster"
      else if (settings%excited%n_states > 0) then
         reason = "excited states"
      else if (settings%stability) then
         reason = "the stability analysis"
      else if (settings%gdm) then
         reason = "geometric direct minimisation"
      else if (settings%second_order) then
         reason = "the second-order SCF"
      else if (allocated(settings%fukui_population)) then
         reason = "Fukui functions, whose ions run their own SCF"
      else if (bonding_analysis_kind(settings%bonding_analysis) == BONDING_GMS_QUAO &
               .and. (settings%bonding_energy .or. settings%bonding_no_sharing &
                      .or. settings%bonding_adaptation_split)) then
         ! `no_sharing` alone runs the same tables.
         reason = "the energy resolution of the bonding analysis "// &
                  "(properties.bonding_analysis.energy_decomposition, no_sharing "// &
                  "and adaptation_split), which rebuilds exchange from exact integrals"
      else
         reason = ""
      end if
   end function cosx_decline_reason

   function hessian_decline_reason(settings, unrestricted, kohn_sham, xc, n_caps, &
                                   has_ecp) result(reason)
      !! Why `run_czt_hf` left a requested Hessian uncomputed, in a few words
      !!
      !! Mirrors the two gates in `run_czt_hf` -- the reference's and the MP2
      !! one -- and names the first condition that fails. A change to either
      !! gate wants the same change here, or the message names the wrong thing.
      type(cuest_scf_settings_t), intent(in) :: settings
      logical, intent(in) :: unrestricted
      logical, intent(in) :: kohn_sham
      type(xc_context_t), intent(in) :: xc
      integer, intent(in) :: n_caps
      logical, intent(in) :: has_ecp   !! The molecule carries an effective core potential
      character(len=:), allocatable :: reason

      logical :: double_hybrid

      double_hybrid = kohn_sham .and. xc%pt2_fraction /= 0.0_dp
      if (unrestricted) then
         reason = "unrestricted reference"
      else if (has_ecp) then
         reason = "effective core potential, whose second derivatives are not implemented"
      else if (settings%run_cc) then
         reason = "coupled cluster"
      else if (settings%density_fitting .and. kohn_sham .and. xc%range_separated) then
         reason = "range-separated functional over a density-fitted reference"
      else if (settings%density_fitting .and. settings%run_mp2 &
               .and. .not. settings%corr_density_fitting) then
         reason = "conventional MP2 over a density-fitted reference; ri-mp2 has one"
      else if (settings%pcm%enabled) then
         reason = "continuum solvation"
      else if (n_caps > 0) then
         reason = "hydrogen caps on the fragment"
      else if (settings%run_mp2 .and. &
               (settings%scs_ss /= 1.0_dp .or. settings%scs_os /= 1.0_dp)) then
         reason = "spin-scaled MP2"
      else if (double_hybrid .and. xc%any_mgga) then
         reason = "meta-GGA double hybrid"
      else if (double_hybrid .and. xc%range_separated) then
         reason = "range-separated double hybrid"
      else if (double_hybrid .and. (xc%nlc_b /= 0.0_dp .or. xc%nlc_c /= 0.0_dp)) then
         reason = "VV10 in a double hybrid"
      else if (double_hybrid .and. settings%freeze_core) then
         reason = "frozen core in a double hybrid"
      else
         reason = "not on the analytic list"
      end if
   end function hessian_decline_reason

   function excited_decline_reason(settings, unrestricted, kohn_sham, xc, n_caps) result(reason)
      !! Why this run cannot have the excited states it asked for, in a few words
      !!
      !! An empty result means nothing declines and the request is merely
      !! unimplemented, which the caller reports separately -- the two are
      !! different messages because they have different futures.
      !!
      !! Each entry is a refusal rather than an approximation, for the reason
      !! recorded in the TDDFT plan: every one of these would produce a
      !! converged spectrum built from an operator that is missing a term, and
      !! nothing in an excitation energy says which terms went into it.
      !! Ordered so the first condition named is the one a user would fix
      !! first.
      type(cuest_scf_settings_t), intent(in) :: settings
      logical, intent(in) :: unrestricted
      logical, intent(in) :: kohn_sham
      type(xc_context_t), intent(in) :: xc
      integer, intent(in) :: n_caps
      character(len=:), allocatable :: reason

      reason = ""
      if (settings%run_mp2 .or. settings%run_cc) then
         reason = "the reference is followed by a correlated method, whose excited "// &
                  "states would be an EOM treatment rather than a linear response of "// &
                  "the SCF"
      else if (settings%density_fitting) then
         reason = "the reference is density-fitted, and the fitted Fock build assumes "// &
                  "an idempotent density that a transition density is not"
      else if (settings%pcm%enabled) then
         reason = "continuum solvation, whose response to a transition density is a "// &
                  "separate term that does not exist here"
      else if (n_caps > 0) then
         reason = "hydrogen caps on the fragment, whose response has nowhere to be "// &
                  "redistributed to"
      else if (trim(settings%excited%spin_orbit) /= "none" .and. unrestricted) then
         reason = "keywords.excited_states.spin_orbit over an open-shell reference: the "// &
                  "state interaction is written for the singlets and triplets of a "// &
                  "closed shell"
      else if (trim(settings%excited%spin_orbit) /= "none" .and. &
               trim(settings%excited%method) /= "tda") then
         reason = "keywords.excited_states.spin_orbit with method '"// &
                  trim(settings%excited%method)//"': the coupled states are built from "// &
                  "TDA amplitudes, and an RPA root's de-excitation part would be dropped. "// &
                  "Use method 'tda'"
      else if (trim(settings%excited%spin_orbit) /= "none" .and. &
               trim(settings%excited%spin) /= "both") then
         reason = "keywords.excited_states.spin_orbit with spin '"// &
                  trim(settings%excited%spin)//"': spin-orbit coupling acts between "// &
                  "singlets and triplets, so both have to be solved for. Set spin to 'both'"
      else if (trim(settings%excited%method) == "sf-tda" .and. settings%excited%spin_set) then
         reason = "keywords.excited_states.spin = '"//trim(settings%excited%spin)// &
                  "' with method 'sf-tda', whose roots are not chosen by spin: each "// &
                  "comes back with its <S^2>. Remove the key"
      else if (trim(settings%excited%method) == "sf-tda") then
         ! Collinear spin-flip has no exchange-correlation kernel, so the
         ! refusals below, which are all about a kernel, do not apply to it.
         reason = ""
      else if (kohn_sham .and. xc%any_mgga) then
         reason = "a meta-GGA functional, whose kernel exists but has no validated "// &
                  "reference to check it against"
      else if (kohn_sham .and. (xc%nlc_b /= 0.0_dp .or. xc%nlc_c /= 0.0_dp)) then
         reason = "a VV10 non-local correlation term, which the reference codes "// &
                  "exclude from the kernel by default"
      else if (unrestricted .and. settings%excited%spin_set) then
         ! `spin_set` and not the value: `singlet` is the field's default, so
         ! comparing the value cannot tell a deck that asked for a restricted
         ! manifold by name from one that asked for nothing. An unrestricted
         ! reference is not a spin eigenfunction and neither are its roots, so
         ! answering any of the three words with the one spectrum it has would
         ! be labelling a mixture. A deck that named none of them is answered
         ! with that spectrum, labelled `unrestricted`.
         reason = "keywords.excited_states.spin = '"//trim(settings%excited%spin)// &
                  "' over an unrestricted reference, whose roots are not spin "// &
                  "eigenstates and so are neither singlets nor triplets. Remove "// &
                  "the key to get the unrestricted spectrum"
      else if (kohn_sham .and. xc%pt2_fraction /= 0.0_dp) then
         ! `run_mp2` above does not stand in for a double hybrid. Its PT2
         ! correlation is driven from `xc%pt2_fraction` and never sets that
         ! flag -- the comment above `dh_analytic` further down says so, and
         ! says what the same assumption already cost once: an analytic
         ! `b2plyp` Hessian that was its underlying hybrid's, printed beside
         ! the double hybrid's own "PT2 x X" energy line with nothing to say
         ! the two came from different operators.
         !
         ! The linear-response operator here has no counterpart to the
         ! second-order term at all, so a spectrum would be the hybrid part
         ! alone: right order of magnitude, converged, and wrong.
         reason = "a double-hybrid functional, whose second-order correlation has no "// &
                  "counterpart in the linear-response operator: the spectrum would be "// &
                  "the hybrid part alone, with nothing in the output to say so"
      end if
      ! A range-separated functional is *not* on this list, though
      ! `hessian_decline_reason` names one: the response operator here makes
      ! the attenuated second pass, `rs_k_lr` of the matrix built against
      ! `erf(omega r)/r` beside `exx_fraction` of the full-range one, and the
      ! CAM-B3LYP spectrum it produces is checked against a table in
      ! `test_mqc_czt_tddft`.
   end function excited_decline_reason

   subroutine log_spin_orbit(operator, so)
      !! The couplings in cm^-1 and the spin-orbit levels in eV
      character(len=*), intent(in) :: operator   !! The deck's word for it
      type(spin_orbit_states_t), intent(in) :: so

      character(len=MAX_LINE_LENGTH) :: line
      integer :: m, t, level

      call logger%info("  Spin-orbit coupling ("//operator//"), |<S|H_SO|T>| summed over "// &
                       "M_S, cm^-1; states numbered as above")
      do t = 1, size(so%triplet_states)
         write (line, "(a,i4,a,f14.4)") "    S0 - state", so%triplet_states(t), ":", &
            so%ground_triplet(t)*HARTREE_TO_CM1
         call logger%info(trim(line))
      end do
      do m = 1, size(so%singlet_states)
         do t = 1, size(so%triplet_states)
            write (line, "(a,i4,a,i4,a,f14.4)") "    state", so%singlet_states(m), &
               " - state", so%triplet_states(t), ":", so%singlet_triplet(m, t)*HARTREE_TO_CM1
            call logger%info(trim(line))
         end do
      end do
      if (allocated(so%level_oscillator_strength)) then
         call logger%info("  Spin-orbit levels: energy from the lowest, eV, singlet weight, "// &
                          "oscillator strength")
      else
         call logger%info("  Spin-orbit levels: energy from the lowest, eV, and singlet weight")
      end if
      do level = 1, size(so%level_energies)
         write (line, "(i8,f14.6,f12.6)") level, &
            (so%level_energies(level) - so%level_energies(1))*HARTREE_TO_EV, &
            so%level_singlet_weight(level)
         if (allocated(so%level_oscillator_strength)) then
            write (line, "(a,es14.4)") trim(line), so%level_oscillator_strength(level)
         end if
         call logger%info(trim(line))
      end do
      write (line, "(a,es14.6,a)") "  ground-state spin-orbit shift ", &
         so%level_energies(1)*HARTREE_TO_CM1, " cm^-1"
      call logger%info(trim(line))
      if (.not. allocated(so%phosphorescence_levels)) return
      write (line, "(a,i0,a)") "  Phosphorescence of state ", so%lowest_triplet, &
         ": level, triplet weight, radiative rate s^-1"
      call logger%info(trim(line))
      do m = 1, size(so%phosphorescence_levels)
         write (line, "(i8,f12.6,es14.4)") so%phosphorescence_levels(m), &
            so%phosphorescence_triplet_weight(m), so%phosphorescence_rates(m)
         call logger%info(trim(line))
      end do
      if (so%phosphorescence_lifetime > 0.0_dp) then
         write (line, "(a,es14.4,a)") "  radiative lifetime, sublevels equally populated", &
            so%phosphorescence_lifetime, " s"
         call logger%info(trim(line))
      end if
   end subroutine log_spin_orbit

   subroutine print_spin_flip_report(reference_energy, excitations, spin_square, &
                                     amplitudes, n_vir_b, n_occ_b)
      !! The spin-flip states: energy, `<S^2>` and the leading flip of each
      real(dp), intent(in) :: reference_energy   !! The high-spin reference's, Hartree
      real(dp), intent(in) :: excitations(:)     !! Relative to the reference, Hartree
      real(dp), intent(in) :: spin_square(:)
      real(dp), intent(in) :: amplitudes(:, :)
         !! (n_vir_b*n_occ_a, n_states), virtual fastest
      integer, intent(in) :: n_vir_b   !! Beta virtuals, the fast index of a column
      integer, intent(in) :: n_occ_b
         !! Beta electrons, so a beta virtual can be printed by orbital number

      character(len=128) :: line
      integer :: k, lead, i, a

      call logger%info("  Spin-flip TDA states, relative to the high-spin reference")
      call logger%info("  state       E (Hartree)     rel (eV)    <S^2>   "// &
                       "leading flip (alpha -> beta), weight")
      do k = 1, size(excitations)
         lead = maxloc(abs(amplitudes(:, k)), dim=1)
         i = (lead - 1)/n_vir_b + 1
         a = lead - (i - 1)*n_vir_b
         write (line, "(2x,i5,f18.10,f13.4,f9.4,3x,i4,a,i4,f9.4)") k, &
            reference_energy + excitations(k), excitations(k)*HARTREE_TO_EV, &
            spin_square(k), i, " ->", n_occ_b + a, amplitudes(lead, k)**2
         call logger%info(trim(line))
      end do
   end subroutine print_spin_flip_report

   subroutine print_polarizability_report(alpha)
      !! The static polarizability tensor and its isotropic value, to the log
      real(dp), intent(in) :: alpha(3, 3)
         !! Bohr^3, rows the dipole component and columns the field's

      character(len=1), parameter :: AXIS(3) = ["x", "y", "z"]
      character(len=96) :: line
      integer :: k

      call logger%info("  Static polarizability (Bohr^3)")
      do k = 1, 3
         write (line, "(6x,a1,3f16.8)") AXIS(k), alpha(k, :)
         call logger%info(trim(line))
      end do
      write (line, "(6x,a,f16.8)") "isotropic", (alpha(1, 1) + alpha(2, 2) + alpha(3, 3))/3.0_dp
      call logger%info(trim(line))
   end subroutine print_polarizability_report

   subroutine frontier_summary(scf)
      !! HOMO, LUMO and the gap in eV, one row per spin the SCF carried
      type(rhf_result_t), intent(in) :: scf

      if (.not. allocated(scf%orbital_energies)) return
      if (allocated(scf%orbital_energies_beta)) then
         call frontier_row("alpha ", scf%orbital_energies, scf%n_occupied)
         call frontier_row("beta  ", scf%orbital_energies_beta, scf%n_occupied_beta)
      else
         call frontier_row("", scf%orbital_energies, scf%n_occupied)
      end if
   end subroutine frontier_summary

   subroutine frontier_row(label, energies, n_occ)
      !! One `HOMO, LUMO, gap` line at verbose level, skipped when either
      !! orbital is missing
      character(len=*), intent(in) :: label
      real(dp), intent(in) :: energies(:)
      integer, intent(in) :: n_occ

      character(len=MAX_LINE_LENGTH) :: line
      real(dp) :: homo, lumo

      if (n_occ < 1 .or. n_occ >= size(energies)) return
      homo = energies(n_occ)*HARTREE_TO_EV
      lumo = energies(n_occ + 1)*HARTREE_TO_EV
      write (line, "(a,f12.6,a,f12.6,a,f12.6,a)") "  "//label//"HOMO ", homo, &
         " eV   LUMO ", lumo, " eV   gap ", lumo - homo, " eV"
      call logger%verbose(trim(line))
   end subroutine frontier_row

   subroutine resolve_active_space(settings, fragment, n_ao, space, error)
      !! Turn the deck's active space into the four integers the CI needs
      !!
      !! Everything refusable about a CASSCF request is refusable here, before
      !! a single integral is computed.
      !!
      !! **The spin split comes from the molecular multiplicity, not from a
      !! keyword.** Every inactive orbital is doubly occupied and contributes
      !! nothing to Ms, so the whole of the molecule's excess alpha population
      !! sits in the active space: `n_alpha - n_beta = multiplicity - 1`
      !! exactly.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      integer, intent(in) :: n_ao
      integer, intent(out) :: space(4)
         !! n_inactive, n_active, n_alpha, n_beta -- in that order
      type(error_t), intent(inout) :: error

      integer :: n_active_electrons, n_active, n_inactive, n_alpha, n_beta
      integer :: unpaired, closed_shell_electrons

      space = 0
      n_active_electrons = settings%mcscf%n_active_electrons
      n_active = settings%mcscf%n_active_orbitals

      ! There is no sensible default to fall back on: "all the valence
      ! orbitals" is a different number for every molecule.
      if (n_active_electrons <= 0 .or. n_active <= 0) then
         call error%set(ERROR_VALIDATION, "a multiconfigurational method needs an "// &
                        "active space, and this deck has none. Set "// &
                        "keywords.mcscf.n_active_electrons and "// &
                        "keywords.mcscf.n_active_orbitals -- for example 6 and 6 for "// &
                        "the three bonding and three antibonding orbitals of a triple "// &
                        "bond. There is no default: the right active space is a "// &
                        "property of the chemistry, not of the molecule.")
         return
      end if

      unpaired = fragment%multiplicity - 1
      if (mod(n_active_electrons - unpaired, 2) /= 0) then
         call error%set(ERROR_VALIDATION, "an active space of "// &
                        int_to_text(n_active_electrons)//" electrons cannot have "// &
                        "multiplicity "//int_to_text(fragment%multiplicity)//": the two "// &
                        "differ in parity, so there is no way to split the electrons "// &
                        "into alpha and beta counts. Change either the electron count "// &
                        "or the multiplicity by one.")
         return
      end if
      n_alpha = (n_active_electrons + unpaired)/2
      n_beta = (n_active_electrons - unpaired)/2

      if (n_beta < 0 .or. n_alpha > n_active) then
         call error%set(ERROR_VALIDATION, "an active space of "//int_to_text(n_active)// &
                        " orbitals cannot hold "//int_to_text(n_alpha)//" alpha and "// &
                        int_to_text(n_beta)//" beta electrons at multiplicity "// &
                        int_to_text(fragment%multiplicity)//". Widen the active space or "// &
                        "put fewer electrons in it.")
         return
      end if

      ! Every electron the active space does not hold is in a doubly occupied
      ! orbital, so the inactive count follows from the electron count. It is
      ! settable because a deck may want to freeze more orbitals than the
      ! arithmetic gives, and then the electrons still have to add up.
      closed_shell_electrons = fragment%nelec - n_active_electrons
      if (settings%mcscf%n_inactive_orbitals < 0) then
         if (closed_shell_electrons < 0 .or. mod(closed_shell_electrons, 2) /= 0) then
            call error%set(ERROR_VALIDATION, "cannot derive the inactive orbitals: "// &
                           int_to_text(fragment%nelec)//" electrons less an active space "// &
                           "of "//int_to_text(n_active_electrons)//" leaves "// &
                           int_to_text(closed_shell_electrons)//", which is not a "// &
                           "non-negative even number of doubly occupied electrons. "// &
                           "Set keywords.mcscf.n_inactive_orbitals if the partition is "// &
                           "meant to be something other than the obvious one.")
            return
         end if
         n_inactive = closed_shell_electrons/2
      else
         n_inactive = settings%mcscf%n_inactive_orbitals
         if (2*n_inactive + n_active_electrons /= fragment%nelec) then
            call error%set(ERROR_VALIDATION, "the orbital partition does not account "// &
                           "for every electron: "//int_to_text(n_inactive)//" inactive "// &
                           "orbitals hold "//int_to_text(2*n_inactive)//" electrons and "// &
                           "the active space "//int_to_text(n_active_electrons)//", which "// &
                           "is "//int_to_text(2*n_inactive + n_active_electrons)//" against "// &
                           "the molecule's "//int_to_text(fragment%nelec)//".")
            return
         end if
      end if

      ! The virtual space may be empty -- a CAS in a minimal basis legitimately
      ! uses every orbital -- but it may not be negative.
      if (n_inactive + n_active > n_ao) then
         call error%set(ERROR_VALIDATION, int_to_text(n_inactive)//" inactive plus "// &
                        int_to_text(n_active)//" active orbitals is more than the "// &
                        int_to_text(n_ao)//" the basis '"//trim(settings%basis_set)// &
                        "' provides. Use a larger basis or a smaller active space.")
         return
      end if

      space = [n_inactive, n_active, n_alpha, n_beta]
   end subroutine resolve_active_space

   subroutine run_czt_mcscf(settings, fragment, result, want_gradient)
      !! CASSCF, or CASCI on the reference orbitals, for one fragment
      !!
      !! A restricted SCF supplies the orbitals the active space is carved out
      !! of. CASSCF then moves them and CASCI does not, which is the only
      !! difference between the two -- same wavefunction, same active space,
      !! same CI solver. The multiplicity enters through the CI's alpha and
      !! beta string counts.
      !!
      !! **The reference has one set of orbitals.** The active-space integrals
      !! are built from one set with an inactive count, so an unrestricted
      !! reference has nowhere to go. It is the closed shell for an even
      !! electron count, whatever the multiplicity, and restricted open-shell
      !! Hartree-Fock where there is no closed shell, where the deck asks for
      !! it (`model.restricted_open`), or where the singly occupied orbitals
      !! have to be known to count the valence shell (`mcscf.full_valence`).
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      type(calculation_result_t), intent(inout) :: result
      logical, intent(in), optional :: want_gradient
         !! The nuclear gradient of the optimised wave function. Only a CASSCF
         !! has one here: a CASCI leaves its orbitals where the SCF put them, so
         !! it is not stationary with respect to them and the terms this omits
         !! are not zero.

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(casscf_result_t) :: casscf
      character(len=:), allocatable :: shortfall
      type(casci_result_t) :: casci
      type(nevpt2_result_t) :: nevpt2
      type(cas_reference_t) :: nevpt2_reference
      type(valence_wavefunction_t) :: converged
         !! Offered to the bonding analysis, which takes it up only if it is
         !! over the full valence space. Filled unconditionally.
      type(error_t) :: error
      type(error_t) :: analysis_error
      real(dp), allocatable :: ieda_atom(:), ieda_free(:)
      real(dp), allocatable :: ieda_pair(:, :), ieda_classical(:, :)
      real(dp) :: ieda_formation
      real(dp) :: orbital_tol
         !! The orbital gradient the CASSCF is converged to
      type(avas_result_t) :: avas
      logical :: use_avas, use_valence
      logical :: open_reference   !! Restricted open-shell orbitals to start from
      character(len=:), allocatable :: unsupported
      real(dp), allocatable :: overlap(:, :)
      real(dp), allocatable :: natural(:, :), occupations(:), reference(:, :)
      real(dp), allocatable :: hartree_fock(:, :)
      character(len=MAX_ELEMENT_SYMBOL_LEN), allocatable :: symbols(:)
      character(len=MAX_LINE_LENGTH) :: line
      integer :: iatom, diis_size, accel_kind
      logical :: accel_ok
      type(scf_convergence_t) :: scf_conv
      logical :: conv_ok
      integer :: space(4)
      integer :: n_frozen   !! Core orbitals the optimisation leaves alone
      integer, allocatable :: ormas_first(:), ormas_min(:), ormas_max(:)
         !! The partition of a restricted space, from the deck's lists or made
         !! from the lone pairs. Unallocated for a complete one.
      type(partition_windows_t) :: windows   !! From `lone_pair_partition`
      logical :: is_gradient_request
      integer, allocatable :: guess_kind
      real(dp), allocatable :: guess_total(:, :), guess_a(:, :), guess_b(:, :)
         !! Where the reference SCF starts, all as `named_guess` leaves them.
         !! Unallocated is an absent argument, and the SCF's own `gwh`.
      type(atomic_partition_t), allocatable :: atomic_pairs
         !! The lone pairs held to their atoms. Unallocated leaves them to the
         !! energy, and is then an absent optional argument.

      if (allocated(settings%mcscf%ormas_subspaces)) then
         ormas_first = settings%mcscf%ormas_subspaces
         ormas_min = settings%mcscf%ormas_min_electrons
         ormas_max = settings%mcscf%ormas_max_electrons
      end if
      if (settings%mcscf%ormas_lone_pair_holes >= 0 .and. &
          .not. settings%mcscf%full_valence) then
         call result%error%set(ERROR_VALIDATION, "keywords.mcscf.ormas."// &
                               "lone_pair_holes cuts the full valence space in two, "// &
                               "and needs keywords.mcscf.full_valence to be true.")
         result%has_error = .true.
         return
      end if
      ! The partition localizes the reference's occupied orbitals among
      ! themselves, which changes nothing only where every one holds a pair.
      if (settings%mcscf%ormas_lone_pair_holes >= 0 .and. fragment%multiplicity /= 1) then
         call result%error%set(ERROR_VALIDATION, "keywords.mcscf.ormas."// &
                               "lone_pair_holes with molecular_multiplicity "// &
                               int_to_text(fragment%multiplicity)//": the lone pairs "// &
                               "are told from the bonds in a closed-shell reference, "// &
                               "and an open shell is not implemented. Give the "// &
                               "partition with keywords.mcscf.ormas.subspaces.")
         result%has_error = .true.
         return
      end if

      if (settings%pcm%enabled) then
         call result%error%set(ERROR_VALIDATION, "continuum solvation (keywords.pcm) is "// &
                               "not implemented for multiconfigurational methods on the "// &
                               "CPU backend. Refused rather than run in the gas phase.")
         result%has_error = .true.
         return
      end if

      ! Refused rather than skipped after the fact, and before the CASSCF rather
      ! than after it. The 1-RDM this path produces is in the MO basis over
      ! orbitals with fractional occupation, so the AO density both partition
      ! schemes want would have to be assembled first.
      if (allocated(settings%charges_scheme)) then
         call result%error%set(ERROR_VALIDATION, "atomic charges (properties.charges) "// &
                               "are not implemented for a multiconfigurational wave "// &
                               "function: the partition needs an AO density this path "// &
                               "does not form. Ask for them on the reference method "// &
                               "instead, or drop properties.charges.")
         result%has_error = .true.
         return
      end if

      ! Refused for the same reason and at the same point as the charges: a
      ! Mayer order is a function of an AO density matrix, and this path has
      ! only a 1-RDM over fractionally occupied orbitals.
      if (allocated(settings%bond_order_scheme)) then
         call result%error%set(ERROR_VALIDATION, "bond orders (properties.bond_orders) "// &
                               "are not implemented for a multiconfigurational wave "// &
                               "function: Mayer's definition needs an AO density this "// &
                               "path does not form. Ask for them on the reference "// &
                               "method instead, or drop properties.bond_orders.")
         result%has_error = .true.
         return
      end if

      ! `properties.density: "relaxed"` names a correlated method's relaxed
      ! density, which closed-shell RI-MP2 alone builds. Accepted here it was
      ! read by nothing: the analyses ran on the wave function's own density
      ! under a deck that had asked for another.
      if (trim(settings%properties_density) == "relaxed") then
         call result%error%set(ERROR_VALIDATION, "properties.density 'relaxed' with a "// &
                               "multiconfigurational method: the relaxed density is "// &
                               "built for closed-shell 'ri-mp2' only. A CASSCF or CASCI "// &
                               "wave function is analysed through its own one-particle "// &
                               "density, which needs no keyword; remove "// &
                               "properties.density.")
         result%has_error = .true.
         return
      end if

      ! Refused by name, before anything else here is attempted: state
      ! averaging (`n_states > 1`) has no transition-density machinery for an
      ! occupation-restricted space, and running an ordinary CASSCF while
      ! silently ignoring `n_states` would report a single-state answer under
      ! a deck that asked for several.
      if (settings%mcscf%n_states > 1 .and. asks_for_ormas(settings)) then
         call result%error%set(ERROR_VALIDATION, "state-averaged CASSCF "// &
                               "(keywords.mcscf.n_states > 1) is not implemented "// &
                               "together with an occupation-restricted active space "// &
                               "(keywords.mcscf.ormas): there is no transition-density "// &
                               "machinery for a restricted space yet. Drop one or the "// &
                               "other.")
         result%has_error = .true.
         return
      end if

      ! A state average is a property of the orbitals -- what they are
      ! optimised against -- so it means nothing for a CASCI, which never
      ! moves them. Refused rather than silently taking the reference
      ! orbitals' single-state answer.
      if (settings%mcscf%n_states > 1 .and. .not. settings%mcscf%optimize_orbitals) then
         call result%error%set(ERROR_VALIDATION, "keywords.mcscf.n_states > 1 asks for "// &
                               "a state average, which only means something for the "// &
                               "orbitals a CASSCF optimises. A CASCI leaves the "// &
                               "reference orbitals alone, so there is nothing to "// &
                               "average over. Ask for 'casscf' instead, or drop "// &
                               "n_states.")
         result%has_error = .true.
         return
      end if

      ! `keywords.mcscf.gradient_roots` only means something for a
      ! state-averaged CASSCF gradient -- refused by name wherever it would
      ! otherwise be parsed and silently ignored, rather than only documented.
      if (allocated(settings%mcscf%gradient_roots)) then
         if (settings%mcscf%n_states <= 1) then
            call result%error%set(ERROR_VALIDATION, "keywords.mcscf.gradient_roots "// &
                                  "selects among several state-averaged roots, and "// &
                                  "keywords.mcscf.n_states is 1: there is only one root "// &
                                  "to select. Drop gradient_roots, or raise n_states.")
            result%has_error = .true.
            return
         end if
         is_gradient_request = .false.
         if (present(want_gradient)) is_gradient_request = want_gradient
         if (.not. is_gradient_request) then
            call result%error%set(ERROR_VALIDATION, "keywords.mcscf.gradient_roots only "// &
                                  "matters for a state-averaged CASSCF gradient, and this "// &
                                  "is not a Gradient driver: it would be parsed and then "// &
                                  "silently ignored. Drop gradient_roots, or set driver "// &
                                  "to 'Gradient'.")
            result%has_error = .true.
            return
         end if
      end if

      ! `keywords.mcscf.nac_pairs`, same refusals as `gradient_roots` above.
      if (allocated(settings%mcscf%nac_pairs)) then
         if (settings%mcscf%n_states <= 1) then
            call result%error%set(ERROR_VALIDATION, "keywords.mcscf.nac_pairs selects "// &
                                  "pairs among several state-averaged roots, and "// &
                                  "keywords.mcscf.n_states is 1: there is only one root, "// &
                                  "so no pair exists. Drop nac_pairs, or raise n_states.")
            result%has_error = .true.
            return
         end if
         is_gradient_request = .false.
         if (present(want_gradient)) is_gradient_request = want_gradient
         if (.not. is_gradient_request) then
            call result%error%set(ERROR_VALIDATION, "keywords.mcscf.nac_pairs only "// &
                                  "matters for a state-averaged CASSCF nonadiabatic "// &
                                  "coupling, and this is not a Gradient driver: it would "// &
                                  "be parsed and then silently ignored. Drop nac_pairs, "// &
                                  "or set driver to 'Gradient'.")
            result%has_error = .true.
            return
         end if
      end if

      ! NEVPT2 is refused where its pieces do not exist, before the reference
      ! is spent on: a state average needs the quasi-degenerate variant, an
      ! occupation-restricted space has no three-particle density here, and
      ! there is no NEVPT2 gradient.
      if (settings%mcscf%use_pt2) then
         is_gradient_request = .false.
         if (present(want_gradient)) is_gradient_request = want_gradient
         if (settings%mcscf%n_states > 1) then
            call result%error%set(ERROR_VALIDATION, "keywords.mcscf.pt2 'nevpt2' is "// &
                                  "single-state: NEVPT2 on a state-averaged CASSCF "// &
                                  "(keywords.mcscf.n_states > 1) needs the "// &
                                  "quasi-degenerate variant, which is not implemented.")
         else if (asks_for_ormas(settings)) then
            call result%error%set(ERROR_VALIDATION, "keywords.mcscf.pt2 'nevpt2' needs a "// &
                                  "complete active space; it is not implemented over an "// &
                                  "occupation-restricted one (keywords.mcscf.ormas).")
         else if (is_gradient_request) then
            call result%error%set(ERROR_VALIDATION, "keywords.mcscf.pt2 'nevpt2' has an "// &
                                  "energy and no gradient. Use driver 'Energy', or drop "// &
                                  "pt2 for a CASSCF gradient.")
         end if
         if (result%error%has_error()) then
            result%has_error = .true.
            return
         end if
      end if

      ! A state-averaged CASSCF gradient needs equal weights: an
      ! unequal-weight rotation between averaged states is not redundant and
      ! needs a curvature term the Z-vector projection does not carry, as in
      ! PySCF's own SA-CASSCF gradient code. `czt_sa_casscf_gradients` refuses
      ! this too, but only after the orbital optimisation has already run --
      ! checked here first so a doomed request costs nothing.
      if (present(want_gradient)) then
         if (want_gradient .and. settings%mcscf%n_states > 1) then
            if (allocated(settings%mcscf%state_weights)) then
               if (maxval(settings%mcscf%state_weights) - &
                   minval(settings%mcscf%state_weights) > UNEQUAL_WEIGHT_TOL) then
                  call result%error%set(ERROR_VALIDATION, "a state-averaged CASSCF "// &
                                        "gradient needs equal weights: an unequal-weight "// &
                                        "rotation between averaged states is not "// &
                                        "redundant, and needs a curvature term this code "// &
                                        "does not carry (PySCF's own SA-CASSCF gradient "// &
                                        "code has the same restriction). Use equal "// &
                                        "weights, or run driver 'Energy'.")
                  result%has_error = .true.
                  return
               end if
            end if
         end if
      end if

      open_reference = mod(fragment%nelec, 2) /= 0 &
                       .or. (fragment%multiplicity /= 1 &
                             .and. (settings%restricted_open .or. settings%mcscf%full_valence &
                                    .or. allocated(settings%mcscf%avas_orbitals)))
      if (mod(fragment%nelec, 2) /= 0) then
         ! The energy of an odd electron count has been held to a reference.
         ! These have not.
         is_gradient_request = .false.
         if (present(want_gradient)) is_gradient_request = want_gradient
         unsupported = ""
         if (is_gradient_request) then
            unsupported = "a nuclear gradient"
         else if (settings%mcscf%use_pt2) then
            unsupported = "keywords.mcscf.pt2 'nevpt2'"
         else if (asks_for_ormas(settings)) then
            unsupported = "an occupation-restricted active space (keywords.mcscf.ormas)"
         end if
         if (len(unsupported) > 0) then
            call result%error%set(ERROR_VALIDATION, "a multiconfigurational calculation "// &
                                  "with an odd number of electrons ("// &
                                  int_to_text(fragment%nelec)//") has an energy, for a "// &
                                  "complete active space given by "// &
                                  "keywords.mcscf.full_valence, by keywords.mcscf.avas "// &
                                  "or by its electron and orbital counts. It is not "// &
                                  "implemented with "// &
                                  unsupported//".")
            result%has_error = .true.
            return
         end if
      end if

      allocate (symbols(fragment%n_atoms))
      do iatom = 1, fragment%n_atoms
         symbols(iatom) = element_number_to_symbol(fragment%element_numbers(iatom))
      end do

      call build_czt_molecule(fragment%element_numbers, symbols, &
                              fragment%coordinates, trim(settings%basis_set), &
                              mol, error, ghost=fragment%ghost_mask(), &
                              force_cartesian=settings%cartesian)
      if (error%has_error()) then
         call result%error%set(ERROR_VALIDATION, error%get_message())
         result%has_error = .true.
         return
      end if

      call check_molden_request(settings, mol, result)
      if (result%has_error) then
         call mol%destroy()
         return
      end if

      ! What the deck alone decides about the bonding analysis, before the
      ! reference is spent on. The wave function here has one set of orbitals
      ! whatever its spin, so an open-shell state is analysed.
      if (bonding_analysis_kind(settings%bonding_analysis) == BONDING_GMS_QUAO) then
         call check_bonding_request(settings, fragment, mol, fragment%nelec, .false., error)
         if (.not. error%has_error() .and. .not. is_expansion_term(fragment)) then
            call check_restricted_analysis(settings, fragment, error)
         end if
         if (error%has_error()) then
            call result%error%set(ERROR_VALIDATION, error%get_message())
            result%has_error = .true.
            call mol%destroy()
            return
         end if
      end if

      ! Before the SCF, so a malformed active space costs nothing to discover.
      ! Skipped when AVAS is choosing: the selection needs converged orbitals to
      ! project, so the counts do not exist yet.
      use_avas = allocated(settings%mcscf%avas_orbitals)
      use_valence = settings%mcscf%full_valence
      if (.not. use_avas .and. .not. use_valence) then
         call resolve_active_space(settings, fragment, mol%nao, space, error)
         if (error%has_error()) then
            call result%error%set(ERROR_VALIDATION, error%get_message())
            result%has_error = .true.
            call mol%destroy()
            return
         end if
      end if

      if (settings%verbose .and. .not. use_avas .and. .not. use_valence) then
         write (line, "(a,i0,a,i0,a,i0,a,i0,a,i0,a)") "  active space: CAS(", &
            settings%mcscf%n_active_electrons, ",", space(2), "), ", space(1), &
            " inactive, ", space(3), " alpha and ", space(4), " beta active electrons"
         call logger%info(trim(line))
      end if

      diis_size = settings%diis_size
      if (.not. settings%use_diis) diis_size = 0

      ! The reference SCF is an SCF, so it answers to `keywords.scf` like any
      ! other. Parsing here rather than trusting the caller is what makes a
      ! misspelling a refusal instead of a silent fall back to DIIS.
      call parse_accelerator_name(settings%accelerator, accel_kind, accel_ok)
      ! The convergence rule, assembled once per run rather than at each SCF
      ! call. A metric the deck misspells is refused here and named, rather than
      ! silently falling back to the default.
      !
      ! TODO(mqc): this refusal and the accelerator one below return without
      ! `mol%destroy()`, where every other error path in this routine destroys
      ! it. The matching pair in `run_czt_hf` leaks `xc` as well.
      call parse_convergence_metric(settings%convergence_metric, scf_conv%metric, conv_ok)
      if (.not. conv_ok) then
         call result%error%set(ERROR_VALIDATION, "keywords.scf.convergence_metric '"// &
                               trim(settings%convergence_metric)//"' is not one of "// &
                               "standard, energy, commutator, density")
         result%has_error = .true.
         return
      end if
      scf_conv%tolerance = settings%energy_tol
      scf_conv%gradient_tolerance = settings%grad_tol
      ! The energy metric is the weakest of the three and unsafe with an
      ! accelerator that interpolates: dE can sit at 1e-13 while the commutator
      ! is still at 1e-2. Warned once rather than refused -- the user named the
      ! metric and gets it.
      if (scf_conv%metric == CONV_METRIC_ENERGY .and. accel_kind /= ACCEL_DIIS) then
         call logger%warning("  convergence_metric is 'energy' and the accelerator "// &
                             "interpolates. An interpolating scheme can stall with a "// &
                             "small dE and a large commutator, and an energy-only test "// &
                             "stops there. Prefer 'commutator', or 'standard'.")
      end if
      if (.not. accel_ok) then
         call result%error%set(ERROR_VALIDATION, "keywords.scf.accelerator '"// &
                               trim(settings%accelerator)//"' is not one of diis, "// &
                               "adiis or ediis. 'soscf' is not available here: the "// &
                               "reference SCF under an MCSCF is reconverged by the "// &
                               "orbital optimiser, which takes its own second-order "// &
                               "step.")
         result%has_error = .true.
         return
      end if
      if (accel_kind /= ACCEL_DIIS) then
         call logger%info("    SCF accelerator: "//trim(accelerator_name(accel_kind))// &
                          " while the error is large, then DIIS")
      end if

      call named_guess(settings, mol, guess_kind, guess_total, guess_a, guess_b, error)
      if (error%has_error()) then
         call result%error%set(ERROR_VALIDATION, error%get_message())
         result%has_error = .true.
         call mol%destroy()
         return
      end if
      ! Stored integrals when they fit, as the Hartree-Fock path chooses them.
      if (open_reference) then
         call run_czt_uhf(mol, fragment%nelec, fragment%multiplicity, settings%max_iter, &
                          settings%energy_tol, settings%density_tol, settings%verbose, &
                          scf, error, diis_vectors=diis_size, accelerator=accel_kind, &
                          level_shift=settings%level_shift, &
                          linear_dependence=settings%linear_dependence, &
                          incremental_fock=settings%incremental_fock, &
                          grad_tol=settings%grad_tol, convergence=scf_conv, &
                          in_core=eri_fits_in_core(mol%nao), restricted_open=.true., &
                          guess=guess_kind, guess_density_alpha=guess_a, &
                          guess_density_beta=guess_b)
      else
         call run_czt_rhf(mol, fragment%nelec, settings%max_iter, settings%energy_tol, &
                          settings%density_tol, settings%verbose, scf, error, &
                          diis_vectors=diis_size, accelerator=accel_kind, &
                          level_shift=settings%level_shift, &
                          linear_dependence=settings%linear_dependence, &
                          incremental_fock=settings%incremental_fock, &
                          grad_tol=settings%grad_tol, convergence=scf_conv, &
                          in_core=eri_fits_in_core(mol%nao), guess=guess_kind, &
                          guess_density=guess_total)
      end if
      if (error%has_error()) then
         call result%error%set(ERROR_VALIDATION, error%get_message())
         result%has_error = .true.
         call mol%destroy()
         return
      end if
      ! The reference is a starting point for CASSCF and the answer itself for
      ! CASCI, so a reference that did not converge is refused in both cases --
      ! `allow_crap_scf` is about reporting an unconverged SCF as a result, and
      ! nothing downstream of this one would say it had happened.
      if (.not. scf%converged) then
         call result%error%set(ERROR_VALIDATION, "the reference SCF did not converge in "// &
                               int_to_text(settings%max_iter)//" iterations, so there are no "// &
                               "orbitals to build an active space from")
         result%has_error = .true.
         call mol%destroy()
         return
      end if

      ! ---- AVAS, if the deck named orbitals rather than counts ---------------
      !
      ! Here rather than before the SCF because the projection needs converged
      ! orbitals: it asks which *molecular* orbitals carry the atomic character
      ! requested, and there are none to ask about until the SCF has run.
      if (open_reference) then
         call mol%overlap(overlap)
         call restricted_open_orbitals(scf, overlap, reference, error)
         if (error%has_error()) then
            call result%error%set(ERROR_VALIDATION, error%get_message())
            result%has_error = .true.
            call mol%destroy()
            return
         end if
      else
         allocate (reference(size(scf%orbitals, 1), size(scf%orbitals, 2)))
         reference = scf%orbitals
         ! The optimiser of a space with open windows ends in one of several
         ! minima by where it starts, so the start may not be rounding's choice.
         if (asks_for_ormas(settings)) then
            associate (n => scf%n_occupied, e => scf%orbital_energies)
               call settle_vectors(reference(:, :n), e(:n), SAME_ORBITAL_ENERGY)
               call settle_vectors(reference(:, n + 1:), e(n + 1:), SAME_ORBITAL_ENERGY)
            end associate
         end if
      end if
      hartree_fock = reference
      if (use_valence) then
         ! The whole valence shell, sized by counting the free-atom minimal
         ! basis. Here rather than earlier for the same reason as AVAS: the
         ! valence-virtual orbitals are combinations of converged virtuals, and
         ! there are none to combine until the SCF has run.
         call valence_select(mol, fragment%element_numbers, symbols, &
                             fragment%coordinates, reference, fragment%nelec, &
                             avas, error, verbose=settings%verbose, &
                             multiplicity=fragment%multiplicity)
         if (error%has_error()) then
            call result%error%set(ERROR_VALIDATION, error%get_message())
            result%has_error = .true.
            call mol%destroy()
            return
         end if
         if (settings%mcscf%ormas_lone_pair_holes >= 0) then
            call lone_pair_partition(mol, fragment%element_numbers, symbols, &
                                     fragment%coordinates, &
                                     settings%mcscf%ormas_lone_pair_holes, avas, &
                                     windows, error, verbose=settings%verbose, &
                                     lone_pairs=settings%mcscf%ormas_lone_pairs)
            if (error%has_error()) then
               call result%error%set(ERROR_VALIDATION, error%get_message())
               result%has_error = .true.
               call mol%destroy()
               return
            end if
            call move_alloc(windows%first_orbital, ormas_first)
            call move_alloc(windows%min_electrons, ormas_min)
            call move_alloc(windows%max_electrons, ormas_max)
         end if
         reference = avas%orbitals
         space = [avas%n_inactive, avas%n_active, &
                  (avas%n_active_electrons + fragment%multiplicity - 1)/2, &
                  (avas%n_active_electrons - fragment%multiplicity + 1)/2]
      end if

      if (use_avas) then
         ! `reference` and not `scf%orbitals`: for an open shell those are one
         ! spin's, and the doubly and singly occupied ones are told apart by
         ! their place in `reference`.
         call avas_select(mol, fragment%element_numbers, symbols, fragment%coordinates, &
                          reference, (fragment%nelec - fragment%multiplicity + 1)/2, &
                          settings%mcscf%avas_orbitals, &
                          avas, error, threshold=settings%mcscf%avas_threshold, &
                          verbose=settings%verbose, n_open=fragment%multiplicity - 1)
         if (error%has_error()) then
            call result%error%set(ERROR_VALIDATION, error%get_message())
            result%has_error = .true.
            call mol%destroy()
            return
         end if
         reference = avas%orbitals
         space = [avas%n_inactive, avas%n_active, &
                  (avas%n_active_electrons + fragment%multiplicity - 1)/2, &
                  (avas%n_active_electrons - fragment%multiplicity + 1)/2]
      end if

      ! Singlet selection (alpha/beta symmetrisation of the CI, see
      ! `mqc_davidson`) is what state averaging relies on here, and it only
      ! makes sense with equal active alpha and beta electrons -- which is
      ! exactly a singlet reference, the inactive core being paired either
      ! way. Any other spin is refused by name rather than silently averaged
      ! over whatever mix of states the unrestricted CI happens to converge
      ! to.
      if (settings%mcscf%n_states > 1 .and. space(3) /= space(4)) then
         call result%error%set(ERROR_VALIDATION, "keywords.mcscf.n_states > 1 needs a "// &
                               "singlet reference (equal active alpha and beta "// &
                               "electrons): the singlet selection this needs is not "// &
                               "implemented for any other spin. This active space has "// &
                               int_to_text(space(3))//" alpha and "//int_to_text(space(4))// &
                               " beta active electrons.")
         result%has_error = .true.
         call mol%destroy()
         return
      end if

      if (allocated(settings%mcscf%initial_orbitals)) then
         call start_from_neighbour(settings, mol, space, reference, error)
         if (error%has_error()) then
            call result%error%set(ERROR_VALIDATION, error%get_message())
            result%has_error = .true.
            call mol%destroy()
            return
         end if
      end if

      ! Known from the reference and the partition alone, so before the CI.
      if (asks_for_ormas(settings) .and. .not. is_expansion_term(fragment)) then
         call check_confined_partition(settings, fragment, mol, symbols, reference, space, &
                                       ormas_first, ormas_min, ormas_max, error)
         if (error%has_error()) then
            call result%error%set(ERROR_VALIDATION, error%get_message())
            result%has_error = .true.
            call mol%destroy()
            return
         end if
      end if

      n_frozen = 0
      if (settings%mcscf%freeze_core) then
         is_gradient_request = .false.
         if (present(want_gradient)) is_gradient_request = want_gradient
         call mcscf_frozen_core(settings, fragment, space(1), is_gradient_request, &
                                n_frozen, error)
         if (error%has_error()) then
            call result%error%set(ERROR_VALIDATION, error%get_message())
            result%has_error = .true.
            call mol%destroy()
            return
         end if
      end if

      if (settings%mcscf%ormas_atomic_partition) then
         allocate (atomic_pairs)
         call hold_lone_pairs(settings, fragment, mol, symbols, space, n_frozen, ormas_first, &
                              atomic_pairs, error)
         if (error%has_error()) then
            call result%error%set(ERROR_VALIDATION, error%get_message())
            result%has_error = .true.
            call mol%destroy()
            return
         end if
      end if

      orbital_tol = orbital_threshold(settings)
      ! `checkpoint` unallocated is an absent argument to the optimisation.
      if (allocated(settings%mcscf%checkpoint)) then
         if (allocated(atomic_pairs)) call atomic_pairs%expect(reference, error)
         call start_from_checkpoint(settings, mol, space, n_frozen, reference, error, &
                                    ormas_first, ormas_min, ormas_max)
         if (error%has_error()) then
            call result%error%set(ERROR_VALIDATION, error%get_message())
            result%has_error = .true.
            call mol%destroy()
            return
         end if
      end if
      if (settings%mcscf%optimize_orbitals .and. asks_for_ormas(settings)) then
         call run_czt_casscf(mol, reference, space(1), space(2), space(3), space(4), &
                             casscf, error, &
                             max_iterations=settings%mcscf%max_macro_iter, &
                             gradient_tol=orbital_tol, &
                             verbose=settings%verbose, &
                             checkpoint=settings%mcscf%checkpoint, &
                             subspaces=ormas_first, min_electrons=ormas_min, &
                             max_electrons=ormas_max, n_frozen=n_frozen, &
                             partition=atomic_pairs, &
                             coupled_steps=settings%mcscf%ormas_coupled_steps)
         if (allocated(atomic_pairs)) call atomic_pairs%destroy()
      else if (settings%mcscf%optimize_orbitals) then
         ! `state_weights` is unallocated for a single state, which makes it
         ! an absent optional argument.
         call run_czt_casscf(mol, reference, space(1), space(2), space(3), space(4), &
                             casscf, error, &
                             max_iterations=settings%mcscf%max_macro_iter, &
                             gradient_tol=orbital_tol, &
                             verbose=settings%verbose, &
                             checkpoint=settings%mcscf%checkpoint, &
                             n_states=settings%mcscf%n_states, &
                             weights=settings%mcscf%state_weights, n_frozen=n_frozen)
      end if
      ! Whichever of the two ran: its error, its convergence and its energy.
      if (settings%mcscf%optimize_orbitals) then
         if (.not. error%has_error() .and. .not. casscf%converged) then
            shortfall = casscf_shortfall(casscf, orbital_tol)
            if (max(casscf%gradient_norm, casscf%hybrids_off) >= orbital_tol) then
               shortfall = shortfall//tightened_note(settings, orbital_tol)
            end if
            call error%set(ERROR_VALIDATION, shortfall)
         end if
         if (error%has_error()) then
            call result%error%set(ERROR_VALIDATION, error%get_message())
            result%has_error = .true.
            call mol%destroy()
            return
         end if
         ! A CASSCF total is a complete energy, not a correction to a reference,
         ! so it goes in the slot `energy_total` adds unconditionally. There is
         ! no separate multiconfigurational component to report beside it: the
         ! "correlation" a CAS recovers is not separable from the reference the
         ! way an MP2 or a coupled-cluster correction is, because the orbitals
         ! underneath it are no longer the Hartree-Fock ones.
         ! Under state averaging this is `E_SA`, the energy the orbitals were
         ! optimised for; every state's own energy goes beside it.
         result%energy%scf = casscf%energy
         if (allocated(casscf%energies)) then
            result%mcscf_state_energies = casscf%energies
            result%mcscf_state_spins = casscf%spins
            result%mcscf_state_weights = settings%mcscf%state_weights
            result%has_mcscf_states = .true.
         end if
         if (settings%mcscf%keep_orbitals) then
            result%mcscf_orbitals = casscf%orbitals
            result%mcscf_orbital_space = space
         end if
         if (settings%verbose) then
            if (asks_for_ormas(settings)) then
               write (line, "(a,f20.12)") "  E(ORMAS-SCF)   ", casscf%energy
            else
               write (line, "(a,f20.12)") "  E(CASSCF)      ", casscf%energy
            end if
            call logger%info(trim(line))
         end if
      else
         ! Not `orbital_convergence`, which is a gradient threshold and means
         ! nothing to a Davidson, and not a keyword either: the CI is the whole
         ! answer on this path, so there is no reason to solve it loosely. The
         ! same threshold the CASSCF macro loop pins its own CASCI at.
         if (asks_for_ormas(settings)) then
            call drop_ormas_plan()   ! One that failed may have left its own.
            call run_czt_ormas_ci(mol, reference, space(1), space(2), space(3), &
                                  space(4), ormas_first, ormas_min, ormas_max, &
                                  casci, error, &
                                  verbose=settings%verbose, tolerance=CI_TOLERANCE)
         else
            call run_czt_casci(mol, reference, space(1), space(2), space(3), space(4), &
                               casci, error, verbose=settings%verbose, &
                               tolerance=CI_TOLERANCE)
         end if
         ! The CI is the answer here, so it has to have converged.
         if (.not. error%has_error() .and. .not. casci%converged) then
            call error%set(ERROR_VALIDATION, "the active-space CI did not converge to a "// &
                           "residual of "//to_real_text(CI_TOLERANCE)//" in "// &
                           int_to_text(casci%iterations)//" iterations, so its energy is "// &
                           "not reported.")
         end if
         if (error%has_error()) then
            call result%error%set(ERROR_VALIDATION, error%get_message())
            result%has_error = .true.
            call mol%destroy()
            return
         end if
         result%energy%scf = casci%energy
         if (settings%verbose) then
            if (asks_for_ormas(settings)) then
               write (line, "(a,f20.12)") "  E(ORMAS-CI)    ", casci%energy
            else
               write (line, "(a,f20.12)") "  E(CASCI)       ", casci%energy
            end if
            call logger%info(trim(line))
         end if
      end if

      ! ---- the perturbative correction ---------------------------------------
      !
      ! On the CASSCF's orbitals, or the reference orbitals a CASCI used. The
      ! correction goes in its own slot beside the CAS energy, which stays in
      ! `scf`, so the output's split reports the CAS energy as the reference.
      if (settings%mcscf%use_pt2) then
         if (settings%mcscf%optimize_orbitals) then
            nevpt2_reference%ci = casscf%ci_vector
            nevpt2_reference%energy = casscf%energy
            call run_czt_nevpt2(mol, casscf%orbitals, space(1), space(2), space(3), &
                                space(4), nevpt2, error, verbose=settings%verbose, &
                                reference=nevpt2_reference)
         else
            nevpt2_reference%ci = casci%ci_vector
            nevpt2_reference%energy = casci%energy
            call run_czt_nevpt2(mol, reference, space(1), space(2), space(3), space(4), &
                                nevpt2, error, verbose=settings%verbose, &
                                reference=nevpt2_reference)
         end if
         call nevpt2_reference%destroy()
         if (error%has_error()) then
            call result%error%set(ERROR_VALIDATION, error%get_message())
            result%has_error = .true.
            call mol%destroy()
            return
         end if
         result%energy%mrpt2 = nevpt2%correlation
         if (settings%verbose) then
            write (line, "(a,f20.12)") "  E(NEVPT2) corr ", nevpt2%correlation
            call logger%info(trim(line))
            write (line, "(a,f20.12)") "  E(NEVPT2)      ", &
               result%energy%scf + nevpt2%correlation
            call logger%info(trim(line))
         end if
      end if

      ! ---- analyses on the correlated wave function --------------------------
      !
      ! The natural orbitals rather than the optimised ones, and the occupations
      ! with them. An MCSCF has no "occupied orbitals" the way a reference
      ! determinant does -- the active ones carry fractional occupation and the
      ! optimised set is not ordered by it -- so the analysis is given the basis
      ! in which the density is diagonal and told what the diagonal is.
      if (bonding_analysis_kind(settings%bonding_analysis) == BONDING_GMS_QUAO) then
         call analysis_error%clear()
         call warn_no_sharing_dropped(settings, fragment)
         converged%n_inactive = space(1)
         converged%n_active = space(2)
         converged%n_alpha = space(3)
         converged%n_beta = space(4)
         if (settings%mcscf%optimize_orbitals) then
            call natural_orbitals(casscf%orbitals, space(1), space(2), casscf%dm1, &
                                  natural, occupations, analysis_error)
            if (allocated(casscf%ci_vector)) converged%ci = casscf%ci_vector
            if (allocated(casscf%ci_flat)) then
               converged%ci_flat = casscf%ci_flat
               converged%ormas = casscf%ormas
            end if
            converged%orbitals = casscf%orbitals(:, space(1) + 1:space(1) + space(2))
            converged%energy = casscf%energy
            converged%atomic_lone_pairs = settings%mcscf%ormas_atomic_partition
         else
            call natural_orbitals(reference, space(1), space(2), casci%dm1, &
                                  natural, occupations, analysis_error)
            ! A restricted space leaves `ci_vector` unallocated and carries
            ! its coefficients in `ci_flat`, addressed by a partition that is
            ! meaningless without it -- so both go over.
            if (allocated(casci%ci_vector)) converged%ci = casci%ci_vector
            if (allocated(casci%ci_flat)) then
               converged%ci_flat = casci%ci_flat
               converged%ormas = casci%ormas
            end if
            converged%orbitals = reference(:, space(1) + 1:space(1) + space(2))
            converged%energy = casci%energy
         end if
         if (.not. analysis_error%has_error()) then
            ! The two-particle density goes over in the orbitals it was computed
            ! in, not the natural ones the rest of the analysis uses -- it
            ! belongs to that basis and is projected out of it. Its energy is
            ! handed over too, since the decomposition's own reference assumes a
            ! single determinant and would be short by the correlation energy.
            if (settings%mcscf%optimize_orbitals) then
               call run_quao_analysis(mol, fragment%element_numbers, symbols, &
                                      fragment%coordinates, natural, fragment%nelec, &
                                      analysis_error, &
                                      threshold=settings%bonding_threshold, &
                                      occupations=occupations, &
                                      active_orbitals=casscf%orbitals(:, space(1) + 1: &
                                                                      space(1) + space(2)), &
                                      active_dm1=casscf%dm1, active_dm2=casscf%dm2, &
                                      reference_energy=casscf%energy, &
                                      energy_decomposition=settings%bonding_energy, &
                                      no_sharing=wants_no_sharing(settings, fragment), &
                                      no_sharing_ci=settings%bonding_no_sharing_ci, &
                                      restrict_localization=settings%bonding_restrict_localization, &
                                      max_sweeps=settings%bonding_max_sweeps, &
                                      minimal_basis=trim(settings%bonding_minimal_basis), &
                                      rows=result%quao_rows, &
                                      cube=settings%bonding_cube, &
                                      cube_stem=cube_file_stem(settings%bonding_cube), &
                                      molden=settings%bonding_molden, &
                                      valence_wavefunction=converged, &
                                      adaptation_split=settings%bonding_adaptation_split, &
                                      free_atom=trim(settings%bonding_free_atom), &
                                      multiplicity=fragment%multiplicity, &
                                      atom_charges=settings%bonding_atom_charges, &
                                      reference_orbitals=hartree_fock, &
                                      formation_table=result%formation_resolution, &
                                      correlating_summary=result%quao_correlating, &
                                      atom_energy=ieda_atom, &
                                      free_atom_energy=ieda_free, &
                                      pair_energy=ieda_pair, &
                                      pair_classical=ieda_classical, &
                                      formation_energy=ieda_formation)
            else
               call run_quao_analysis(mol, fragment%element_numbers, symbols, &
                                      fragment%coordinates, natural, fragment%nelec, &
                                      analysis_error, &
                                      threshold=settings%bonding_threshold, &
                                      occupations=occupations, &
                                      active_orbitals=reference(:, space(1) + 1: &
                                                                space(1) + space(2)), &
                                      active_dm1=casci%dm1, active_dm2=casci%dm2, &
                                      reference_energy=casci%energy, &
                                      energy_decomposition=settings%bonding_energy, &
                                      no_sharing=wants_no_sharing(settings, fragment), &
                                      no_sharing_ci=settings%bonding_no_sharing_ci, &
                                      restrict_localization=settings%bonding_restrict_localization, &
                                      max_sweeps=settings%bonding_max_sweeps, &
                                      minimal_basis=trim(settings%bonding_minimal_basis), &
                                      rows=result%quao_rows, &
                                      cube=settings%bonding_cube, &
                                      cube_stem=cube_file_stem(settings%bonding_cube), &
                                      molden=settings%bonding_molden, &
                                      valence_wavefunction=converged, &
                                      adaptation_split=settings%bonding_adaptation_split, &
                                      free_atom=trim(settings%bonding_free_atom), &
                                      multiplicity=fragment%multiplicity, &
                                      atom_charges=settings%bonding_atom_charges, &
                                      reference_orbitals=hartree_fock, &
                                      formation_table=result%formation_resolution, &
                                      correlating_summary=result%quao_correlating, &
                                      atom_energy=ieda_atom, &
                                      free_atom_energy=ieda_free, &
                                      pair_energy=ieda_pair, &
                                      pair_classical=ieda_classical, &
                                      formation_energy=ieda_formation)
            end if
         end if
         if (analysis_error%has_error()) then
            call logger%warning("  the bonding analysis could not run: "// &
                                analysis_error%get_message())
         end if
         ! Built once the orbitals are labelled, so present even when the
         ! energy decomposition after that failed.
         result%has_quao_rows = allocated(result%quao_rows%atom_bond_index)
         call store_decomposition(result, ieda_atom, ieda_free, ieda_pair, &
                                  ieda_classical, ieda_formation)
      end if

      result%scf_status = SCF_CONVERGED
      result%has_energy = .true.

      if (present(want_gradient)) then
         if (want_gradient) then
            call mcscf_gradient_into(settings, mol, casscf, space, result)
         end if
      end if

      call mol%destroy()
   end subroutine run_czt_mcscf

   subroutine named_guess(settings, mol, kind, total, alpha, beta, error)
      !! The guess a deck names for the SCF before an active space, if it does
      !!
      !! A guess that cannot be built is an error here and not a change to
      !! another.
      ! Before a Hartree-Fock run it is a warning. Which determinant an active
      ! space is made from can decide the state it ends in.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(czt_molecule_t), intent(in) :: mol
      integer, allocatable, intent(out) :: kind
         !! One of `SCF_GUESS_*`; nothing is allocated where the deck names none
      real(dp), allocatable, intent(out) :: total(:, :), alpha(:, :), beta(:, :)
         !! (n_ao, n_ao), the density of a guess that has one, and its spins'
      type(error_t), intent(inout) :: error

      if (error%has_error() .or. .not. settings%guess_set) return
      allocate (kind)
      call parse_guess_name(settings%guess, kind, error)
      if (.not. error%has_error() .and. kind == SCF_GUESS_PROJ) then
         call error%set(ERROR_VALIDATION, "'basis_set_projection' is not implemented for "// &
                        "the SCF before a CASSCF or CASCI. Name core, gwh, sac, sad, sap "// &
                        "or minao.")
      end if
      if (.not. error%has_error() .and. any(kind == [SCF_GUESS_SAC, SCF_GUESS_SAD, &
                                                     SCF_GUESS_MINAO])) then
         call build_atomic_guess(mol, kind, alpha, beta, error, &
                                 linear_dependence=settings%linear_dependence)
         if (.not. error%has_error()) total = alpha + beta
      end if
      if (error%has_error()) then
         call error%set(ERROR_VALIDATION, "the initial guess the deck names, by "// &
                        "keywords.scf.guess or keywords.guess.type: "//error%get_message())
         return
      end if
      call logger%verbose("  initial guess of the reference SCF: "//guess_display_name(kind))
   end subroutine named_guess

   subroutine mcscf_frozen_core(settings, fragment, n_inactive, want_gradient, n_frozen, error)
      !! How many core orbitals `keywords.mcscf.freeze_core` holds
      !!
      !! The reader has refused what is not implemented for a deck; a session
      !! or a step engine comes here without it.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      integer, intent(in) :: n_inactive   !! Doubly occupied below the active space
      logical, intent(in) :: want_gradient
      integer, intent(out) :: n_frozen
      type(error_t), intent(inout) :: error

      n_frozen = 0
      if (want_gradient .or. settings%mcscf%n_states > 1 .or. &
          allocated(settings%mcscf%avas_orbitals) .or. &
          allocated(settings%mcscf%initial_orbitals)) then
         call error%set(ERROR_VALIDATION, "keywords.mcscf.freeze_core is for the energy of "// &
                        "one state, from the reference SCF's orbitals: a gradient, a "// &
                        "state average, an AVAS space and a start from the orbitals of "// &
                        "another geometry are not implemented with it.")
         return
      end if
      n_frozen = settings%mcscf%n_frozen_core
      if (n_frozen < 0) n_frozen = core_orbital_count(fragment%real_element_numbers())
      if (n_frozen > n_inactive) then
         call error%set(ERROR_VALIDATION, "keywords.mcscf.freeze_core would hold "// &
                        int_to_text(n_frozen)//" core orbitals and the active space "// &
                        "leaves "//int_to_text(n_inactive)//" inactive. Freeze fewer "// &
                        "with keywords.mcscf.n_frozen_core.")
      end if
   end subroutine mcscf_frozen_core

   subroutine hold_lone_pairs(settings, fragment, mol, symbols, space, n_frozen, &
                              first_orbital, partition, error)
      !! What the orbital optimisation needs to hold the lone pairs to their
      !! atoms, `keywords.mcscf.ormas.lone_pair_partition: "atomic"`
      !!
      !! The reader has refused what is not implemented for a deck; a session
      !! or a step engine comes here without it.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      type(czt_molecule_t), intent(in) :: mol
      character(len=*), intent(in) :: symbols(:)
      integer, intent(in) :: space(4)
         !! Inactive and active orbitals, active alpha and beta electrons
      integer, intent(in) :: n_frozen
      integer, intent(in), optional :: first_orbital(:)   !! Of each subspace
      type(atomic_partition_t), intent(out) :: partition
      type(error_t), intent(inout) :: error

      character(len=*), parameter :: KEY = "keywords.mcscf.ormas.lone_pair_partition 'atomic' "

      if (error%has_error()) return
      if (settings%mcscf%ormas_lone_pair_holes < 0 .or. .not. present(first_orbital)) then
         call error%set(ERROR_VALIDATION, KEY//"needs keywords.mcscf.ormas.lone_pair_holes, "// &
                        "which is what sets lone pairs apart.")
      else if (.not. settings%mcscf%optimize_orbitals) then
         call error%set(ERROR_VALIDATION, KEY//"is for optimised orbitals, and a CASCI "// &
                        "optimises none.")
      else if (.not. settings%mcscf%freeze_core) then
         call error%set(ERROR_VALIDATION, KEY//"needs keywords.mcscf.freeze_core: true.")
      else if (n_frozen /= space(1)) then
         call error%set(ERROR_VALIDATION, KEY//"needs every inactive orbital frozen, and "// &
                        "keywords.mcscf.freeze_core freezes "//int_to_text(n_frozen)//" of "// &
                        "the "//int_to_text(space(1))//" here. Set "// &
                        "keywords.mcscf.n_frozen_core: "//int_to_text(space(1))//".")
      end if
      if (error%has_error()) return

      if (settings%mcscf%ormas_lone_pair_holes == 0) then
         call logger%warning("  "//KEY//"with lone_pair_holes: 0 is a poor wave function. "// &
                             "A closed lone pair on one atom cannot lean into the bonds, and "// &
                             "no excitation makes up for it. In six small molecules it cost 3 "// &
                             "to 74 millihartree against the lone pairs the energy chooses, "// &
                             "with one hole 1 to 25, and with two under 3. Allow a hole or "// &
                             "two.")
      end if
      if (bonding_analysis_kind(settings%bonding_analysis) == BONDING_GMS_QUAO .and. &
          aambs_set_name(trim(settings%bonding_minimal_basis)) /= aambs_set_name("aambs")) then
         call logger%warning("  "//KEY//"uses the aambs free-atom orbitals, and "// &
                             "properties.bonding_analysis.minimal_basis names others: the "// &
                             "lone pairs are then not combinations of the analysis's own "// &
                             "quasi-atomic orbitals.")
      end if
      call open_atomic_partition(partition, mol, fragment%element_numbers, symbols, &
                                 fragment%coordinates, space(1), space(2), &
                                 first_orbital(2) - 1, &
                                 settings%mcscf%ormas_lone_pair_holes > 0, error)
   end subroutine hold_lone_pairs

   subroutine start_from_neighbour(settings, mol, space, reference, error)
      !! Replace the starting orbitals by those a nearby geometry converged to
      !!
      !! A CASSCF has several solutions, and which one a fresh SCF leads to can
      !! change between two geometries a thousandth of a Bohr apart. The energy
      !! then jumps, and a walk over the surface reads the jump as a slope.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(czt_molecule_t), intent(in) :: mol
      integer, intent(in) :: space(4)
         !! Inactive and active orbitals, active alpha and beta electrons
      real(dp), intent(inout) :: reference(:, :)  !! (n_ao, n_mo)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: overlap(:, :), carried(:, :)

      if (any(settings%mcscf%initial_space /= space)) then
         call error%set(ERROR_VALIDATION, "the active space selected at this geometry "// &
                        "is not the one selected at the last, so the two energies do not "// &
                        "belong to one surface. Give the active space by "// &
                        "keywords.mcscf.n_active_electrons and n_active_orbitals.")
         return
      end if
      ! The number of orbitals follows the linear dependences of the basis,
      ! which can change with the geometry. Then there is nothing to carry.
      if (any(shape(settings%mcscf%initial_orbitals) /= shape(reference))) return

      allocate (overlap(mol%nao, mol%nao))
      call mol%overlap(overlap)
      carried = settings%mcscf%initial_orbitals
      call lowdin_orthonormalize(carried, overlap, error)
      if (.not. error%has_error()) reference = carried
   end subroutine start_from_neighbour

   subroutine start_from_checkpoint(settings, mol, space, n_frozen, reference, error, &
                                    first, least, most)
      !! Replace the starting orbitals by those a stopped run had come to
      type(cuest_scf_settings_t), intent(in) :: settings
      type(czt_molecule_t), intent(in) :: mol
      integer, intent(in) :: space(4)   !! As `write_orbital_file`
      integer, intent(in) :: n_frozen   !! Core orbitals held
      real(dp), intent(inout) :: reference(:, :)  !! (n_ao, n_mo)
      type(error_t), intent(inout) :: error
      integer, intent(in), optional :: first(:), least(:), most(:)
         !! The orbital each subspace of a restricted space starts at, and its
         !! electrons; absent for a complete space

      real(dp), allocatable :: overlap(:, :)
      integer, allocatable :: division(:, :)   !! Unallocated is an absent argument
      logical :: found

      allocate (overlap(mol%nao, mol%nao))
      call mol%overlap(overlap)
      if (present(first)) then
         allocate (division(3, size(first)))
         division(1, :) = first
         division(2, :) = least
         division(3, :) = most
      end if
      call read_orbital_file(settings%mcscf%checkpoint, overlap, space, n_frozen, reference, &
                             found, error, division, &
                             atomic=settings%mcscf%ormas_atomic_partition)
   end subroutine start_from_checkpoint

   subroutine mcscf_gradient_into(settings, mol, casscf, space, result)
      !! The nuclear gradient of a converged CASSCF, onto the result
      !!
      !! Refused rather than approximated when the optimisation did not
      !! converge. The formula differentiates a *stationary* energy, so away
      !! from a stationary point the orbital-response terms it omits are not
      !! zero.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(czt_molecule_t), intent(in) :: mol
      type(casscf_result_t), intent(in) :: casscf
      integer, intent(in) :: space(:)
      type(calculation_result_t), intent(inout) :: result

      type(error_t) :: error
      integer :: i

      if (.not. settings%mcscf%optimize_orbitals) then
         call result%error%set(ERROR_VALIDATION, "a CASCI gradient needs the orbital "// &
                               "response, which is not implemented: its orbitals came "// &
                               "from the SCF and were never optimised for this active "// &
                               "space, so the wave function is not stationary with "// &
                               "respect to them. Ask for 'casscf' instead.")
         result%has_error = .true.
         return
      end if
      if (.not. casscf%converged) then
         call result%error%set(ERROR_VALIDATION, "the orbital optimisation did not "// &
                               "converge, so there is no stationary point to "// &
                               "differentiate. The gradient of an unconverged MCSCF "// &
                               "is not the gradient of anything.")
         result%has_error = .true.
         return
      end if

      if (settings%mcscf%n_states > 1) then
         call sa_state_gradients_into(settings, mol, casscf, space, result)
         if (result%has_error) return
      end if

      ! The top-level gradient is `dE_SA/dR` under state averaging and the
      ! ordinary gradient otherwise. When every averaged root's gradient is
      ! already in hand, `dE_SA/dR` is their weighted sum; otherwise it is
      ! `czt_mcscf_gradient` on `casscf%dm1`/`%dm2`, which are the SA
      ! densities under state averaging and root 1's own for a plain CASSCF.
      if (settings%mcscf%n_states > 1 .and. .not. allocated(settings%mcscf%gradient_roots)) then
         allocate (result%gradient(3, mol%natm))
         result%gradient = 0.0_dp
         do i = 1, settings%mcscf%n_states
            result%gradient = result%gradient &
                              + settings%mcscf%state_weights(i)*result%mcscf_state_gradients(:, :, i)
         end do
      else
         call czt_mcscf_gradient(mol, casscf%orbitals, space(1), space(2), &
                                 casscf%dm1, casscf%dm2, result%gradient, error)
         if (error%has_error()) then
            call result%error%set(ERROR_VALIDATION, "gradient: "//error%get_message())
            result%has_error = .true.
            return
         end if
      end if
      result%has_gradient = .true.

   end subroutine mcscf_gradient_into

   subroutine sa_state_gradients_into(settings, mol, casscf, space, result)
      !! Every requested root's own gradient, and every pair in
      !! `keywords.mcscf.nac_pairs`, onto the result
      !!
      !! `keywords.mcscf.gradient_roots` names the roots (1-based); absent
      !! means every averaged state. The bridge has already refused unequal
      !! weights before the CASSCF ran, so every root and every pair share one
      !! SA Hessian, one block Z-vector solve and one pass over the
      !! derivative integrals (`czt_sa_casscf_gradients_nacs`).
      !!
      !! `interstate_pair` takes the place of `nac_pairs` in a conical
      !! intersection search: `h_IJ` alone, never divided by the gap and without
      !! the CSF term, onto `mcscf_interstate_coupling`.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(czt_molecule_t), intent(in) :: mol
      type(casscf_result_t), intent(in) :: casscf
      integer, intent(in) :: space(:)
      type(calculation_result_t), intent(inout) :: result

      type(error_t) :: error
      integer, allocatable :: roots(:), pairs(:, :)
      integer, allocatable :: cg_iterations(:)
      real(dp), allocatable :: cg_residual(:)
      real(dp), allocatable :: gradients(:, :, :)
      real(dp), allocatable :: couplings(:, :, :), interstates(:, :, :), csfs(:, :, :)
      real(dp), allocatable :: energy_diffs(:)
      character(len=MAX_LINE_LENGTH) :: line
      logical :: undivided
      integer :: i, iatom, icomp, ip
      real(dp) :: gnorm

      if (allocated(settings%mcscf%gradient_roots)) then
         roots = settings%mcscf%gradient_roots
      else
         allocate (roots(settings%mcscf%n_states))
         roots = [(i, i=1, settings%mcscf%n_states)]
      end if
      undivided = all(settings%mcscf%interstate_pair > 0)
      if (undivided .and. allocated(settings%mcscf%nac_pairs)) then
         call result%error%set(ERROR_VALIDATION, "state-averaged CASSCF gradient: "// &
                               "keywords.mcscf.nac_pairs divides by the energy gap, which "// &
                               "a conical intersection search closes.")
         result%has_error = .true.
         return
      end if
      if (undivided) then
         pairs = reshape(settings%mcscf%interstate_pair, [2, 1])
      else if (allocated(settings%mcscf%nac_pairs)) then
         pairs = settings%mcscf%nac_pairs
      else
         allocate (pairs(2, 0))
      end if

      allocate (cg_iterations(size(roots)), cg_residual(size(roots)))
      call czt_sa_casscf_gradients_nacs(mol, casscf%orbitals, space(1), space(2), space(3), &
                                        space(4), casscf%ci_vectors, casscf%energies, &
                                        settings%mcscf%state_weights, roots, pairs, gradients, &
                                        couplings, interstates, csfs, energy_diffs, error, &
                                        include_csf=.not. undivided, &
                                        cg_iterations=cg_iterations, cg_residual=cg_residual, &
                                        divide=.not. undivided)
      if (error%has_error()) then
         call result%error%set(ERROR_VALIDATION, "state-averaged CASSCF gradient: "// &
                               error%get_message())
         result%has_error = .true.
         return
      end if

      result%mcscf_state_gradients = gradients
      result%mcscf_gradient_roots = roots

      do i = 1, size(roots)
         gnorm = sqrt(sum(gradients(:, :, i)**2))
         write (line, "(a,i0,a,f18.10,a,es10.3,a,i0,a,es8.1)") "  root ", roots(i), &
            "  E ", casscf%energies(roots(i)), "  |gradient| ", gnorm, &
            "  Z-vector CG iterations ", cg_iterations(i), " residual ", cg_residual(i)
         call logger%info(trim(line))
      end do

      do i = 1, size(roots)
         write (line, "(a,i0,a)") "  root ", roots(i), " gradient, hartree/bohr (x, y, z):"
         call logger%verbose(trim(line))
         do iatom = 1, mol%natm
            write (line, "(3f18.10)") (gradients(icomp, iatom, i), icomp=1, 3)
            call logger%verbose(trim(line))
         end do
      end do

      if (size(pairs, 2) == 0) return
      if (undivided) then
         result%mcscf_interstate_coupling = interstates(:, :, 1)
         return
      end if
      result%mcscf_nac_pairs = pairs
      result%mcscf_nac_couplings = couplings
      result%mcscf_nac_interstate = interstates
      result%mcscf_nac_csf = csfs
      result%mcscf_nac_energy_diff = energy_diffs

      do ip = 1, size(energy_diffs)
         write (line, "(a,i0,a,i0,a,es10.3,a,es10.3)") "  NAC (", pairs(1, ip), ",", &
            pairs(2, ip), ")  |d_IJ| ", sqrt(sum(couplings(:, :, ip)**2)), &
            "  E_J-E_I ", energy_diffs(ip)
         call logger%info(trim(line))
      end do
   end subroutine sa_state_gradients_into

   subroutine run_czt_atomic_charges(settings, mol, charge, total_density, result, spin_density)
      !! `properties.charges` for one converged density
      !!
      !! Whatever reference converged it, partitioned: nothing here knows whether
      !! the density came from Hartree-Fock or a functional, from this backend
      !! or another one, as long as it is over `mol`'s AO basis. `spin_density`
      !! present is an open shell, and adds the spin populations the scheme
      !! gives for nothing. A failure is a warning: the energy stands.
      use mqc_czt_charges, only: mulliken_charges, chelpg_charges, &
                                 mulliken_spin_populations, lowdin_charges, &
                                 lowdin_spin_populations
      use mqc_czt_hirshfeld, only: hirshfeld_populations
      use mqc_czt_mbis, only: mbis_populations
      type(cuest_scf_settings_t), intent(in) :: settings
      type(czt_molecule_t), intent(in) :: mol
      integer, intent(in) :: charge                  !! The fragment's total charge
      real(dp), intent(in) :: total_density(:, :)    !! Both spins, (n_ao, n_ao)
      type(calculation_result_t), intent(inout) :: result
      real(dp), intent(in), optional :: spin_density(:, :)   !! Alpha minus beta

      real(dp), allocatable :: q(:), q_spin(:), s_ao(:, :)
      type(error_t) :: analysis_error
      logical :: open_shell

      open_shell = present(spin_density)
      select case (trim(settings%charges_scheme))
      case ("mulliken")
         call mol%overlap(s_ao)
         call mulliken_charges(mol, total_density, s_ao, q, analysis_error)
         ! Free while the overlap is in hand, and the number anyone running an
         ! open shell actually wants: where the unpaired density sits.
         if (open_shell .and. .not. analysis_error%has_error()) then
            call mulliken_spin_populations(mol, spin_density, s_ao, q_spin, analysis_error)
         end if
      case ("lowdin")
         call mol%overlap(s_ao)
         call lowdin_charges(mol, total_density, s_ao, q, analysis_error)
         if (open_shell .and. .not. analysis_error%has_error()) then
            call lowdin_spin_populations(mol, spin_density, s_ao, q_spin, analysis_error)
         end if
      case ("chelpg")
         ! The fit is solved under a total-charge constraint, so the fragment's
         ! charge has to be handed over. Caps carry none, but they are part of
         ! the molecule the SCF saw and so are part of what the constraint is
         ! about.
         call chelpg_charges(mol, total_density, q, analysis_error, &
                             total_charge=real(charge, dp))
      case ("hirshfeld")
         ! Spin populations come with the same weights for nothing, as
         ! Mulliken's do with the same overlap.
         if (open_shell) then
            call hirshfeld_populations(mol, total_density, q, analysis_error, &
                                       spin_density=spin_density, &
                                       spin_populations=q_spin)
         else
            call hirshfeld_populations(mol, total_density, q, analysis_error)
         end if
      case ("mbis")
         if (open_shell) then
            call mbis_populations(mol, total_density, q, analysis_error, &
                                  spin_density=spin_density, spin_populations=q_spin)
         else
            call mbis_populations(mol, total_density, q, analysis_error)
         end if
      case default
         call analysis_error%set(ERROR_VALIDATION, "unknown charge scheme '"// &
                                 trim(settings%charges_scheme)// &
                                 "'; expected 'mulliken', 'lowdin', 'chelpg', "// &
                                 "'hirshfeld' or 'mbis'.")
      end select

      if (analysis_error%has_error()) then
         call logger%warning("  atomic charges could not be computed: "// &
                             analysis_error%get_message())
         return
      end if
      call move_alloc(q, result%atomic_charges)
      if (allocated(q_spin)) call move_alloc(q_spin, result%spin_populations)
      result%charge_scheme = trim(settings%charges_scheme)
      result%has_charges = .true.
   end subroutine run_czt_atomic_charges

   pure function is_open_shell(fragment) result(open_shell)
      !! Whether the charge and multiplicity leave no closed-shell determinant
      type(physical_fragment_t), intent(in) :: fragment
      logical :: open_shell

      open_shell = fragment%multiplicity /= 1 .or. mod(fragment%nelec, 2) /= 0
   end function is_open_shell

   pure function takes_open_shell(settings, fragment) result(taken)
      !! Whether an open-shell reference of this deck is one the bonding analysis reads
      !!
      !! Restricted open-shell Hartree-Fock on the whole molecule. A term of an
      !! expansion keeps the older rule, an energy and no analysis.
      ! Restricted open-shell Kohn-Sham orbitals would go through the same code
      ! and have not been held to a reference.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      logical :: taken

      taken = settings%restricted_open .and. .not. is_expansion_term(fragment) &
              .and. len_trim(settings%functional) == 0
   end function takes_open_shell

   pure function wants_no_sharing(settings, fragment) result(wanted)
      !! Whether the no-sharing wave function is to be built for this fragment
      !!
      !! Not for a charged term of an expansion: the deck cannot say which of
      !! its atoms carry the charge, and the rest of its analysis is worth
      !! keeping. `warn_no_sharing_dropped` says so.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      logical :: wanted

      wanted = settings%bonding_no_sharing &
               .and. .not. (is_expansion_term(fragment) .and. fragment%charge /= 0)
   end function wants_no_sharing

   subroutine warn_no_sharing_dropped(settings, fragment)
      !! The line that goes with `wants_no_sharing` turning a request down
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment

      if (.not. settings%bonding_no_sharing .or. wants_no_sharing(settings, fragment)) return
      call logger%warning("  the no-sharing analysis is skipped for a term of the "// &
                          "expansion with a charge of "//int_to_text(fragment%charge)// &
                          ": it has every atom neutral")
   end subroutine warn_no_sharing_dropped

   pure function is_expansion_term(fragment) result(is_term)
      !! Whether this is one term of a fragment expansion and not the molecule
      !!
      !! Only a fragment cut from a system maps its atoms back to one.
      type(physical_fragment_t), intent(in) :: fragment
      logical :: is_term

      is_term = allocated(fragment%local_to_global)
   end function is_expansion_term

   pure function asks_for_ormas(settings) result(restricted)
      !! Whether the deck asked for an occupation-restricted active space
      type(cuest_scf_settings_t), intent(in) :: settings
      logical :: restricted

      restricted = allocated(settings%mcscf%ormas_subspaces) .or. &
                   settings%mcscf%ormas_lone_pair_holes >= 0
   end function asks_for_ormas

   subroutine check_restricted_analysis(settings, fragment, error)
      !! Refuse, before the SCF, a restricted wave function the no-sharing
      !! analysis would solve again without its restriction, or could only take
      !! over a complete space that does not fit
      !!
      !! With the localization confined to the subspaces it is analysed in its
      !! own space, and whether the subspaces allow that is known only once the
      !! orbitals exist.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      type(error_t), intent(inout) :: error

      type(aambs_dimensions_t) :: dims
      character(len=:), allocatable :: reason

      if (error%has_error()) return
      if (.not. asks_for_ormas(settings)) return
      if (.not. (settings%bonding_no_sharing .or. settings%bonding_adaptation_split)) return
      if (no_sharing_ci_kind(settings%bonding_no_sharing_ci) == NO_SHARING_CI_RESOLVE) then
         call refuse_resolved_restriction(error)
         return
      end if
      if (settings%bonding_restrict_localization) return
      call aambs_dimensions(fragment%element_numbers, fragment%nelec, dims, error, &
                            trim(settings%bonding_minimal_basis), fragment%multiplicity)
      if (error%has_error()) return
      reason = "restrict_localization is off, and quasi-atomic orbitals that mix the "// &
               "occupation-restricted subspaces carry the wave function out of its "// &
               "own space"
      call check_complete_valence_space(dims%n_valocc + dims%n_vvo, dims%n_valocc, &
                                        dims%n_valocc - (fragment%multiplicity - 1), &
                                        reason, error)
   end subroutine check_restricted_analysis

   subroutine check_confined_partition(settings, fragment, mol, symbols, orbitals, space, &
                                       subspaces, min_electrons, max_electrons, error)
      !! Refuse, before the CI, subspaces the confined no-sharing analysis has no
      !! neutral atoms in
      !!
      !! Judged on the reference determinant, which the restricted wave function
      !! is dominated by. The analysis asks again of the converged one.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      type(czt_molecule_t), intent(in) :: mol
      character(len=*), intent(in) :: symbols(:)
      real(dp), intent(in) :: orbitals(:, :)   !! (n_ao, n_mo), the active ones in place
      integer, intent(in) :: space(4)
         !! Inactive and active orbitals, active alpha and beta electrons
      integer, intent(in) :: subspaces(:), min_electrons(:), max_electrons(:)
      type(error_t), intent(inout) :: error

      type(aambs_dimensions_t) :: dims
      type(confinement_t) :: measured
      type(valence_reference_t) :: valence
      character(len=:), allocatable :: message

      if (error%has_error()) return
      if (bonding_analysis_kind(settings%bonding_analysis) /= BONDING_GMS_QUAO) return
      if (.not. (settings%bonding_no_sharing .or. settings%bonding_adaptation_split)) return
      if (.not. settings%bonding_restrict_localization .or. size(subspaces) < 2) return
      call aambs_dimensions(fragment%element_numbers, fragment%nelec, dims, error, &
                            trim(settings%bonding_minimal_basis), fragment%multiplicity)
      if (error%has_error()) return
      ! Another active space than the valence shell is not the one analysed. An
      ! open shell has a reference this cannot judge, and is asked afterwards.
      if (space(1) /= dims%n_core .or. space(2) /= dims%n_valocc + dims%n_vvo) return
      if (space(3) /= dims%n_valocc .or. space(4) /= dims%n_valocc) return

      valence%orbitals = orbitals(:, space(1) + 1:space(1) + space(2))
      valence%n_occupied = dims%n_valocc
      valence%subspaces = subspaces
      call confine_reference(mol, fragment%element_numbers, symbols, fragment%coordinates, &
                             fragment%nelec, valence, trim(settings%bonding_minimal_basis), &
                             measured, error)
      call valence%destroy()
      if (measured%starved) then
         call check_complete_valence_space(space(2), space(3), space(4), "its "// &
                                           "occupation-restricted subspaces cannot give "// &
                                           "every atom a quasi-atomic orbital, so the "// &
                                           "localization cannot be confined to them", error)
      end if
      call check_confinement(measured, symbols, min_electrons, max_electrons, error)
      if (error%has_error() .and. settings%mcscf%ormas_lone_pair_holes >= 0) then
         message = error%get_message()
         call error%clear()
         call error%set(ERROR_VALIDATION, message//". A polar bond counted as a lone pair "// &
                        "does this: count each atom's lone pairs with "// &
                        "keywords.mcscf.ormas.lone_pairs, or localize over the complete "// &
                        "space.")
      end if
      call measured%destroy()
   end subroutine check_confined_partition

   subroutine check_bonding_request(settings, fragment, mol, nelec, open_shell, error)
      !! Refuse, before any SCF, a bonding analysis the deck already rules out
      !!
      !! The reference's spin is the bridge's to know; the rest is
      !! `check_quao_request`, which the analysis asks again when it runs.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      type(czt_molecule_t), intent(in) :: mol
         !! Built, and with sf-X2C-1e applied when the deck asks for it
      integer, intent(in) :: nelec
         !! Electrons the SCF solves for, less any effective core potential's
      logical, intent(in) :: open_shell
         !! The reference has two sets of occupied orbitals that differ, or
         !! is an open shell this analysis does not take. Refused for a
         !! molecule; see `takes_open_shell` for what is taken. For a term
         !! of an expansion nothing is checked and nothing refused: the
         !! analysis of that term is skipped with a warning, the terms that
         !! ran before it and the energy being worth keeping.
      type(error_t), intent(inout) :: error

      type(quao_request_t) :: request

      if (error%has_error()) return
      if (open_shell .and. is_expansion_term(fragment)) return
      if (open_shell) then
         call error%set(ERROR_VALIDATION, "properties.bonding_analysis with an "// &
                        "unrestricted reference, or an open-shell Kohn-Sham one "// &
                        "(molecular_multiplicity above 1 or an odd electron count): the "// &
                        "quasi-atomic orbitals are built from one set of orbitals, which "// &
                        "for an open shell is restricted open-shell Hartree-Fock's. Set "// &
                        "model.restricted_open with method 'hf', run a 'casscf' with "// &
                        "mcscf.full_valence, or take a closed-shell reference.")
         return
      end if
      request%minimal_basis = trim(settings%bonding_minimal_basis)
      request%energy_decomposition = settings%bonding_energy
      request%no_sharing = wants_no_sharing(settings, fragment)
      request%no_sharing_ci = settings%bonding_no_sharing_ci
      request%adaptation_split = settings%bonding_adaptation_split
      request%free_atom = trim(settings%bonding_free_atom)
      request%multiplicity = fragment%multiplicity
      if (allocated(settings%bonding_atom_charges)) then
         request%atom_charges = settings%bonding_atom_charges
      end if
      call check_quao_request(mol, fragment%element_numbers, nelec, request, error)
      call request%destroy()
      if (error%has_error()) return
      ! The unrestricted free atom refuses an element it has not been verified
      ! for; said here, before the SCF, rather than when the atom comes to be
      ! solved. `check_quao_request` has asked the same of the other kinds.
      if (settings%bonding_adaptation_split &
          .and. free_atom_kind(settings%bonding_free_atom) == FREE_ATOM_UHF) then
         if (any(fragment%element_numbers > FREE_ATOM_LAST_VERIFIED)) then
            call error%set(ERROR_VALIDATION, "properties.bonding_analysis."// &
                           "adaptation_split with element Z="// &
                           int_to_text(maxval(fragment%element_numbers))//": the "// &
                           "unrestricted free atom each atom is measured against has "// &
                           "been held to an independent search for its lowest "// &
                           "solution for hydrogen to krypton only (Z = 1 to "// &
                           int_to_text(FREE_ATOM_LAST_VERIFIED)//"). The energy of "// &
                           "formation takes the atom's energy as it comes, so an atom "// &
                           "nobody has checked is refused rather than computed.")
         end if
      end if
   end subroutine check_bonding_request

   subroutine run_czt_bonding_analysis(settings, mol, fragment, symbols, orbitals, nelec, &
                                       result, spin_density, open_shell_orbitals)
      !! The quasi-atomic bonding analysis of one converged determinant
      !!
      !! `orbitals` are `mol`'s, `(n_ao, n_mo)`, from whichever engine converged
      !! them; the analysis itself runs here, on the CPU. The rows and the energy
      !! decomposition land on `result`. A failure is a warning: the energy
      !! stands. `run_czt_hf` has refused what the deck rules out before its
      !! SCF; a caller that comes here without having asked
      !! `check_quao_request` first meets the same refusals as that warning.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(czt_molecule_t), intent(in) :: mol
      type(physical_fragment_t), intent(in) :: fragment
      character(len=*), intent(in) :: symbols(:)
      real(dp), intent(in) :: orbitals(:, :)
      integer, intent(in) :: nelec
      type(calculation_result_t), intent(inout) :: result
      real(dp), intent(in), optional :: spin_density
         !! The largest element of the alpha density less the beta one, from a
         !! reference that has both. Under `model.unrestricted` this decides
         !! whether the solution is the closed shell the analysis reads
         !! `orbitals` as; absent, it is taken not to be.
      logical, intent(in), optional :: open_shell_orbitals
         !! `orbitals` are a restricted open shell's, the doubly occupied ones
         !! first and the `multiplicity - 1` singly occupied ones after them.
         !! Absent, an open shell is refused.

      real(dp), parameter :: CLOSED_SHELL_TOL = 1.0e-6_dp
         !! On `spin_density`: what two spins' densities converged to the same
         !! solution may differ by
      type(error_t) :: analysis_error
      real(dp), allocatable :: ieda_atom(:), ieda_free(:)
      real(dp), allocatable :: ieda_pair(:, :), ieda_classical(:, :)
      real(dp) :: ieda_formation
      logical :: spin_broken, two_sets

      two_sets = is_open_shell(fragment)
      if (present(open_shell_orbitals)) two_sets = two_sets .and. .not. open_shell_orbitals
      if (is_open_shell(fragment) .and. is_expansion_term(fragment)) then
         call logger%warning("  the bonding analysis is skipped for an open-shell term "// &
                             "of the expansion (charge "//int_to_text(fragment%charge)// &
                             ", multiplicity "//int_to_text(fragment%multiplicity)//"): "// &
                             "open shells are analysed for a whole molecule only, and "// &
                             "the terms of an expansion are left out. The term's "// &
                             "energy is kept.")
         return
      end if

      ! What this routine can know that the analysis cannot: the wave
      ! function decides the first, and the second is for the backend that
      ! converges its own orbitals and calls in afterwards.
      spin_broken = settings%unrestricted
      if (spin_broken .and. present(spin_density)) spin_broken = spin_density > CLOSED_SHELL_TOL
      call check_bonding_request(settings, fragment, mol, nelec, two_sets, analysis_error)
      if (.not. analysis_error%has_error() .and. spin_broken) then
         call analysis_error%set(ERROR_VALIDATION, "model.unrestricted, and the solution "// &
                                 "it converged is not known to be a closed shell: the "// &
                                 "quasi-atomic analysis would read its alpha orbitals "// &
                                 "as doubly occupied. Run it without model.unrestricted.")
      end if
      if (.not. analysis_error%has_error() .and. settings%pcm%enabled &
          .and. (settings%bonding_energy .or. settings%bonding_no_sharing &
                 .or. settings%bonding_adaptation_split)) then
         call analysis_error%set(ERROR_VALIDATION, "properties.bonding_analysis."// &
                                 "energy_decomposition, no_sharing and "// &
                                 "adaptation_split under keywords.pcm: the energy "// &
                                 "resolution rebuilds its atom energies from "// &
                                 "gas-phase operators and would drop the dielectric "// &
                                 "term.")
      end if
      if (analysis_error%has_error()) then
         call logger%warning("  the bonding analysis could not run: "// &
                             analysis_error%get_message())
         return
      end if

      call warn_no_sharing_dropped(settings, fragment)

      ! The tables print whenever this calculation speaks: always for the run's
      ! only calculation, and in a fragmented run only at the per-fragment
      ! level, after that fragment's header. Every worker printing its own
      ! fragments at the default level interleaves unlabelled tables; rank 0
      ! prints the consolidated one from the rows, which travel either way.
      call run_quao_analysis(mol, fragment%element_numbers, symbols, &
                             fragment%coordinates, orbitals, nelec, &
                             analysis_error, verbose=settings%verbose, &
                             threshold=settings%bonding_threshold, &
                             energy_decomposition=settings%bonding_energy, &
                             no_sharing=wants_no_sharing(settings, fragment), &
                             no_sharing_ci=settings%bonding_no_sharing_ci, &
                             restrict_localization=settings%bonding_restrict_localization, &
                             max_sweeps=settings%bonding_max_sweeps, &
                             minimal_basis=trim(settings%bonding_minimal_basis), &
                             rows=result%quao_rows, &
                             cube=settings%bonding_cube, &
                             cube_stem=cube_file_stem(settings%bonding_cube), &
                             molden=settings%bonding_molden, &
                             adaptation_split=settings%bonding_adaptation_split, &
                             free_atom=trim(settings%bonding_free_atom), &
                             multiplicity=fragment%multiplicity, &
                             atom_charges=settings%bonding_atom_charges, &
                             formation_table=result%formation_resolution, &
                             atom_energy=ieda_atom, free_atom_energy=ieda_free, &
                             pair_energy=ieda_pair, pair_classical=ieda_classical, &
                             formation_energy=ieda_formation)
      if (analysis_error%has_error()) then
         call logger%warning("  the bonding analysis could not run: "// &
                             analysis_error%get_message())
      end if
      ! Built once the orbitals are labelled, so present even when the energy
      ! decomposition after that failed.
      result%has_quao_rows = allocated(result%quao_rows%atom_bond_index)
      call store_decomposition(result, ieda_atom, ieda_free, ieda_pair, &
                               ieda_classical, ieda_formation)
   end subroutine run_czt_bonding_analysis

   subroutine store_decomposition(result, atom_energy, free_atom_energy, &
                                  pair_energy, pair_classical, formation_energy)
      !! Put the energy decomposition on the result, if there is one
      !!
      !! Nothing happens when the decomposition did not run:
      !! `energy_decomposition` is off by default and the arrays come back
      !! unallocated, which is what tells "not asked for" from "came out zero".
      type(calculation_result_t), intent(inout) :: result
      real(dp), intent(in), allocatable :: atom_energy(:), free_atom_energy(:)
      real(dp), intent(in), allocatable :: pair_energy(:, :), pair_classical(:, :)
      real(dp), intent(in) :: formation_energy

      if (.not. allocated(atom_energy)) return
      result%ieda_atom = atom_energy
      if (allocated(free_atom_energy)) result%ieda_free_atom = free_atom_energy
      if (allocated(pair_energy)) result%ieda_pair = pair_energy
      if (allocated(pair_classical)) result%ieda_classical = pair_classical
      result%ieda_formation = formation_energy
      result%has_ieda = .true.
   end subroutine store_decomposition

   function orbital_threshold(settings) result(threshold)
      !! The orbital gradient a CASSCF is converged to, and a word where that matters
      !!
      !! The deck's, or the default. For the resolution of the energy of
      !! formation, and for any analysis confined to occupation-restricted
      !! subspaces, a default is tightened to `FORMATION_ORBITAL_TOL`, and a
      !! looser value the deck names is kept with a warning.
      type(cuest_scf_settings_t), intent(in) :: settings
      real(dp) :: threshold

      threshold = settings%mcscf%orbital_convergence
      if (.not. needs_tight_orbitals(settings)) return
      if (threshold <= FORMATION_ORBITAL_TOL) return
      if (settings%mcscf%orbital_convergence_set) then
         call logger%warning("  keywords.mcscf.orbital_convergence is "// &
                             to_real_text(threshold)//", and "// &
                             tight_purpose(settings)//" is first order in the orbitals "// &
                             "where the energy is second: its rows can be wrong by far "// &
                             "more than the energy, with every sum in the table still "// &
                             "closing. Use "//to_real_text(FORMATION_ORBITAL_TOL)// &
                             " or tighter, or leave the keyword out.")
      else
         threshold = FORMATION_ORBITAL_TOL
         call logger%info("  orbital convergence tightened from "// &
                          to_real_text(settings%mcscf%orbital_convergence)//" to "// &
                          to_real_text(threshold)//" for "//tight_purpose(settings)// &
                          ", whose rows are first order in the orbitals")
      end if
   end function orbital_threshold

   pure function needs_tight_orbitals(settings) result(needed)
      !! Whether what is asked of an optimised wave function is first order in its orbitals
      !!
      !! The resolution of its energy of formation is. So is an analysis
      !! confined to occupation-restricted subspaces, which chooses them by what
      !! the wave function has outside.
      type(cuest_scf_settings_t), intent(in) :: settings
      logical :: needed

      needed = settings%mcscf%optimize_orbitals .and. &
               bonding_analysis_kind(settings%bonding_analysis) == BONDING_GMS_QUAO .and. &
               (settings%bonding_adaptation_split .or. &
                (settings%bonding_restrict_localization .and. asks_for_ormas(settings)))
   end function needs_tight_orbitals

   pure function tight_purpose(settings) result(purpose)
      !! What `needs_tight_orbitals` is needed for, for a message
      type(cuest_scf_settings_t), intent(in) :: settings
      character(len=:), allocatable :: purpose

      if (settings%bonding_adaptation_split) then
         purpose = "the resolution of the energy of formation"
      else
         purpose = "the bonding analysis confined to occupation-restricted subspaces"
      end if
   end function tight_purpose

   pure function tightened_note(settings, threshold) result(note)
      !! Where a threshold the deck did not ask for came from, for an error message
      type(cuest_scf_settings_t), intent(in) :: settings
      real(dp), intent(in) :: threshold   !! The one used
      character(len=:), allocatable :: note

      note = ""
      if (threshold >= settings%mcscf%orbital_convergence) return
      note = " The deck names no threshold and this one is for "//tight_purpose(settings)// &
             " (properties.bonding_analysis."// &
             trim(merge("adaptation_split     ", "restrict_localization", &
                        settings%bonding_adaptation_split))// &
             "); without that the default is "// &
             to_real_text(settings%mcscf%orbital_convergence)//"."
   end function tightened_note

   pure function to_real_text(value) result(out)
      !! A small real in exponent form, for an error message
      real(dp), intent(in) :: value
      character(len=:), allocatable :: out
      character(len=24) :: buffer
      write (buffer, "(es9.2)") value
      out = trim(adjustl(buffer))
   end function to_real_text

   function f12_backend_available() result(available)
      !! Whether libfint was built with the Slater-geminal integrals
      logical :: available

      available = f12_integrals_available()
   end function f12_backend_available

   function f12_decline_reason(settings, unrestricted, do_gradient, do_hessian) result(reason)
      !! What this deck asks for that the F12 energy does not cover, or ""
      type(cuest_scf_settings_t), intent(in) :: settings
      logical, intent(in) :: unrestricted, do_gradient, do_hessian
      character(len=:), allocatable :: reason

      reason = ""
      if (.not. f12_integrals_available()) then
         reason = "this build: it has no Slater-geminal integrals. Configure with "// &
                  "-DMQC_ENABLE_F12=ON"
      else if (do_hessian) then
         reason = "an analytic Hessian"
      else if (do_gradient) then
         reason = "a nuclear gradient"
      else if (unrestricted) then
         reason = "an open shell or an unrestricted reference"
      else if (settings%scs_ss /= 1.0_dp .or. settings%scs_os /= 1.0_dp) then
         reason = "spin-component scaling"
      else if (settings%run_cc .and. .not. settings%cc_spin_adapted) then
         reason = "keywords.cc.spin_adapted false"
      else if (settings%run_cc .and. f12_variant_from_name(settings%cc_f12_variant) == 0) then
         reason = "the variant '"//trim(settings%cc_f12_variant)//"' (keywords.cc.f12_variant)"
      else if (settings%cartesian) then
         reason = "a Cartesian basis"
      else if (len_trim(settings%ecp_set) > 0) then
         reason = "an effective core potential"
      else if (trim(settings%relativistic) /= "none") then
         reason = "a relativistic core Hamiltonian"
      else if (settings%pcm%enabled) then
         reason = "a continuum solvent"
      else if (settings%natural_orbitals .or. trim(settings%properties_density) == "relaxed") then
         reason = "an analysis of the relaxed density, which would be the one without F12"
      else if (allocated(settings%fukui_population)) then
         reason = "properties.fukui, whose ionised states are open shells"
      end if
   end function f12_decline_reason

   subroutine add_f12_correction(settings, fragment, symbols, mol, corr_aux, scf, n_occ, &
                                 n_frozen, result, error, cc_state, dressing)
      !! The explicitly correlated part of an RI-MP2 or RI-CCSD energy, into `result`
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      character(len=*), intent(in) :: symbols(:)
      type(czt_molecule_t), intent(in) :: mol, corr_aux
      type(rhf_result_t), intent(in) :: scf
      integer, intent(in) :: n_occ, n_frozen
      type(calculation_result_t), intent(inout) :: result
      type(error_t), intent(inout) :: error
      type(rcc_state_t), intent(in), optional :: cc_state
         !! Converged RI-CCSD, for the perturbative correction to it. Without
         !! this or `dressing`, the correction is MP2's.
      type(rcc_f12_t), intent(inout), optional :: dressing
         !! Filled for the coupled cluster equations of its `variant`. The
         !! correction stored is then only the part no amplitude enters.

      type(czt_molecule_t) :: cabs
      type(f12_reference_t) :: reference
      type(f12_result_t) :: f12
      character(len=:), allocatable :: name

      name = trim(settings%cabs_basis_set)
      if (len(name) == 0) name = trim(settings%basis_set)//"-optri"
      call build_czt_molecule(fragment%element_numbers, symbols, fragment%coordinates, name, &
                              cabs, error, ghost=fragment%ghost_mask())
      if (error%has_error()) then
         ! Copied first: `set` writes the message it would be reading.
         name = "the complementary basis '"//name//"' (keywords.correlation.cabs_basis, "// &
                "by default the orbital basis with -optri appended): "//error%get_message()
         call error%set(ERROR_VALIDATION, name)
         return
      end if
      reference%n_occ = n_occ
      reference%n_frozen = n_frozen
      reference%coeff = scf%orbitals
      reference%orbital_energies = scf%orbital_energies
      if (present(cc_state)) then
         call run_czt_ri_f12(mol, cabs, corr_aux, reference, settings%f12_exponent, f12, error, &
                             t1=cc_state%t1, t2=cc_state%t2)
      else if (present(dressing)) then
         call run_czt_ri_f12(mol, cabs, corr_aux, reference, settings%f12_exponent, f12, error, &
                             dressing=dressing)
      else
         call run_czt_ri_f12(mol, cabs, corr_aux, reference, settings%f12_exponent, f12, error)
      end if
      call cabs%destroy()
      if (error%has_error()) return
      result%energy%f12%correction = f12%correction
      result%energy%f12%cabs_singles = f12%cabs_singles
   end subroutine add_f12_correction

   subroutine correlation_aux_basis(settings, fragment, symbols, aux, error)
      !! Build the auxiliary basis the correlation step will fit with
      !!
      !! Whatever the deck names is used, including sets that have no business
      !! fitting a `(ia|jb)` block: a JKFIT set gives a correlation energy whose
      !! error is not the RI error it is supposed to be. A warning rather than a
      !! refusal.
      !!
      !! `keywords.correlation.aux_basis` when it is given, and
      !! `model.aux_basis`, the reference's, when it is not.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      character(len=*), intent(in) :: symbols(:)
      type(czt_molecule_t), intent(out) :: aux
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: name

      name = correlation_fitting_set(settings)
      if (len_trim(name) == 0) then
         call error%set(ERROR_VALIDATION, "density-fitted correlation needs an "// &
                        "auxiliary basis: set model.aux_basis")
         return
      end if

      if (index(name, "rifit") == 0 .and. index(name, "-ri") == 0) then
         call logger%warning("bad basis set, calculations will be poor: '"//name// &
                             "' is not a correlation-fitting (RIFIT) set")
      end if

      call build_czt_molecule(fragment%element_numbers, symbols, &
                              fragment%coordinates, name, aux, error, &
                              ghost=fragment%ghost_mask(), &
                              force_cartesian=settings%cartesian)
   end subroutine correlation_aux_basis

   subroutine fitted_hessian_declined(settings, fragment, symbols, reason, error)
      !! Why the fitted correlation Hessian would decline this deck's auxiliary
      !! basis; `reason` is left unallocated when it would not
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      character(len=*), intent(in) :: symbols(:)
      character(len=:), allocatable, intent(inout) :: reason
      type(error_t), intent(inout) :: error

      type(czt_molecule_t) :: corr_aux
      integer :: n_dropped
      character(len=16) :: buf

      if (error%has_error()) return
      call correlation_aux_basis(settings, fragment, symbols, corr_aux, error)
      if (error%has_error()) return
      call ri_hessian_metric_dropped(corr_aux, n_dropped, error)
      call corr_aux%destroy()
      if (error%has_error() .or. n_dropped == 0) return
      write (buf, "(i0)") n_dropped
      reason = "the fitted correlation block: the auxiliary metric drops "// &
               trim(buf)//" mode(s), and -J^-1 dJ J^-1 is exact only when it drops none"
   end subroutine fitted_hessian_declined

end module mqc_czt_bridge
