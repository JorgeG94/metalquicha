!! The terco backend's dispatch and the guarantees that hold either way
module test_mqc_terco_backend
   !! **Every check here is true whether or not terco is linked**, which is what
   !! makes the file worth compiling in CI: `MQC_ENABLE_TERCO` is off by default
   !! and no CI job builds the library, so a test that only meant something in a
   !! terco build would be 200 lines that never run.
   !!
   !! Two things survive that. The backend *name* is parsed by code that is
   !! always compiled, so the deck-facing spelling is checkable anywhere. And
   !! the refusals are stated as invariants over the result -- "asking terco for
   !! an RI-MP2 gradient never yields an energy" holds in a stub build
   !! because the stub refuses the whole calculation, and in a real build
   !! because the driver refuses that gradient. The reason differs; the
   !! guarantee does not.
   !!
   !! The comparisons against the CPU path run only where terco is linked.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use mqc_error, only: error_t
   use mqc_cuest_iface, only: parse_backend_name, cuest_scf_settings_t, &
                              BACKEND_AUTO, BACKEND_CUEST, BACKEND_CZT, BACKEND_TERCO
   use mqc_terco_bridge, only: run_terco_scf, terco_backend_available, run_terco_efp, &
                               release_terco_efp
   use mqc_czt_bridge, only: run_czt_hf, run_czt_efp, xc_available
   use mqc_physical_fragment, only: physical_fragment_t, to_bohr
   use mqc_program_limits, only: N_EFP_TERMS
   use mqc_rigid_gradient, only: rigid_gradient_t
   use mqc_result_types, only: calculation_result_t, STATE_SPIN_SINGLET, STATE_SPIN_TRIPLET, &
                               STATE_SPIN_UNRESTRICTED, STATE_SPIN_SPIN_FLIP
   use mqc_calculation_defaults, only: HESSIAN_METHOD_SEMI_NUMERICAL, COUPLING_FC
   implicit none
   private

   public :: collect_mqc_terco_backend_tests

   ! A water with no symmetry and its oxygen second, so that a transposed
   ! array, a swapped atom or a wrong sign cannot pass. PySCF 2.15.1, exact
   ! integrals in the reference and a density-fitted RCCSD, over this
   ! repository's cc-pvdz and cc-pvdz-rifit with one frozen orbital: energies
   ! PySCF's own, gradients `tools/cpu_validation/ri_ccsd_gradient.py`'s, which
   ! agree with central differences of those energies at 2e-3 and 4e-3 bohr,
   ! extrapolated, to 8e-10 in every component.
   real(dp), parameter :: E_SCF_REFERENCE = -76.026626075655_dp   !! hartree
   real(dp), parameter :: E_CCSD_REFERENCE = -0.211613497392_dp   !! hartree, correlation
   real(dp), parameter :: E_T_REFERENCE = -0.003058519729_dp      !! hartree
   real(dp), parameter :: G_CCSD_REFERENCE(3, 3) = reshape( &
                          [3.045203551763e-05_dp, -1.596972139389e-03_dp, -4.323768121502e-03_dp, &
                           -1.655919583870e-04_dp, 1.027849789737e-03_dp, 8.431456024283e-03_dp, &
                           1.351399228697e-04_dp, 5.691223496657e-04_dp, -4.107687902780e-03_dp], &
                          [3, 3])   !! hartree/bohr, (component, atom)
   real(dp), parameter :: G_CCSD_T_REFERENCE(3, 3) = reshape( &
                          [1.268146568431e-05_dp, -2.436175805659e-03_dp, -5.289185537997e-03_dp, &
                           -2.111892563630e-04_dp, 1.164630526188e-03_dp, 1.046507353717e-02_dp, &
                           1.985077906790e-04_dp, 1.271545279484e-03_dp, -5.175887999167e-03_dp], &
                          [3, 3])   !! hartree/bohr, (component, atom)

   ! The same water, density-fitted Hartree-Fock over cc-pvdz and
   ! cc-pvtz-jkfit, PySCF's `density_fit().TDHF()`: five RPA singlets. The CPU
   ! backend refuses a fitted reference, so there is nothing here to compare
   ! terco with but this.
   real(dp), parameter :: E_FITTED_REFERENCE = -76.026622913516_dp   !! hartree
   real(dp), parameter :: OMEGA_FITTED_REFERENCE(5) = &
                          [0.335536473494_dp, 0.400152854141_dp, 0.432245834121_dp, &
                           0.496842088591_dp, 0.549010342525_dp]   !! hartree
   real(dp), parameter :: F_FITTED_REFERENCE(5) = &
                          [2.889571391629e-02_dp, 1.693502234846e-07_dp, 1.020716706961e-01_dp, &
                           8.439485424107e-02_dp, 2.994006468288e-01_dp]

   ! The same water's cation, unrestricted Hartree-Fock in 6-31G*: PySCF's
   ! dipole in a field of 1e-3 and 2e-3 a.u., central differences,
   ! extrapolated. The CPU backend refuses an open shell. The two halves of the
   ! finite-field tensor agree with each other to 3e-7.
   real(dp), parameter :: ALPHA_CATION_REFERENCE(3, 3) = reshape( &
                          [2.664975516577_dp, 0.099914433144_dp, -0.024208423661_dp, &
                           0.099914433144_dp, 4.582776378801_dp, -0.077044278679_dp, &
                           -0.024208423661_dp, -0.077044278679_dp, 3.444160433889_dp], &
                          [3, 3])   !! Bohr^3

   ! The same cation, unrestricted Hartree-Fock in cc-pvdz: PySCF's `TDHF`,
   ! five RPA roots, over a reference its stability analysis finds stable.
   real(dp), parameter :: E_CATION_REFERENCE = -75.632014359456_dp   !! hartree
   real(dp), parameter :: OMEGA_CATION_REFERENCE(5) = &
                          [0.091939842612_dp, 0.253189560571_dp, 0.527955588803_dp, &
                           0.576482194680_dp, 0.597070250930_dp]   !! hartree
   real(dp), parameter :: F_CATION_REFERENCE(5) = &
                          [1.446862928293e-03_dp, 5.566312094153e-09_dp, 5.099948630407e-03_dp, &
                           7.546753142025e-03_dp, 2.833038842846e-02_dp]

contains

   subroutine collect_mqc_terco_backend_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("deck_spelling", test_deck_spelling), &
                  new_unittest("terco_is_its_own_backend", test_distinct_kind), &
                  new_unittest("unknown_name_refused", test_unknown_name), &
                  new_unittest("ri_mp2_gradient_is_the_derivative_of_its_energy", &
                               test_rimp2_gradient), &
                  new_unittest("double_hybrid_gradient_is_the_derivative_of_its_energy", &
                               test_double_hybrid_gradient), &
                  new_unittest("ri_mp2_and_double_hybrid_hessians_agree_with_the_cpu_path", &
                               test_rimp2_hessian), &
                  new_unittest("ri_mp2_gradient_out_of_scope_refused", &
                               test_rimp2_gradient_refused), &
                  new_unittest("ri_ccsd_gradient_matches_pyscf", test_ccsd_gradient), &
                  new_unittest("ri_ccsd_t_gradient_matches_pyscf", test_ccsd_t_gradient), &
                  new_unittest("ri_ccsd_t_gradient_at_the_default_tolerance", &
                               test_ccsd_t_gradient_defaults), &
                  new_unittest("ri_ccsd_t_gradient_is_the_energys_derivative", &
                               test_ccsd_t_gradient_differenced), &
                  new_unittest("ri_ccsd_gradient_out_of_scope_refused", &
                               test_ccsd_gradient_refused), &
                  new_unittest("correlated_never_yields_energy", test_correlated_refused), &
                  new_unittest("ghosted_rhf_agrees_with_the_cpu_path", test_ghosted_rhf_matches_cpu), &
                  new_unittest("ghosted_b3lyp_agrees_with_the_cpu_path", &
                               test_ghosted_b3lyp_matches_cpu), &
                  new_unittest("ghosted_continuum_never_yields_energy", &
                               test_ghosted_pcm_refused), &
                  new_unittest("missing_build_is_reported", test_missing_build), &
                  new_unittest("agrees_with_the_cpu_path", test_matches_cpu), &
                  new_unittest("wiberg_lowdin_agrees_with_the_cpu_path", &
                               test_wiberg_lowdin_matches_cpu), &
                  new_unittest("agrees_on_general_contraction", test_general_contraction), &
                  new_unittest("agrees_on_spherical_shells", test_spherical_matches_cpu), &
                  new_unittest("gradient_agrees_with_the_cpu_path", test_gradient_matches_cpu), &
                  new_unittest("fitted_energy_agrees_with_the_cpu_path", test_fitted_matches_cpu), &
                  new_unittest("excited_states_agree_with_the_cpu_path", &
                               test_excited_states_match_cpu), &
                  new_unittest("b3lyp_excited_states_agree_with_the_cpu_path", &
                               test_b3lyp_excited_states_match_cpu), &
                  new_unittest("fitted_excited_states_match_pyscf", test_fitted_excited_states), &
                  new_unittest("triplets_agree_with_the_cpu_path", test_triplets_match_cpu), &
                  new_unittest("open_shell_roots_agree_with_the_cpu_path", &
                               test_open_shell_roots_match_cpu), &
                  new_unittest("spin_flip_roots_agree_with_the_cpu_path", &
                               test_spin_flip_matches_cpu), &
                  new_unittest("excited_states_out_of_scope_refused", &
                               test_excited_states_refused), &
                  new_unittest("shieldings_agree_with_the_cpu_path", &
                               test_shieldings_match_cpu), &
                  new_unittest("shieldings_out_of_scope_refused", test_shieldings_refused), &
                  new_unittest("couplings_agree_with_the_cpu_path", test_couplings_match_cpu), &
                  new_unittest("couplings_out_of_scope_refused", test_couplings_refused), &
                  new_unittest("hessian_agrees_with_the_cpu_path", test_hessian_matches_cpu), &
                  new_unittest("raman_derivatives_agree_with_the_cpu_path", &
                               test_raman_matches_cpu), &
                  new_unittest("declined_hessian_is_not_a_failure", &
                               test_hessian_declined), &
                  new_unittest("raman_out_of_scope_refused", test_raman_refused), &
                  new_unittest("efp_agrees_with_the_cpu_path", test_efp_matches_cpu), &
                  new_unittest("polarizability_agrees_with_the_cpu_path", &
                               test_polarizability_matches_cpu), &
                  new_unittest("open_shell_polarizability_matches_pyscf", &
                               test_cation_polarizability), &
                  new_unittest("polarizability_out_of_scope_refused", &
                               test_polarizability_refused) &
                  ]
   end subroutine collect_mqc_terco_backend_tests

   subroutine test_deck_spelling(error)
      !! `backend: "terco"`, in whatever case the deck wrote it
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      integer :: kind

      call parse_backend_name("terco", kind, err)
      call check(error,.not. err%has_error(), "'terco' was refused as a backend name")
      if (allocated(error)) return
      call check(error, kind == BACKEND_TERCO, "'terco' did not parse to BACKEND_TERCO")
      if (allocated(error)) return

      call parse_backend_name("TERCO", kind, err)
      call check(error,.not. err%has_error(), "'TERCO' was refused; the parse is "// &
                 "meant to be case-insensitive")
      if (allocated(error)) return
      call check(error, kind == BACKEND_TERCO, "'TERCO' did not parse to BACKEND_TERCO")
   end subroutine test_deck_spelling

   subroutine test_distinct_kind(error)
      !! terco is not a spelling of one of the backends that already existed
      !!
      !! Worth stating: the kinds are plain integer parameters, and a duplicated
      !! value would send every terco deck to whichever branch the `select case`
      !! reached first, with no diagnostic anywhere.
      type(error_type), allocatable, intent(out) :: error

      call check(error, BACKEND_TERCO /= BACKEND_AUTO, "BACKEND_TERCO collides with BACKEND_AUTO")
      if (allocated(error)) return
      call check(error, BACKEND_TERCO /= BACKEND_CUEST, "BACKEND_TERCO collides with BACKEND_CUEST")
      if (allocated(error)) return
      call check(error, BACKEND_TERCO /= BACKEND_CZT, "BACKEND_TERCO collides with BACKEND_CZT")
   end subroutine test_distinct_kind

   subroutine test_unknown_name(error)
      !! Adding a name must not have opened the gate to any name
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      integer :: kind

      call parse_backend_name("tercoo", kind, err)
      call check(error, err%has_error(), "a misspelled backend name was accepted")
   end subroutine test_unknown_name

   subroutine rimp2_settings(settings)
      !! RI-MP2 over cc-pVDZ Hartree-Fock, the core frozen, converged for a gradient
      !!
      !! cc-pVDZ and not a Pople set with d functions: those are Cartesian in
      !! this repository's files and the fitting basis is spherical, which
      !! terco refuses together.
      type(cuest_scf_settings_t), intent(out) :: settings

      settings%basis_set = "cc-pvdz"
      settings%aux_basis_set = "cc-pvdz-rifit"
      settings%aux_basis_named = .true.
      settings%run_mp2 = .true.
      settings%corr_density_fitting = .true.
      settings%freeze_core = .true.
      settings%energy_tol = 1.0e-12_dp
      settings%grad_tol = 1.0e-10_dp
   end subroutine rimp2_settings

   subroutine test_rimp2_gradient(error)
      !! terco's RI-MP2 gradient, against its own energies and against the CPU path
      !!
      !! **Only runs where terco is linked.** Three checks, each of which a
      !! gradient short of its correlation part fails. Differences of the
      !! total energy, core frozen and not: the Hartree-Fock gradient alone is
      !! 1e-2 from them. The Hartree-Fock gradient itself, which has to
      !! differ from this one by far more than either is uncertain. And the
      !! CPU backend's gradient over a fitted reference, to 1e-8.
      !!
      !! The CPU backend's gradient over an exact reference is not the
      !! comparison: it fits the Z-vector operator by default, which leaves it
      !! 3e-6 from the derivative of the energy in this basis, where terco's
      !! is 2e-9 from it.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings, reference_only
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result, hartree_fock, cpu_result
      integer, parameter :: OXYGEN = 2, HYDROGEN = 1
      character(len=32) :: worst

      if (.not. terco_backend_available()) return

      call bent_water(fragment)
      call rimp2_settings(settings)
      call run_terco_scf(settings, fragment, result, want_gradient=.true.)
      call check(error, result%has_gradient, "terco returned no RI-MP2 gradient: "// &
                 result%error%get_message())
      if (allocated(error)) return
      call hold_to_differences(error, settings, fragment, result%gradient, 3, OXYGEN)
      if (allocated(error)) return
      call hold_to_differences(error, settings, fragment, result%gradient, 2, HYDROGEN)
      if (allocated(error)) return

      reference_only = settings
      reference_only%run_mp2 = .false.
      reference_only%corr_density_fitting = .false.
      call run_terco_scf(reference_only, fragment, hartree_fock, want_gradient=.true.)
      call check(error, hartree_fock%has_gradient, "terco returned no Hartree-Fock gradient")
      if (allocated(error)) return
      call check(error, maxval(abs(result%gradient - hartree_fock%gradient)) > 1.0e-3_dp, &
                 "the RI-MP2 gradient is the Hartree-Fock one: its correlation part is missing")
      if (allocated(error)) return

      settings%freeze_core = .false.
      call run_terco_scf(settings, fragment, result, want_gradient=.true.)
      call check(error, result%has_gradient, "terco returned no all-electron RI-MP2 "// &
                 "gradient: "//result%error%get_message())
      if (allocated(error)) return
      call hold_to_differences(error, settings, fragment, result%gradient, 3, OXYGEN)
      if (allocated(error)) return

      ! A fitted reference, where the two backends differentiate the same
      ! energy by the same operators.
      call rimp2_settings(settings)
      settings%density_fitting = .true.
      call run_terco_scf(settings, fragment, result, want_gradient=.true.)
      call check(error, result%has_gradient, "terco returned no RI-MP2 gradient over a "// &
                 "fitted reference: "//result%error%get_message())
      if (allocated(error)) return
      call run_czt_hf(settings, fragment, cpu_result, .true.)
      call check(error, cpu_result%has_gradient, "the CPU path returned no RI-MP2 gradient "// &
                 "over a fitted reference: "//cpu_result%error%get_message())
      if (allocated(error)) return
      call check(error, abs(result%energy%total() - cpu_result%energy%total()) < 1.0e-9_dp, &
                 "the two backends' RI-MP2 energies over a fitted reference differ")
      if (allocated(error)) return
      write (worst, "(es12.4)") maxval(abs(result%gradient - cpu_result%gradient))
      call check(error, maxval(abs(result%gradient - cpu_result%gradient)) < 1.0e-8_dp, &
                 "over a fitted reference the RI-MP2 gradient is "//trim(adjustl(worst))// &
                 " hartree/bohr from the CPU path's")
   end subroutine test_rimp2_gradient

   subroutine test_double_hybrid_gradient(error)
      !! terco's B2PLYP gradient against differences of its own energy
      !!
      !! **Only runs where terco is linked, with libxc.** The core is frozen,
      !! which the CPU backend's double-hybrid gradient refuses, so the energy
      !! is the reference. A functional's grid leaves the differences
      !! themselves good to about 1e-8: 1.5e-8 was measured on this component.
      !! The B3LYP-like part alone is 1e-3 from the whole.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result
      integer, parameter :: OXYGEN = 2

      if (.not. terco_backend_available()) return
      if (.not. xc_available()) return

      call bent_water(fragment)
      call rimp2_settings(settings)
      settings%run_mp2 = .false.
      settings%functional = "b2plyp"
      settings%grid_level = 4
      call run_terco_scf(settings, fragment, result, want_gradient=.true.)
      call check(error, result%has_gradient, "terco returned no B2PLYP gradient: "// &
                 result%error%get_message())
      if (allocated(error)) return
      call check(error, abs(result%energy%dh_pt2) > 1.0e-2_dp, &
                 "the B2PLYP energy has no perturbative term")
      if (allocated(error)) return
      call hold_to_differences(error, settings, fragment, result%gradient, 3, OXYGEN, &
                               tolerance=5.0e-8_dp)
   end subroutine test_double_hybrid_gradient

   subroutine test_rimp2_hessian(error)
      !! terco's analytic RI-MP2 and double-hybrid Hessians against the CPU backend's
      !!
      !! **Only runs where terco is linked.** RI-MP2 with the core frozen, and
      !! B2PLYP with every electron correlated, which is the double-hybrid
      !! Hessian the CPU backend has. Held to 1e-7 hartree/bohr^2, the bound
      !! the Hartree-Fock Hessians are pinned at in the validation manifest;
      !! 2e-9 and 4e-9 were measured. A Hessian terco declined and the caller
      !! differenced would be 7e-6 away and fail. No infrared intensities come with
      !! either: terco's dipole derivatives are the reference's, and a
      !! correlated Hessian printed with those would be half of one method
      !! and half of another.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings

      if (.not. terco_backend_available()) return

      call rimp2_settings(settings)
      call check_correlated_hessian(error, settings, "RI-MP2/cc-pVDZ")
      if (allocated(error)) return
      if (.not. xc_available()) return
      call rimp2_settings(settings)
      settings%run_mp2 = .false.
      settings%functional = "b2plyp"
      settings%grid_level = 3
      settings%freeze_core = .false.
      call check_correlated_hessian(error, settings, "B2PLYP/cc-pVDZ, all electrons")
   end subroutine test_rimp2_hessian

   subroutine check_correlated_hessian(error, settings, label)
      !! One correlated Hessian, every element, and nothing beside it that is not its own
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t), intent(in) :: settings
      character(len=*), intent(in) :: label

      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: terco_result, cpu_result
      character(len=32) :: worst

      call bent_water(fragment)
      call run_terco_scf(settings, fragment, terco_result, want_gradient=.true., &
                         want_hessian=.true.)
      call check(error, terco_result%has_hessian, "terco returned no Hessian, "//label// &
                 ": "//terco_result%error%get_message())
      if (allocated(error)) return
      call run_czt_hf(settings, fragment, cpu_result, .true., .true.)
      call check(error, cpu_result%has_hessian, "the CPU path returned no analytic "// &
                 "Hessian, "//label//": "//cpu_result%error%get_message())
      if (allocated(error)) return
      write (worst, "(es12.4)") maxval(abs(terco_result%hessian - cpu_result%hessian))
      call check(error, maxval(abs(terco_result%hessian - cpu_result%hessian)) < 1.0e-7_dp, &
                 "a Hessian element is "//trim(adjustl(worst))//" hartree/bohr^2 from the "// &
                 "CPU path's, "//label)
      if (allocated(error)) return
      call check(error,.not. terco_result%has_dipole_derivatives, &
                 "the reference's dipole derivatives came back beside a correlated "// &
                 "Hessian, "//label)
   end subroutine check_correlated_hessian

   subroutine test_rimp2_gradient_refused(error)
      !! What the RI-MP2 gradient does not cover on terco, each before the SCF and by name
      !!
      !! Each of these has an RI-MP2 energy and a Hartree-Fock gradient, so a
      !! missing check would answer with the two together: a gradient that is
      !! converged, plausible and not the energy's. Spin-component scaling is
      !! applied to the two parts on this side, and terco differentiates the
      !! unscaled energy it holds.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment

      call bent_water(fragment)
      call rimp2_settings(settings)
      settings%pcm%enabled = .true.
      settings%pcm%dielectric = 78.3553_dp
      call expect_refusal(error, settings, fragment, "keywords.pcm")
      if (allocated(error)) return

      call rimp2_settings(settings)
      settings%unrestricted = .true.
      call expect_refusal(error, settings, fragment, "unrestricted")
      if (allocated(error)) return

      call rimp2_settings(settings)
      settings%scs_ss = 1.0_dp/3.0_dp
      settings%scs_os = 1.2_dp
      call expect_refusal(error, settings, fragment, "spin-component scaling")
      if (allocated(error)) return

      call rimp2_settings(settings)
      settings%n_frozen_core = 5
      call expect_refusal(error, settings, fragment, "every occupied orbital frozen")
   end subroutine test_rimp2_gradient_refused

   subroutine test_ccsd_gradient(error)
      !! The RI-CCSD energy and gradient against PySCF
      type(error_type), allocatable, intent(out) :: error

      call check_cc_against_pyscf(error, .false., G_CCSD_REFERENCE)
   end subroutine test_ccsd_gradient

   subroutine test_ccsd_t_gradient(error)
      !! The RI-CCSD(T) energy and gradient against PySCF
      type(error_type), allocatable, intent(out) :: error

      call check_cc_against_pyscf(error, .true., G_CCSD_T_REFERENCE)
   end subroutine test_ccsd_t_gradient

   subroutine check_cc_against_pyscf(error, triples, reference)
      !! One tightly converged run: each part of the energy, and every
      !! component of the gradient
      !!
      !! **Only runs where terco is linked.** The energy and the gradient come
      !! from one call and are both checked, because the failure to fear is a
      !! right energy beside another method's gradient: the Hartree-Fock
      !! gradient is 1e-2 from either reference.
      type(error_type), allocatable, intent(out) :: error
      logical, intent(in) :: triples
      real(dp), intent(in) :: reference(3, 3)

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result
      real(dp) :: e_triples
      character(len=32) :: worst

      if (.not. terco_backend_available()) return

      call bent_water(fragment)
      call coupled_cluster_settings(settings, triples)
      call run_terco_scf(settings, fragment, result, want_gradient=.true.)
      call check(error,.not. result%has_error, "terco refused an RI-CCSD gradient: "// &
                 result%error%get_message())
      if (allocated(error)) return
      call check(error, result%has_gradient .and. result%has_energy, &
                 "terco returned no gradient, or no energy beside it")
      if (allocated(error)) return

      e_triples = merge(E_T_REFERENCE, 0.0_dp, triples)
      call check(error, abs(result%energy%scf - E_SCF_REFERENCE) < 1.0e-9_dp, &
                 "the reference energy is not PySCF's")
      if (allocated(error)) return
      call check(error, abs(result%energy%cc%singles + result%energy%cc%doubles &
                            - E_CCSD_REFERENCE) < 1.0e-9_dp, &
                 "the RI-CCSD correlation energy is not PySCF's")
      if (allocated(error)) return
      call check(error, abs(result%energy%cc%triples - e_triples) < 1.0e-9_dp, &
                 "the (T) energy is not PySCF's")
      if (allocated(error)) return

      call check(error, all(shape(result%gradient) == [3, 3]), &
                 "the gradient is not (3, n_atoms)")
      if (allocated(error)) return
      write (worst, "(es12.4)") maxval(abs(result%gradient - reference))
      call check(error, maxval(abs(result%gradient - reference)) < 5.0e-9_dp, &
                 "the gradient is "//trim(adjustl(worst))//" hartree/bohr from PySCF's")
   end subroutine check_cc_against_pyscf

   subroutine test_ccsd_t_gradient_defaults(error)
      !! The gradient a deck gets when it names no keywords.cc.tolerance
      !!
      !! **Only runs where terco is linked.** An energy is second order in the
      !! amplitudes' error and a gradient first, so the driver converges them
      !! further for a gradient: 9e-11 from PySCF here, and 2e-9 at the
      !! thresholds an energy gets.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result
      character(len=32) :: worst

      if (.not. terco_backend_available()) return

      call bent_water(fragment)
      call coupled_cluster_settings(settings, .true.)
      settings%cc_tolerance = 1.0e-8_dp
      call run_terco_scf(settings, fragment, result, want_gradient=.true.)
      call check(error, result%has_gradient, "terco returned no gradient")
      if (allocated(error)) return
      write (worst, "(es12.4)") maxval(abs(result%gradient - G_CCSD_T_REFERENCE))
      call check(error, maxval(abs(result%gradient - G_CCSD_T_REFERENCE)) < 1.0e-9_dp, &
                 "at the default tolerance the gradient is "//trim(adjustl(worst))// &
                 " hartree/bohr from PySCF's")
   end subroutine test_ccsd_t_gradient_defaults

   subroutine test_ccsd_t_gradient_differenced(error)
      !! The gradient against this backend's own energies
      !!
      !! **Only runs where terco is linked.** No reference data: the gradient
      !! is the derivative of the total the same settings report, at a charge
      !! and a frozen core the PySCF cases do not have. Hydroxide in the basis
      !! of a ghosted proton, so one of the forces is on a centre with no
      !! nucleus.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result
      integer, parameter :: OXYGEN = 2, GHOST = 3

      if (.not. terco_backend_available()) return

      call bent_water(fragment)
      fragment%charge = -1
      fragment%is_ghost = [.false., .false., .true.]
      call coupled_cluster_settings(settings, .true.)
      settings%basis_set = "6-31g"
      settings%freeze_core = .false.

      call run_terco_scf(settings, fragment, result, want_gradient=.true.)
      call check(error, result%has_gradient, "terco returned no gradient for hydroxide: "// &
                 result%error%get_message())
      if (allocated(error)) return
      call hold_to_differences(error, settings, fragment, result%gradient, 3, OXYGEN)
      if (allocated(error)) return
      call hold_to_differences(error, settings, fragment, result%gradient, 2, GHOST)
   end subroutine test_ccsd_t_gradient_differenced

   subroutine hold_to_differences(error, settings, fragment, gradient, axis, atom, tolerance)
      !! One component against central differences of the total energy,
      !! extrapolated from two steps: a plain one is 3e-7 off on a stiff bond
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      real(dp), intent(in) :: gradient(:, :)
      integer, intent(in) :: axis, atom
      real(dp), intent(in), optional :: tolerance
         !! hartree/bohr; 1e-8 when absent, which the differences are good to
         !! without a functional's grid under them

      type(physical_fragment_t) :: moved
      type(calculation_result_t) :: displaced
      real(dp), parameter :: STEPS(2) = [2.0e-3_dp, 4.0e-3_dp]   ! bohr
      real(dp) :: slope(2), energies(2)
      real(dp) :: derivative, bound
      integer :: i, j
      character(len=32) :: worst

      do i = 1, 2
         do j = 1, 2
            moved = fragment
            moved%coordinates(axis, atom) = moved%coordinates(axis, atom) + (3 - 2*j)*STEPS(i)
            call run_terco_scf(settings, moved, displaced)
            call check(error, displaced%has_energy, "terco returned no displaced energy")
            if (allocated(error)) return
            energies(j) = displaced%energy%total()
         end do
         slope(i) = (energies(1) - energies(2))/(2.0_dp*STEPS(i))
      end do
      derivative = (4.0_dp*slope(1) - slope(2))/3.0_dp
      bound = 1.0e-8_dp
      if (present(tolerance)) bound = tolerance
      write (worst, "(es12.4)") abs(gradient(axis, atom) - derivative)
      call check(error, abs(gradient(axis, atom) - derivative) < bound, &
                 "the gradient is "//trim(adjustl(worst))//" hartree/bohr from the "// &
                 "derivative of the energy")
   end subroutine hold_to_differences

   subroutine test_ccsd_gradient_refused(error)
      !! What the coupled-cluster gradient does not cover, each by name
      !!
      !! Every one of these has an RI-CCSD energy or a Hartree-Fock gradient,
      !! so a missing check would answer with one of them. The names are
      !! checked where terco is linked; a stub build refuses everything.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment

      call bent_water(fragment)
      call coupled_cluster_settings(settings, .true.)
      settings%pcm%enabled = .true.
      settings%pcm%dielectric = 78.3553_dp
      call expect_refusal(error, settings, fragment, "keywords.pcm")
      if (allocated(error)) return

      call coupled_cluster_settings(settings, .true.)
      settings%density_fitting = .true.
      call expect_refusal(error, settings, fragment, "density_fitting")
      if (allocated(error)) return

      call coupled_cluster_settings(settings, .false.)
      settings%unrestricted = .true.
      call expect_refusal(error, settings, fragment, "unrestricted")
      if (allocated(error)) return

      call coupled_cluster_settings(settings, .false.)
      settings%n_frozen_core = 5
      call expect_refusal(error, settings, fragment, "every occupied orbital frozen")
      if (allocated(error)) return

      call coupled_cluster_settings(settings, .false.)
      settings%corr_density_fitting = .false.
      call expect_refusal(error, settings, fragment, "ri-ccsd")
   end subroutine test_ccsd_gradient_refused

   subroutine expect_refusal(error, settings, fragment, word)
      !! A gradient request that must come back with an error naming `word`,
      !! no energy and no gradient
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      character(len=*), intent(in) :: word

      type(calculation_result_t) :: result

      call run_terco_scf(settings, fragment, result, want_gradient=.true.)
      call check(error, result%has_error, "a correlated gradient was not refused: "//word)
      if (allocated(error)) return
      call check(error,.not. result%has_energy .and. .not. allocated(result%gradient), &
                 "a refused gradient still reported an energy or a gradient: "//word)
      if (allocated(error)) return
      if (.not. terco_backend_available()) return
      call check(error, index(result%error%get_message(), word) > 0, &
                 "the refusal does not name '"//word//"': "//result%error%get_message())
   end subroutine expect_refusal

   subroutine coupled_cluster_settings(settings, triples)
      !! RI-CCSD or RI-CCSD(T) over cc-pVDZ, one frozen orbital in water,
      !! converged far enough to compare with a reference
      type(cuest_scf_settings_t), intent(out) :: settings
      logical, intent(in) :: triples

      settings%basis_set = "cc-pvdz"
      settings%aux_basis_set = "cc-pvdz-rifit"
      settings%aux_basis_named = .true.
      settings%run_cc = .true.
      settings%cc_triples = triples
      settings%corr_density_fitting = .true.
      settings%freeze_core = .true.
      settings%energy_tol = 1.0e-12_dp
      settings%grad_tol = 1.0e-10_dp
      settings%cc_tolerance = 1.0e-12_dp
   end subroutine coupled_cluster_settings

   subroutine test_correlated_refused(error)
      !! Exact MP2 has no terco implementation
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result

      call water(fragment)
      settings%basis_set = "sto-3g"
      settings%run_mp2 = .true.

      call run_terco_scf(settings, fragment, result)

      call check(error, result%has_error, "asking terco for MP2 did not set an error")
      if (allocated(error)) return
      call check(error,.not. result%has_energy, "a refused MP2 still reported an energy")
   end subroutine test_correlated_refused

   subroutine test_ghosted_rhf_matches_cpu(error)
      !! A monomer in the dimer's basis, Hartree-Fock, against the CPU ghosts
      !!
      !! **Only runs where terco is linked.** The CPU backend's ghost path is
      !! the reference: it zeroes a ghost's charge and keeps its basis. The
      !! failure this guards against is the one terco had before it took
      !! elements apart from charges, a ghost reaching it as a full nucleus, so
      !! the monomer in the dimer's basis came back as the whole dimer.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings

      if (.not. terco_backend_available()) return

      settings%basis_set = "cc-pvdz"
      settings%energy_tol = 1.0e-10_dp
      settings%density_tol = 1.0e-8_dp
      call check_ghosted_against_cpu(error, settings, "RHF")
   end subroutine test_ghosted_rhf_matches_cpu

   subroutine test_ghosted_b3lyp_matches_cpu(error)
      !! The same, Kohn-Sham, so the ghosts' grid points are checked too
      !!
      !! **Only runs where terco is linked.** A ghost keeps its grid points and
      !! its Becke size, which terco reads from the element; a ghost dropped
      !! from the grid would integrate the ghost basis functions' density
      !! wrongly and show up here and not in the Hartree-Fock case.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings

      if (.not. terco_backend_available()) return

      settings%basis_set = "cc-pvdz"
      settings%functional = "b3lyp"
      settings%grid_level = 3
      settings%energy_tol = 1.0e-10_dp
      settings%density_tol = 1.0e-8_dp
      call check_ghosted_against_cpu(error, settings, "B3LYP")
   end subroutine test_ghosted_b3lyp_matches_cpu

   subroutine test_ghosted_pcm_refused(error)
      !! A ghosted fragment under a continuum is refused, not answered
      !!
      !! The CPU backend gives a ghost centre a cavity sphere and terco gives
      !! it none, so the two would return different counterpoise corrections
      !! for the same deck. True in a stub build too, which refuses everything.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: monomer, fragment
      type(calculation_result_t) :: result

      call water(monomer)
      call ghosted_water_dimer(monomer, fragment)
      settings%basis_set = "sto-3g"
      settings%pcm%enabled = .true.

      call run_terco_scf(settings, fragment, result)

      call check(error, result%has_error, "a ghosted fragment under a continuum "// &
                 "reached terco without an error")
      if (allocated(error)) return
      call check(error,.not. result%has_energy, "a refused ghosted continuum run "// &
                 "still reported an energy")
      if (allocated(error)) return
      if (.not. terco_backend_available()) return
      call check(error, index(result%error%get_message(), "cavity") > 0, &
                 "the refusal does not say the cavity is the reason: "// &
                 result%error%get_message())
   end subroutine test_ghosted_pcm_refused

   subroutine check_ghosted_against_cpu(error, settings, label)
      !! Water in a water dimer's basis on terco and on the CPU, to 1e-8 Eh
      !!
      !! Also checks the ghosted energy sits near the bare monomer's, below it
      !! by a basis-set superposition error of millihartree. A ghost taken as a
      !! nucleus would put it some seventy hartree away.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t), intent(in) :: settings
      character(len=*), intent(in) :: label

      type(physical_fragment_t) :: monomer, fragment
      type(calculation_result_t) :: terco_result, cpu_result, bare_result
      real(dp) :: bsse

      call water(monomer)
      call ghosted_water_dimer(monomer, fragment)

      call run_terco_scf(settings, fragment, terco_result)
      call check(error, terco_result%has_energy, "terco returned no energy for a ghosted "// &
                 "water, "//label//": "//terco_result%error%get_message())
      if (allocated(error)) return
      call run_czt_hf(settings, fragment, cpu_result)
      call check(error, cpu_result%has_energy, "the CPU path returned no energy for a "// &
                 "ghosted water, "//label)
      if (allocated(error)) return
      ! 1e-8 is the convergence both were asked for, as in `test_matches_cpu`.
      call check(error, abs(terco_result%energy%scf - cpu_result%energy%scf) < 1.0e-8_dp, &
                 "terco and the CPU path disagree on a ghosted water, "//label)
      if (allocated(error)) return

      call run_czt_hf(settings, monomer, bare_result)
      call check(error, bare_result%has_energy, "the CPU path returned no energy for "// &
                 "the bare water, "//label)
      if (allocated(error)) return
      bsse = bare_result%energy%scf - terco_result%energy%scf
      call check(error, bsse > 0.0_dp .and. bsse < 1.0e-2_dp, &
                 "the ghosts on terco should lower the monomer by a small basis-set "// &
                 "superposition error, "//label)
   end subroutine check_ghosted_against_cpu

   subroutine ghosted_water_dimer(monomer, fragment)
      !! `monomer` with a second, ghosted copy of itself 5.5 bohr along z
      !!
      !! What VMFC builds for a monomer in a dimer's basis: the real atoms
      !! first, the partner's atoms marked ghost, the electron count the real
      !! atoms' alone.
      type(physical_fragment_t), intent(in) :: monomer
      type(physical_fragment_t), intent(out) :: fragment

      fragment%n_atoms = 2*monomer%n_atoms
      fragment%charge = monomer%charge
      fragment%multiplicity = monomer%multiplicity
      fragment%nelec = monomer%nelec
      fragment%n_caps = 0
      fragment%element_numbers = [monomer%element_numbers, monomer%element_numbers]
      allocate (fragment%coordinates(3, fragment%n_atoms))
      fragment%coordinates(:, 1:monomer%n_atoms) = monomer%coordinates
      fragment%coordinates(:, monomer%n_atoms + 1:) = monomer%coordinates
      fragment%coordinates(3, monomer%n_atoms + 1:) = &
         fragment%coordinates(3, monomer%n_atoms + 1:) + 5.5_dp
      allocate (fragment%is_ghost(fragment%n_atoms))
      fragment%is_ghost = .false.
      fragment%is_ghost(monomer%n_atoms + 1:) = .true.
   end subroutine ghosted_water_dimer

   subroutine test_missing_build(error)
      !! On a build without terco, a terco deck is told so rather than ignored
      !!
      !! Skipped rather than inverted when the library IS linked: there is no
      !! missing build to report, and asserting the opposite would only be
      !! asserting that this build is the one it is.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result

      if (terco_backend_available()) return

      call water(fragment)
      settings%basis_set = "sto-3g"

      call run_terco_scf(settings, fragment, result)

      call check(error, result%has_error, &
                 "a terco deck on a build without terco reported no error")
      if (allocated(error)) return
      call check(error,.not. result%has_energy, &
                 "a build without terco still reported an energy")
      if (allocated(error)) return
      call check(error, index(result%error%get_message(), "MQC_ENABLE_TERCO") > 0, &
                 "the refusal does not say how to build the backend in")
   end subroutine test_missing_build

   subroutine test_matches_cpu(error)
      !! terco and the CPU path must answer the same number for the same basis
      !!
      !! **Only runs where terco is linked**, which is nowhere in CI. It is here
      !! rather than in `validation/` because it is the one check that says the
      !! adapter marshals correctly -- every other test in this file constrains
      !! the refusals, and a basis handed over with a transposed array or a
      !! dropped contraction would pass all of them.
      !!
      !! Hartree-Fock on purpose: no quadrature, so a disagreement is the
      !! marshalling and not a difference in grid pruning between two codes that
      !! happen to share a grid implementation. 6-31G is segmented, which the
      !! driver requires, and stops at p so the Cartesian/spherical question
      !! does not arise either.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: terco_result, cpu_result

      if (.not. terco_backend_available()) return

      call water(fragment)
      settings%basis_set = "6-31g"
      settings%energy_tol = 1.0e-10_dp
      settings%density_tol = 1.0e-8_dp

      call run_terco_scf(settings, fragment, terco_result)
      call check(error, terco_result%has_energy, "terco returned no energy for water/6-31G")
      if (allocated(error)) return

      call run_czt_hf(settings, fragment, cpu_result)
      call check(error, cpu_result%has_energy, "the CPU path returned no energy for water/6-31G")
      if (allocated(error)) return

      ! 1e-8 is the convergence both were asked for, not a fitted bound: the two
      ! solve the same equations to that threshold, so anything larger is a
      ! different Hamiltonian rather than a different iterate.
      call check(error, abs(terco_result%energy%scf - cpu_result%energy%scf) < 1.0e-8_dp, &
                 "terco and the CPU path disagree on water/6-31G Hartree-Fock")
   end subroutine test_matches_cpu

   subroutine test_wiberg_lowdin_matches_cpu(error)
      !! 'wiberg_lowdin' bond orders from terco's density are the CPU path's
      !!
      !! **Only runs where terco is linked.** The driver once handled 'mayer'
      !! alone and answered any other scheme with a warning and no orders, so
      !! the check is first that there are orders at all, then that they
      !! agree. Both densities are converged to 1e-8; the orders are quadratic
      !! in them, so 1e-6 is a bound with room, not a fit.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: terco_result, cpu_result

      if (.not. terco_backend_available()) return

      call water(fragment)
      settings%basis_set = "6-31g"
      settings%energy_tol = 1.0e-10_dp
      settings%density_tol = 1.0e-8_dp
      settings%bond_order_scheme = "wiberg_lowdin"

      call run_terco_scf(settings, fragment, terco_result)
      call check(error, terco_result%has_bond_orders, &
                 "terco returned no 'wiberg_lowdin' bond orders for water/6-31G")
      if (allocated(error)) return
      call check(error, trim(terco_result%bond_order_scheme) == "wiberg_lowdin", &
                 "terco labelled its bond orders '"//trim(terco_result%bond_order_scheme)//"'")
      if (allocated(error)) return

      call run_czt_hf(settings, fragment, cpu_result)
      call check(error, cpu_result%has_bond_orders, &
                 "the CPU path returned no 'wiberg_lowdin' bond orders for water/6-31G")
      if (allocated(error)) return
      call check(error, maxval(abs(terco_result%bond_orders - cpu_result%bond_orders)) &
                 < 1.0e-6_dp, "terco and the CPU path disagree on the Wiberg indices of water")
   end subroutine test_wiberg_lowdin_matches_cpu

   subroutine test_general_contraction(error)
      !! cc-pVDZ, whose s space is one shell carrying three contracted functions
      !!
      !! terco has no `NCTR_OF`, so the driver splits each column into its own
      !! shell before handing the basis over. The failure that guards against is
      !! silent: terco would otherwise build one function per shell from the
      !! first column, run a perfectly convergent SCF over a smaller basis, and
      !! report the energy as the deck's own.
      !!
      !! Cartesian because terco reads every shell that way and cc-pVDZ has d
      !! functions -- six against five is a different basis, and the driver
      !! refuses that mismatch rather than papering over it.
      !!
      !! **Only runs where terco is linked.**
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: terco_result, cpu_result

      if (.not. terco_backend_available()) return

      call water(fragment)
      settings%basis_set = "cc-pvdz"
      settings%cartesian = .true.
      settings%energy_tol = 1.0e-10_dp
      settings%density_tol = 1.0e-8_dp

      call run_terco_scf(settings, fragment, terco_result)
      call check(error, terco_result%has_energy, "terco returned no energy for water/cc-pVDZ")
      if (allocated(error)) return

      call run_czt_hf(settings, fragment, cpu_result)
      call check(error, cpu_result%has_energy, "the CPU path returned no energy for water/cc-pVDZ")
      if (allocated(error)) return

      call check(error, abs(terco_result%energy%scf - cpu_result%energy%scf) < 1.0e-8_dp, &
                 "terco and the CPU path disagree on water/cc-pVDZ -- a dropped "// &
                 "contraction column would show up exactly here")
   end subroutine test_general_contraction

   subroutine test_spherical_matches_cpu(error)
      !! cc-pVDZ with five d functions, handed to terco spherical
      !!
      !! **Only runs where terco is linked.** A spherical shell read as
      !! Cartesian is a larger basis and a lower energy, converged and silent.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: terco_result, cpu_result

      if (.not. terco_backend_available()) return

      call water(fragment)
      settings%basis_set = "cc-pvdz"
      settings%energy_tol = 1.0e-10_dp
      settings%density_tol = 1.0e-8_dp

      call run_terco_scf(settings, fragment, terco_result)
      call check(error, terco_result%has_energy, "terco returned no spherical cc-pVDZ energy")
      if (allocated(error)) return

      call run_czt_hf(settings, fragment, cpu_result)
      call check(error, cpu_result%has_energy, "the CPU path returned no spherical energy")
      if (allocated(error)) return

      call check(error, abs(terco_result%energy%scf - cpu_result%energy%scf) < 1.0e-8_dp, &
                 "terco and the CPU path disagree on spherical water/cc-pVDZ")
   end subroutine test_spherical_matches_cpu

   subroutine test_gradient_matches_cpu(error)
      !! terco's analytic Hartree-Fock gradient against the CPU path's
      !!
      !! **Only runs where terco is linked.** The two converge the same
      !! equations, so their gradients agree to the convergence asked for;
      !! measured 1e-10 on ammonia/6-31G*.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: terco_result, cpu_result

      if (.not. terco_backend_available()) return

      call water(fragment)
      settings%basis_set = "6-31g"
      settings%energy_tol = 1.0e-10_dp
      settings%density_tol = 1.0e-8_dp

      call run_terco_scf(settings, fragment, terco_result, want_gradient=.true.)
      call check(error, terco_result%has_gradient, "terco returned no gradient for water/6-31G")
      if (allocated(error)) return

      call run_czt_hf(settings, fragment, cpu_result, want_gradient=.true.)
      call check(error, cpu_result%has_gradient, "the CPU path returned no gradient for water/6-31G")
      if (allocated(error)) return

      call check(error, maxval(abs(terco_result%gradient - cpu_result%gradient)) < 1.0e-7_dp, &
                 "terco and the CPU path disagree on the water/6-31G Hartree-Fock gradient")
   end subroutine test_gradient_matches_cpu

   subroutine test_fitted_matches_cpu(error)
      !! Density-fitted Hartree-Fock on both, over the same auxiliary basis
      !!
      !! **Only runs where terco is linked.** terco reads the fitting basis from
      !! its Basis Set Exchange file and mqc from the same file, so a fit that
      !! reached the device with a different basis shows up here.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: terco_result, cpu_result
      character(len=96) :: line

      if (.not. terco_backend_available()) return

      ! Spherical: def2-universal-jkfit carries d functions and above, so a
      ! fitting basis that reached the device Cartesian would show up here.
      call water(fragment)
      settings%basis_set = "6-31g"
      settings%density_fitting = .true.
      settings%aux_basis_set = "def2-universal-jkfit"
      settings%aux_basis_named = .true.
      settings%energy_tol = 1.0e-10_dp
      settings%density_tol = 1.0e-8_dp

      call run_terco_scf(settings, fragment, terco_result)
      call check(error, terco_result%has_energy, "terco returned no fitted energy")
      if (allocated(error)) return

      call run_czt_hf(settings, fragment, cpu_result)
      call check(error, cpu_result%has_energy, "the CPU path returned no fitted energy")
      if (allocated(error)) return

      write (line, "(2(a,f20.12))") " terco ", terco_result%energy%scf, " cpu ", &
         cpu_result%energy%scf
      call check(error, abs(terco_result%energy%scf - cpu_result%energy%scf) < 1.0e-8_dp, &
                 "terco and the CPU path disagree on fitted water/6-31G Hartree-Fock:"// &
                 trim(line))
   end subroutine test_fitted_matches_cpu

   subroutine test_excited_states_match_cpu(error)
      !! TDA and RPA singlets over Hartree-Fock, root by root
      !!
      !! **Only runs where terco is linked.** Spherical d shells and a
      !! generally contracted basis on a molecule with no symmetry.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment

      if (.not. terco_backend_available()) return

      call bent_water(fragment)
      call excited_settings(settings, "tda")
      call check_roots_against_cpu(error, settings, fragment, 5.0e-9_dp, "singlet", "TDA")
      if (allocated(error)) return
      call excited_settings(settings, "rpa")
      call check_roots_against_cpu(error, settings, fragment, 5.0e-9_dp, "singlet", "RPA")
   end subroutine test_excited_states_match_cpu

   subroutine test_b3lyp_excited_states_match_cpu(error)
      !! The same under B3LYP, for the exchange-correlation kernel
      !!
      !! **Only runs where terco is linked**, and the CPU side has libxc.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment

      if (.not. terco_backend_available() .or. .not. xc_available()) return

      call bent_water(fragment)
      call excited_settings(settings, "tda")
      settings%functional = "b3lyp"
      settings%grid_level = 3
      call check_roots_against_cpu(error, settings, fragment, 1.0e-7_dp, "singlet", "B3LYP TDA")
      if (allocated(error)) return
      settings%excited%method = "rpa"
      call check_roots_against_cpu(error, settings, fragment, 1.0e-7_dp, "singlet", "B3LYP RPA")
   end subroutine test_b3lyp_excited_states_match_cpu

   subroutine check_roots_against_cpu(error, settings, fragment, tolerance, manifold, label)
      !! Energies, spins, strengths and transition dipoles of every root, and
      !! that what terco does not compute is absent rather than zero
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      real(dp), intent(in) :: tolerance   !! On an excitation energy, hartree
      character(len=*), intent(in) :: manifold
         !! What the roots must be labelled: `singlet`, `triplet`, `both` or
         !! `unrestricted`
      character(len=*), intent(in) :: label

      type(calculation_result_t) :: terco_result, cpu_result
      integer :: k
      character(len=32) :: worst
      logical :: labelled

      call run_terco_scf(settings, fragment, terco_result)
      call check(error, terco_result%has_excited_states, "terco returned no roots, "// &
                 label//": "//terco_result%error%get_message())
      if (allocated(error)) return
      call run_czt_hf(settings, fragment, cpu_result)
      call check(error, cpu_result%has_excited_states, "the CPU path returned no roots, "// &
                 label//": "//cpu_result%error%get_message())
      if (allocated(error)) return

      call check(error, size(terco_result%excitation_energies) == &
                 size(cpu_result%excitation_energies), "not the same number of roots, "//label)
      if (allocated(error)) return
      write (worst, "(es12.4)") maxval(abs(terco_result%excitation_energies &
                                           - cpu_result%excitation_energies))
      call check(error, maxval(abs(terco_result%excitation_energies &
                                   - cpu_result%excitation_energies)) < tolerance, &
                 "an excitation energy is "//trim(adjustl(worst))//" hartree from the CPU "// &
                 "path's, "//label)
      if (allocated(error)) return
      call check(error, maxval(abs(terco_result%excited_total_energies &
                                   - cpu_result%excited_total_energies)) < 1.0e-7_dp, &
                 "an excited state's total energy is not the CPU path's, "//label)
      if (allocated(error)) return
      write (worst, "(es12.4)") maxval(abs(terco_result%oscillator_strengths &
                                           - cpu_result%oscillator_strengths))
      call check(error, maxval(abs(terco_result%oscillator_strengths &
                                   - cpu_result%oscillator_strengths)) < 1.0e-6_dp, &
                 "an oscillator strength is "//trim(adjustl(worst))//" from the CPU "// &
                 "path's, "//label)
      if (allocated(error)) return

      ! A root's phase is arbitrary, so each dipole is compared up to one sign.
      do k = 1, size(terco_result%excitation_energies)
         call check(error, min(maxval(abs(terco_result%transition_dipoles(:, k) &
                                          - cpu_result%transition_dipoles(:, k))), &
                               maxval(abs(terco_result%transition_dipoles(:, k) &
                                          + cpu_result%transition_dipoles(:, k)))) < 1.0e-5_dp, &
                    "a transition dipole is not the CPU path's, "//label)
         if (allocated(error)) return
      end do
      ! A list of both manifolds is ordered by energy, so the spins have to
      ! interleave the way the CPU path's do.
      call check(error, all(terco_result%state_spin == cpu_result%state_spin), &
                 "a root does not carry the spin the CPU path gives it, "//label)
      if (allocated(error)) return
      select case (manifold)
      case ("singlet")
         labelled = all(terco_result%state_spin == STATE_SPIN_SINGLET)
      case ("triplet")
         labelled = all(terco_result%state_spin == STATE_SPIN_TRIPLET)
      case ("both")
         labelled = count(terco_result%state_spin == STATE_SPIN_SINGLET) == &
            settings%excited%n_states .and. &
            count(terco_result%state_spin == STATE_SPIN_TRIPLET) == &
            settings%excited%n_states
      case default
         labelled = all(terco_result%state_spin == STATE_SPIN_UNRESTRICTED)
      end select
      call check(error, labelled, "the roots are not labelled "//manifold//", "//label)
      if (allocated(error)) return
      call check(error,.not. allocated(terco_result%oscillator_strengths_velocity) .and. &
                 .not. allocated(terco_result%transition_velocities) .and. &
                 .not. allocated(terco_result%nto_leading_weight), &
                 "terco has no velocity gauge and no NTO weights, and the result claims them")
   end subroutine check_roots_against_cpu

   subroutine test_fitted_excited_states(error)
      !! RPA over a density-fitted reference, against PySCF
      !!
      !! **Only runs where terco is linked.** The exact-integral roots are 1e-4
      !! away, so an unfitted response on the fitted reference fails.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result
      character(len=32) :: worst

      if (.not. terco_backend_available()) return

      call bent_water(fragment)
      call excited_settings(settings, "rpa")
      settings%density_fitting = .true.
      settings%aux_basis_set = "cc-pvtz-jkfit"
      settings%aux_basis_named = .true.
      call run_terco_scf(settings, fragment, result)
      call check(error, result%has_excited_states, "terco returned no fitted roots: "// &
                 result%error%get_message())
      if (allocated(error)) return
      call check(error, abs(result%energy%scf - E_FITTED_REFERENCE) < 1.0e-9_dp, &
                 "the fitted reference energy is not PySCF's")
      if (allocated(error)) return
      write (worst, "(es12.4)") maxval(abs(result%excitation_energies - OMEGA_FITTED_REFERENCE))
      call check(error, maxval(abs(result%excitation_energies - OMEGA_FITTED_REFERENCE)) &
                 < 5.0e-9_dp, "a fitted excitation energy is "//trim(adjustl(worst))// &
                 " hartree from PySCF's")
      if (allocated(error)) return
      call check(error, maxval(abs(result%oscillator_strengths - F_FITTED_REFERENCE)) &
                 < 1.0e-6_dp, "a fitted oscillator strength is not PySCF's")
   end subroutine test_fitted_excited_states

   subroutine test_excited_states_refused(error)
      !! Every excited-state request terco cannot answer, each by name
      !!
      !! All of them have an SCF energy, so a missing check would report the
      !! ground state, or a spectrum from an operator with a term missing.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      character(len=6), parameter :: FUNCTIONALS(3) = ["wb97x ", "tpss  ", "b2plyp"]
      character(len=15), parameter :: WORDS(3) = ["range-separated", "meta-GGA       ", &
                                                  "double hybrid  "]
      integer :: k

      call bent_water(fragment)
      call excited_settings(settings, "tda")
      settings%excited%spin_orbit = "somf"
      call expect_property_refusal(error, settings, fragment, "spin_orbit")
      if (allocated(error)) return

      ! An open shell has one spectrum and no manifolds to choose between.
      call excited_settings(settings, "rpa")
      settings%unrestricted = .true.
      settings%excited%spin = "triplet"
      settings%excited%spin_set = .true.
      call expect_property_refusal(error, settings, fragment, "not spin eigenstates")
      if (allocated(error)) return

      call excited_settings(settings, "rpa")
      settings%pcm%enabled = .true.
      settings%pcm%dielectric = 78.3553_dp
      call expect_property_refusal(error, settings, fragment, "keywords.pcm")
      if (allocated(error)) return

      call excited_settings(settings, "rpa")
      settings%run_mp2 = .true.
      settings%corr_density_fitting = .true.
      settings%aux_basis_set = "cc-pvdz-rifit"
      settings%aux_basis_named = .true.
      call expect_property_refusal(error, settings, fragment, "correlated")
      if (allocated(error)) return

      ! terco's own refusals, whose words are its own.
      do k = 1, size(FUNCTIONALS)
         call excited_settings(settings, "rpa")
         settings%functional = FUNCTIONALS(k)
         settings%grid_level = 3
         settings%aux_basis_set = "cc-pvdz-rifit"
         settings%aux_basis_named = .true.
         call expect_property_refusal(error, settings, fragment, trim(WORDS(k)))
         if (allocated(error)) return
      end do

      call excited_settings(settings, "rpa")
      call expect_property_refusal(error, settings, fragment, "gradient", want_gradient=.true.)
      if (allocated(error)) return

      settings%excited%n_states = 1000
      call expect_property_refusal(error, settings, fragment, "only 95 single excitations")
      if (allocated(error)) return

      call excited_settings(settings, "rpa")
      fragment%n_caps = 1
      call expect_property_refusal(error, settings, fragment, "caps")
      if (allocated(error)) return

      ! Spin flip: out of a closed shell there is no alpha electron to flip,
      ! and its roots are not chosen by spin.
      call bent_water(fragment)
      call excited_settings(settings, "sf-tda")
      settings%excited%spin = "spin-flip"
      call expect_property_refusal(error, settings, fragment, "multiplicity 1")
      if (allocated(error)) return
      fragment%multiplicity = 3
      settings%excited%spin = "triplet"
      settings%excited%spin_set = .true.
      call expect_property_refusal(error, settings, fragment, "not chosen by spin")
   end subroutine test_excited_states_refused

   subroutine test_polarizability_matches_cpu(error)
      !! The static tensor, Hartree-Fock and B3LYP, in Cartesian d shells
      !!
      !! **Only runs where terco is linked.** STO-3G is here for its form: with
      !! nothing above p a basis is neither Cartesian nor spherical, and the
      !! CPU side calls it spherical, which terco's response would refuse.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings

      if (.not. terco_backend_available()) return

      call polarizability_settings(settings)
      call check_polarizability_against_cpu(error, settings, 1.0e-6_dp, "RHF/6-31G*")
      if (allocated(error)) return
      settings%basis_set = "sto-3g"
      call check_polarizability_against_cpu(error, settings, 1.0e-6_dp, "RHF/STO-3G")
      if (allocated(error)) return
      if (.not. xc_available()) return
      call polarizability_settings(settings)
      settings%functional = "b3lyp"
      settings%grid_level = 3
      call check_polarizability_against_cpu(error, settings, 1.0e-5_dp, "B3LYP/6-31G*")
   end subroutine test_polarizability_matches_cpu

   subroutine check_polarizability_against_cpu(error, settings, tolerance, label)
      !! One tensor, all nine elements
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t), intent(in) :: settings
      real(dp), intent(in) :: tolerance   !! Bohr^3
      character(len=*), intent(in) :: label

      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: terco_result, cpu_result
      character(len=32) :: worst

      call bent_water(fragment)
      call run_terco_scf(settings, fragment, terco_result)
      call check(error, terco_result%has_polarizability, "terco returned no "// &
                 "polarizability, "//label//": "//terco_result%error%get_message())
      if (allocated(error)) return
      call run_czt_hf(settings, fragment, cpu_result)
      call check(error, cpu_result%has_polarizability, "the CPU path returned no "// &
                 "polarizability, "//label)
      if (allocated(error)) return
      write (worst, "(es12.4)") maxval(abs(terco_result%polarizability &
                                           - cpu_result%polarizability))
      call check(error, maxval(abs(terco_result%polarizability - cpu_result%polarizability)) &
                 < tolerance, "the polarizability is "//trim(adjustl(worst))// &
                 " bohr^3 from the CPU path's, "//label)
   end subroutine check_polarizability_against_cpu

   subroutine test_cation_polarizability(error)
      !! An open shell, which terco has over Hartree-Fock and the CPU has not
      !!
      !! **Only runs where terco is linked.** Against PySCF in a finite field.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result
      character(len=32) :: worst

      if (.not. terco_backend_available()) return

      call bent_water(fragment)
      fragment%charge = 1
      fragment%multiplicity = 2
      fragment%nelec = 9
      call polarizability_settings(settings)
      call run_terco_scf(settings, fragment, result)
      call check(error, result%has_polarizability, "terco returned no polarizability for "// &
                 "the cation: "//result%error%get_message())
      if (allocated(error)) return
      write (worst, "(es12.4)") maxval(abs(result%polarizability - ALPHA_CATION_REFERENCE))
      call check(error, maxval(abs(result%polarizability - ALPHA_CATION_REFERENCE)) &
                 < 2.0e-6_dp, "the cation's polarizability is "//trim(adjustl(worst))// &
                 " bohr^3 from PySCF's")
   end subroutine test_cation_polarizability

   subroutine test_polarizability_refused(error)
      !! What terco's response does not cover, each before the SCF and by name
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment

      call bent_water(fragment)
      call polarizability_settings(settings)
      settings%basis_set = "cc-pvdz"
      call expect_property_refusal(error, settings, fragment, "spherical d shells")
      if (allocated(error)) return

      settings%density_fitting = .true.
      settings%aux_basis_set = "cc-pvtz-jkfit"
      settings%aux_basis_named = .true.
      call expect_property_refusal(error, settings, fragment, "fitted")
      if (allocated(error)) return

      call polarizability_settings(settings)
      settings%pcm%enabled = .true.
      settings%pcm%dielectric = 78.3553_dp
      call expect_property_refusal(error, settings, fragment, "surface charges")
      if (allocated(error)) return

      call polarizability_settings(settings)
      settings%functional = "wb97x"
      settings%grid_level = 3
      call expect_property_refusal(error, settings, fragment, "range-separated")
      if (allocated(error)) return
      settings%functional = "tpss"
      call expect_property_refusal(error, settings, fragment, "meta-GGA")
      if (allocated(error)) return
      settings%functional = "b3lyp"
      settings%unrestricted = .true.
      call expect_property_refusal(error, settings, fragment, "unrestricted Kohn-Sham")
   end subroutine test_polarizability_refused

   subroutine test_triplets_match_cpu(error)
      !! Triplets alone, and both manifolds in one list ordered by energy
      !!
      !! **Only runs where terco is linked.** `n_states` counts roots of each
      !! manifold on either backend, so `both` returns ten.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment

      if (.not. terco_backend_available()) return

      call bent_water(fragment)
      call excited_settings(settings, "tda")
      settings%excited%spin = "triplet"
      settings%excited%spin_set = .true.
      call check_roots_against_cpu(error, settings, fragment, 5.0e-9_dp, "triplet", &
                                   "TDA triplets")
      if (allocated(error)) return
      settings%excited%method = "rpa"
      call check_roots_against_cpu(error, settings, fragment, 5.0e-9_dp, "triplet", &
                                   "RPA triplets")
      if (allocated(error)) return
      settings%excited%spin = "both"
      call check_roots_against_cpu(error, settings, fragment, 5.0e-9_dp, "both", "RPA, both")
      if (allocated(error)) return
      settings%excited%method = "tda"
      call check_roots_against_cpu(error, settings, fragment, 5.0e-9_dp, "both", "TDA, both")
      if (allocated(error)) return

      ! The triplet kernel of a functional is not its singlet one.
      if (.not. xc_available()) return
      settings%functional = "b3lyp"
      settings%grid_level = 3
      call check_roots_against_cpu(error, settings, fragment, 1.0e-7_dp, "both", &
                                   "B3LYP TDA, both")
   end subroutine test_triplets_match_cpu

   subroutine test_open_shell_roots_match_cpu(error)
      !! The roots of an unrestricted reference, labelled as neither manifold
      !!
      !! **Only runs where terco is linked.** The water cation, a doublet. Its
      !! RPA roots are held to PySCF's.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result
      character(len=32) :: worst

      if (.not. terco_backend_available()) return

      call bent_water(fragment)
      fragment%charge = 1
      fragment%multiplicity = 2
      fragment%nelec = 9
      call excited_settings(settings, "tda")
      call check_roots_against_cpu(error, settings, fragment, 5.0e-9_dp, "unrestricted", &
                                   "UHF TDA")
      if (allocated(error)) return

      ! TODO(mqc): the CPU backend's paired RPA solver stagnates on this
      ! reference, at a worst residual of 1.5e-2, though the reference is
      ! stable and PySCF converges all five roots. Until it does not, the RPA
      ! roots of an open shell have no CPU number to be compared with here.
      settings%excited%method = "rpa"
      call run_terco_scf(settings, fragment, result)
      call check(error, result%has_excited_states, "terco returned no UHF RPA roots: "// &
                 result%error%get_message())
      if (allocated(error)) return
      call check(error, abs(result%energy%scf - E_CATION_REFERENCE) < 1.0e-9_dp, &
                 "the cation's reference energy is not PySCF's")
      if (allocated(error)) return
      write (worst, "(es12.4)") maxval(abs(result%excitation_energies - OMEGA_CATION_REFERENCE))
      call check(error, maxval(abs(result%excitation_energies - OMEGA_CATION_REFERENCE)) &
                 < 5.0e-9_dp, "a UHF RPA excitation energy is "//trim(adjustl(worst))// &
                 " hartree from PySCF's")
      if (allocated(error)) return
      write (worst, "(es12.4)") maxval(abs(result%oscillator_strengths - F_CATION_REFERENCE))
      call check(error, maxval(abs(result%oscillator_strengths - F_CATION_REFERENCE)) &
                 < 1.0e-6_dp, "a UHF RPA oscillator strength is "//trim(adjustl(worst))// &
                 " from PySCF's")
      if (allocated(error)) return
      call check(error, all(result%state_spin == STATE_SPIN_UNRESTRICTED), &
                 "a root of an unrestricted reference is not labelled one")
      if (allocated(error)) return

      if (.not. xc_available()) return
      settings%excited%method = "tda"
      settings%functional = "b3lyp"
      settings%grid_level = 3
      call check_roots_against_cpu(error, settings, fragment, 1.0e-7_dp, "unrestricted", &
                                   "UB3LYP TDA")
   end subroutine test_open_shell_roots_match_cpu

   subroutine test_spin_flip_matches_cpu(error)
      !! Spin-flip TDA out of the triplet: energies and `<S^2>`, no moments
      !!
      !! **Only runs where terco is linked.** The roots are measured from the
      !! high-spin reference, so the lowest are negative.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: terco_result, cpu_result
      character(len=32) :: worst

      if (.not. terco_backend_available()) return

      call bent_water(fragment)
      fragment%multiplicity = 3
      call excited_settings(settings, "sf-tda")
      settings%excited%spin = "spin-flip"
      call run_terco_scf(settings, fragment, terco_result)
      call check(error, terco_result%has_excited_states, "terco returned no spin-flip "// &
                 "roots: "//terco_result%error%get_message())
      if (allocated(error)) return
      call run_czt_hf(settings, fragment, cpu_result)
      call check(error, cpu_result%has_excited_states, "the CPU path returned no "// &
                 "spin-flip roots: "//cpu_result%error%get_message())
      if (allocated(error)) return

      ! Two unrestricted SCFs can land on two solutions; the roots only mean
      ! the same thing over the same reference.
      call check(error, abs(terco_result%energy%scf - cpu_result%energy%scf) < 1.0e-8_dp, &
                 "the two triplet references are not the same state")
      if (allocated(error)) return
      call check(error, size(terco_result%excitation_energies) == &
                 size(cpu_result%excitation_energies), "not the same number of spin-flip roots")
      if (allocated(error)) return
      write (worst, "(es12.4)") maxval(abs(terco_result%excitation_energies &
                                           - cpu_result%excitation_energies))
      call check(error, maxval(abs(terco_result%excitation_energies &
                                   - cpu_result%excitation_energies)) < 5.0e-9_dp, &
                 "a spin-flip energy is "//trim(adjustl(worst))//" hartree from the CPU path's")
      if (allocated(error)) return
      call check(error, allocated(terco_result%excited_spin_square), &
                 "the spin-flip roots came back without <S^2>")
      if (allocated(error)) return
      write (worst, "(es12.4)") maxval(abs(terco_result%excited_spin_square &
                                           - cpu_result%excited_spin_square))
      call check(error, maxval(abs(terco_result%excited_spin_square &
                                   - cpu_result%excited_spin_square)) < 1.0e-6_dp, &
                 "an <S^2> is "//trim(adjustl(worst))//" from the CPU path's")
      if (allocated(error)) return
      call check(error, all(terco_result%state_spin == STATE_SPIN_SPIN_FLIP), &
                 "a spin-flip root is not labelled one")
      if (allocated(error)) return
      call check(error,.not. allocated(terco_result%oscillator_strengths) .and. &
                 .not. allocated(terco_result%transition_dipoles), &
                 "a spin-flip root has no transition moment, and the result claims one")
   end subroutine test_spin_flip_matches_cpu

   subroutine test_shieldings_match_cpu(error)
      !! Every element of every shielding tensor, Hartree-Fock and B3LYP
      !!
      !! **Only runs where terco is linked.** The tensor is not symmetric and
      !! this water has no symmetry, so a transposed read fails here.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings

      if (.not. terco_backend_available()) return

      call property_settings(settings)
      settings%nmr_shielding = .true.
      call check_shieldings_against_cpu(error, settings, 1.0e-5_dp, "RHF/6-31G*")
      if (allocated(error)) return
      settings%basis_set = "cc-pvdz"
      call check_shieldings_against_cpu(error, settings, 1.0e-5_dp, "RHF/cc-pVDZ")
      if (allocated(error)) return
      if (.not. xc_available()) return
      call property_settings(settings)
      settings%nmr_shielding = .true.
      settings%functional = "b3lyp"
      settings%grid_level = 3
      call check_shieldings_against_cpu(error, settings, 1.0e-4_dp, "B3LYP/6-31G*")
   end subroutine test_shieldings_match_cpu

   subroutine check_shieldings_against_cpu(error, settings, tolerance, label)
      !! One molecule's tensors, their two parts, and that the parts add up
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t), intent(in) :: settings
      real(dp), intent(in) :: tolerance   !! ppm
      character(len=*), intent(in) :: label

      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: terco_result, cpu_result
      character(len=32) :: worst

      call bent_water(fragment)
      call run_terco_scf(settings, fragment, terco_result)
      call check(error, allocated(terco_result%nmr_shielding), "terco returned no "// &
                 "shieldings, "//label//": "//terco_result%error%get_message())
      if (allocated(error)) return
      call run_czt_hf(settings, fragment, cpu_result)
      call check(error, allocated(cpu_result%nmr_shielding), "the CPU path returned no "// &
                 "shieldings, "//label)
      if (allocated(error)) return

      write (worst, "(es12.4)") maxval(abs(terco_result%nmr_shielding - cpu_result%nmr_shielding))
      call check(error, maxval(abs(terco_result%nmr_shielding - cpu_result%nmr_shielding)) &
                 < tolerance, "a shielding is "//trim(adjustl(worst))//" ppm from the CPU "// &
                 "path's, "//label)
      if (allocated(error)) return
      call check(error, maxval(abs(terco_result%nmr_diamagnetic &
                                   - cpu_result%nmr_diamagnetic)) < tolerance .and. &
                 maxval(abs(terco_result%nmr_paramagnetic &
                            - cpu_result%nmr_paramagnetic)) < tolerance, &
                 "a diamagnetic or paramagnetic part is not the CPU path's, "//label)
      if (allocated(error)) return
      call check(error, maxval(abs(terco_result%nmr_diamagnetic + terco_result%nmr_paramagnetic &
                                   - terco_result%nmr_shielding)) < 1.0e-9_dp, &
                 "the two parts of a shielding do not add up to it, "//label)
   end subroutine check_shieldings_against_cpu

   subroutine test_shieldings_refused(error)
      !! What terco's shieldings do not cover, each before the SCF and by name
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment

      call bent_water(fragment)
      call property_settings(settings)
      settings%nmr_shielding = .true.
      settings%unrestricted = .true.
      call expect_property_refusal(error, settings, fragment, "closed-shell")
      if (allocated(error)) return

      ! cc-pvdz, whose spherical shells the fitting basis's are.
      call property_settings(settings)
      settings%basis_set = "cc-pvdz"
      settings%nmr_shielding = .true.
      settings%run_mp2 = .true.
      settings%corr_density_fitting = .true.
      settings%aux_basis_set = "cc-pvdz-rifit"
      settings%aux_basis_named = .true.
      call expect_property_refusal(error, settings, fragment, "correlated")
      if (allocated(error)) return

      ! Points off the nuclei and the field gradient are the CPU backend's:
      ! dropped on the way to the device, the run would finish without them.
      call property_settings(settings)
      settings%nmr_shielding = .true.
      allocate (settings%nmr_probes(3, 1))
      settings%nmr_probes = 0.0_dp
      call expect_property_refusal(error, settings, fragment, "properties.nmr.probes")
      if (allocated(error)) return
      call property_settings(settings)
      settings%electric_field_gradient = .true.
      call expect_property_refusal(error, settings, fragment, &
                                   "properties.electric_field_gradient")
   end subroutine test_shieldings_refused

   subroutine test_couplings_match_cpu(error)
      !! The Fermi-contact reduced couplings, Hartree-Fock and B3LYP
      !!
      !! **Only runs where terco is linked.** The contact term is all terco
      !! computes and one of the four the CPU backend does, so both are asked
      !! for that term alone and the two matrices are the same quantity.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings

      if (.not. terco_backend_available()) return

      call property_settings(settings)
      settings%spin_spin_coupling = .true.
      settings%spin_spin_terms = .false.
      settings%spin_spin_terms(COUPLING_FC) = .true.
      settings%spin_spin_terms_named = .true.
      call check_couplings_against_cpu(error, settings, 1.0e-6_dp, "RHF/6-31G*")
      if (allocated(error)) return
      if (.not. xc_available()) return
      settings%functional = "b3lyp"
      settings%grid_level = 3
      call check_couplings_against_cpu(error, settings, 1.0e-5_dp, "B3LYP/6-31G*")
   end subroutine test_couplings_match_cpu

   subroutine check_couplings_against_cpu(error, settings, tolerance, label)
      !! One molecule's coupling matrix, relative to its largest element
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t), intent(in) :: settings
      real(dp), intent(in) :: tolerance   !! Relative
      character(len=*), intent(in) :: label

      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: terco_result, cpu_result
      character(len=32) :: worst
      real(dp) :: scale
      integer :: iatom

      call bent_water(fragment)
      call run_terco_scf(settings, fragment, terco_result)
      call check(error, allocated(terco_result%spin_spin_coupling), "terco returned no "// &
                 "couplings, "//label//": "//terco_result%error%get_message())
      if (allocated(error)) return
      call run_czt_hf(settings, fragment, cpu_result)
      call check(error, allocated(cpu_result%spin_spin_coupling), "the CPU path returned "// &
                 "no couplings, "//label)
      if (allocated(error)) return

      scale = maxval(abs(cpu_result%spin_spin_coupling))
      call check(error, scale > 0.0_dp, "the CPU path's couplings are all zero, "//label)
      if (allocated(error)) return
      write (worst, "(es12.4)") maxval(abs(terco_result%spin_spin_coupling &
                                           - cpu_result%spin_spin_coupling))/scale
      call check(error, maxval(abs(terco_result%spin_spin_coupling &
                                   - cpu_result%spin_spin_coupling)) < tolerance*scale, &
                 "a reduced coupling is "//trim(adjustl(worst))//" of the largest from the "// &
                 "CPU path's, "//label)
      if (allocated(error)) return
      do iatom = 1, fragment%n_atoms
         call check(error, terco_result%spin_spin_coupling(iatom, iatom) == 0.0_dp, &
                    "a nucleus couples to itself, "//label)
         if (allocated(error)) return
      end do
   end subroutine check_couplings_against_cpu

   subroutine test_couplings_refused(error)
      !! What terco's couplings do not cover, each before the SCF and by name
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment

      call bent_water(fragment)
      call property_settings(settings)
      settings%spin_spin_coupling = .true.
      settings%unrestricted = .true.
      call expect_property_refusal(error, settings, fragment, "closed-shell")
      if (allocated(error)) return

      settings%unrestricted = .false.
      fragment%n_caps = 1
      call expect_property_refusal(error, settings, fragment, "capped")
      if (allocated(error)) return

      ! The contact term is the one terco has. A deck that names another,
      ! with it or without, asked for what would not come back; the default
      ! four are not a naming and run under a warning.
      fragment%n_caps = 0
      settings%spin_spin_terms_named = .true.
      settings%spin_spin_terms = .true.
      settings%spin_spin_terms(COUPLING_FC) = .false.
      call expect_property_refusal(error, settings, fragment, "Fermi-contact")
      if (allocated(error)) return
      settings%spin_spin_terms = .true.
      call expect_property_refusal(error, settings, fragment, "Fermi-contact")
   end subroutine test_couplings_refused

   subroutine test_hessian_matches_cpu(error)
      !! terco's analytic Hessian and the dipole derivatives that come with it
      !!
      !! **Only runs where terco is linked.** A functional's grid is held fixed
      !! in both Hessians, so B3LYP agrees as far as Hartree-Fock does.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings

      if (.not. terco_backend_available()) return

      call property_settings(settings)
      call check_hessian_against_cpu(error, settings, 1.0e-6_dp, 1.0e-6_dp, "RHF/6-31G*")
      if (allocated(error)) return
      settings%basis_set = "cc-pvdz"
      call check_hessian_against_cpu(error, settings, 1.0e-6_dp, 1.0e-6_dp, "RHF/cc-pVDZ")
      if (allocated(error)) return
      if (.not. xc_available()) return
      call property_settings(settings)
      settings%functional = "b3lyp"
      settings%grid_level = 3
      call check_hessian_against_cpu(error, settings, 1.0e-6_dp, 1.0e-5_dp, "B3LYP/6-31G*")
   end subroutine test_hessian_matches_cpu

   subroutine check_hessian_against_cpu(error, settings, tolerance, dipole_tolerance, label)
      !! One Hessian and its dipole derivatives, every element
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t), intent(in) :: settings
      real(dp), intent(in) :: tolerance          !! hartree/bohr^2
      real(dp), intent(in) :: dipole_tolerance   !! atomic units
      character(len=*), intent(in) :: label

      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: terco_result, cpu_result
      character(len=32) :: worst

      call bent_water(fragment)
      call run_terco_scf(settings, fragment, terco_result, want_gradient=.true., &
                         want_hessian=.true.)
      call check(error, terco_result%has_hessian, "terco returned no Hessian, "//label// &
                 ": "//terco_result%error%get_message())
      if (allocated(error)) return
      call run_czt_hf(settings, fragment, cpu_result, .true., .true.)
      call check(error, cpu_result%has_hessian, "the CPU path returned no analytic "// &
                 "Hessian, "//label)
      if (allocated(error)) return

      write (worst, "(es12.4)") maxval(abs(terco_result%hessian - cpu_result%hessian))
      call check(error, maxval(abs(terco_result%hessian - cpu_result%hessian)) < tolerance, &
                 "a Hessian element is "//trim(adjustl(worst))//" hartree/bohr^2 from the "// &
                 "CPU path's, "//label)
      if (allocated(error)) return
      call check(error, terco_result%has_gradient, "a Hessian run lost its gradient, "//label)
      if (allocated(error)) return

      call check(error, terco_result%has_dipole_derivatives, "terco returned no dipole "// &
                 "derivatives beside the Hessian, "//label)
      if (allocated(error)) return
      write (worst, "(es12.4)") maxval(abs(terco_result%dipole_derivatives &
                                           - cpu_result%dipole_derivatives))
      call check(error, maxval(abs(terco_result%dipole_derivatives &
                                   - cpu_result%dipole_derivatives)) < dipole_tolerance, &
                 "a dipole derivative is "//trim(adjustl(worst))//" a.u. from the CPU "// &
                 "path's, "//label)
      if (allocated(error)) return
      call check(error,.not. allocated(terco_result%polarizability_derivatives), &
                 "polarizability derivatives came back without being asked for, "//label)
   end subroutine check_hessian_against_cpu

   subroutine test_raman_matches_cpu(error)
      !! The polarizability's nuclear derivatives, and the tensor itself
      !!
      !! **Only runs where terco is linked.** Both backends take the analytic
      !! route, so nothing here is a difference of anything.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings

      if (.not. terco_backend_available()) return

      call property_settings(settings)
      settings%raman = .true.
      call check_raman_against_cpu(error, settings, 1.0e-5_dp, "RHF/6-31G*")
      if (allocated(error)) return
      if (.not. xc_available()) return
      settings%functional = "b3lyp"
      settings%grid_level = 3
      call check_raman_against_cpu(error, settings, 1.0e-4_dp, "B3LYP/6-31G*")
   end subroutine test_raman_matches_cpu

   subroutine check_raman_against_cpu(error, settings, tolerance, label)
      !! One molecule's eighteen-by-atom derivatives
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t), intent(in) :: settings
      real(dp), intent(in) :: tolerance   !! bohr^2
      character(len=*), intent(in) :: label

      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: terco_result, cpu_result
      character(len=32) :: worst

      call bent_water(fragment)
      call run_terco_scf(settings, fragment, terco_result, want_gradient=.true., &
                         want_hessian=.true.)
      call check(error, allocated(terco_result%polarizability_derivatives), "terco "// &
                 "returned no polarizability derivatives, "//label//": "// &
                 terco_result%error%get_message())
      if (allocated(error)) return
      call run_czt_hf(settings, fragment, cpu_result, .true., .true.)
      call check(error, allocated(cpu_result%polarizability_derivatives), "the CPU path "// &
                 "returned no polarizability derivatives, "//label)
      if (allocated(error)) return

      write (worst, "(es12.4)") maxval(abs(terco_result%polarizability_derivatives &
                                           - cpu_result%polarizability_derivatives))
      call check(error, maxval(abs(terco_result%polarizability_derivatives &
                                   - cpu_result%polarizability_derivatives)) < tolerance, &
                 "a polarizability derivative is "//trim(adjustl(worst))//" bohr^2 from "// &
                 "the CPU path's, "//label)
      if (allocated(error)) return
      call check(error, terco_result%has_polarizability .and. &
                 maxval(abs(terco_result%polarizability - cpu_result%polarizability)) &
                 < tolerance, "the polarizability beside them is not the CPU path's, "//label)
      if (allocated(error)) return
      call check(error, terco_result%has_hessian .and. terco_result%has_dipole_derivatives, &
                 "a Raman run lost its Hessian or its dipole derivatives, "//label)
   end subroutine check_raman_against_cpu

   subroutine test_hessian_declined(error)
      !! A Hessian terco has no analytic form for is declined, not failed
      !!
      !! **Only runs where terco is linked.** RI-CCSD has a gradient there and
      !! no second derivative: the energy and gradient stand, `has_hessian`
      !! stays false, and the caller differences gradients as it always did.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result, differenced

      if (.not. terco_backend_available()) return

      call bent_water(fragment)
      settings%basis_set = "cc-pvdz"
      settings%run_cc = .true.
      settings%corr_density_fitting = .true.
      settings%aux_basis_set = "cc-pvdz-rifit"
      settings%aux_basis_named = .true.
      call run_terco_scf(settings, fragment, result, want_gradient=.true., want_hessian=.true.)
      call check(error,.not. result%has_error, "a declined Hessian was reported as a "// &
                 "failure: "//result%error%get_message())
      if (allocated(error)) return
      call check(error, result%has_energy .and. result%has_gradient, &
                 "a declined Hessian took the energy or the gradient with it")
      if (allocated(error)) return
      call check(error,.not. result%has_hessian .and. .not. result%has_dipole_derivatives, &
                 "terco has no RI-CCSD Hessian, and the result claims one")
      if (allocated(error)) return

      ! Another keywords.hessian.method is the caller's to difference: terco
      ! is not asked, and nothing is declined.
      call property_settings(settings)
      settings%hessian_method = HESSIAN_METHOD_SEMI_NUMERICAL
      call run_terco_scf(settings, fragment, differenced, want_gradient=.true., &
                         want_hessian=.true.)
      call check(error,.not. differenced%has_error .and. differenced%has_gradient .and. &
                 .not. differenced%has_hessian, "a semi-numerical Hessian was not left to "// &
                 "the caller: "//differenced%error%get_message())
   end subroutine test_hessian_declined

   subroutine test_raman_refused(error)
      !! Raman activities terco cannot give, each before the SCF and by name
      !!
      !! They were asked for by name, so unlike the infrared intensities they
      !! are never left out quietly.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment

      call bent_water(fragment)
      call property_settings(settings)
      settings%raman = .true.
      settings%unrestricted = .true.
      call expect_property_refusal(error, settings, fragment, "closed-shell", &
                                   want_gradient=.true., want_hessian=.true.)
      if (allocated(error)) return

      ! A displaced point of a differenced Hessian: the activities have no
      ! Hessian of terco's to come with.
      settings%unrestricted = .false.
      call expect_property_refusal(error, settings, fragment, "differences", &
                                   want_gradient=.true.)
      if (allocated(error)) return
      settings%hessian_method = HESSIAN_METHOD_SEMI_NUMERICAL
      call expect_property_refusal(error, settings, fragment, "differences", &
                                   want_gradient=.true., want_hessian=.true.)
   end subroutine test_raman_refused

   subroutine test_efp_matches_cpu(error)
      !! Two different waters, at one geometry after another as dynamics asks,
      !! and then others in their place
      !!
      !! The atoms of the two alternate, so an index in fragment order where it
      !! should be the deck's shows. terco keeps the potentials between calls,
      !! so the last step swaps them.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: PATH_LEN = 64
      character(len=PATH_LEN), parameter :: FILES(2) = [character(len=PATH_LEN) :: &
                                                        "../validation/inputs/cpu/mqc/makefp/water_makefp.efp", &
                                                        "../validation/inputs/cpu/mqc/makefp/water_f_makefp.efp"]
      integer, parameter :: SIZES(2) = [3, 3]
      integer, parameter :: ATOMS(3, 2) = reshape([0, 2, 4, 1, 3, 5], [3, 2])   !! 0-based
      real(dp), parameter :: DECK(3, 6) = reshape( &
                             [0.05393013986284_dp, -0.03969984895709_dp, 0.07530243664060_dp, &
                              1.34460598847549_dp, 1.60700651525681_dp, -1.67224408531653_dp, &
                              0.05398187950024_dp, 0.87870397219216_dp, -0.20143007886896_dp, &
                              0.74213082609538_dp, 1.25332647398413_dp, -2.32949637616792_dp, &
                              -0.55468898877937_dp, -0.51011607835589_dp, -0.49770523739064_dp, &
                              1.66941819212935_dp, 2.44584073574875_dp, -2.00526157739078_dp], [3, 6])
         !! `w2_efp_mixed.xyz`, Angstrom, the two waters' atoms in turn
      real(dp), parameter :: STEP(3) = [0.12_dp, -0.07_dp, -0.05_dp]   !! Bohr
      character(len=PATH_LEN) :: potentials(2)
      type(rigid_gradient_t) :: cpu, gpu
      type(error_t) :: err
      real(dp), allocatable :: cpu_atoms(:, :), gpu_atoms(:, :)
      real(dp) :: coordinates(3, 6), cpu_terms(N_EFP_TERMS), gpu_terms(N_EFP_TERMS)
      integer :: k, i

      potentials = FILES
      coordinates = to_bohr(DECK)
      if (.not. terco_backend_available()) then
         call run_terco_efp(potentials, SIZES, ATOMS, coordinates, gpu_terms, err)
         call check(error, err%has_error(), "a build without terco computed something")
         return
      end if

      do k = 1, 4
         if (k == 4) potentials = FILES([2, 1])
         call run_czt_efp(potentials, SIZES, ATOMS, coordinates, cpu_terms, err, cpu, cpu_atoms)
         call check(error,.not. err%has_error(), "the CPU run failed: "//err%get_full_trace())
         if (allocated(error)) return
         call run_terco_efp(potentials, SIZES, ATOMS, coordinates, gpu_terms, err, gpu, gpu_atoms)
         call check(error,.not. err%has_error(), "the terco run failed: "//err%get_full_trace())
         if (allocated(error)) return
         call check(error, maxval(abs(gpu_terms - cpu_terms)), 0.0_dp, thr=1.0e-9_dp, &
                    message="an energy term differs")
         if (allocated(error)) return
         call check(error, maxval(abs(gpu%translational - cpu%translational)), 0.0_dp, &
                    thr=1.0e-9_dp, message="dE/dX differs")
         if (allocated(error)) return
         call check(error, maxval(abs(gpu%rotational - cpu%rotational)), 0.0_dp, &
                    thr=1.0e-9_dp, message="dE/dw differs")
         if (allocated(error)) return
         call check(error, maxval(abs(gpu%reference - cpu%reference)), 0.0_dp, thr=1.0e-6_dp, &
                    message="the reference point is not the centre of mass")
         if (allocated(error)) return
         call check(error, maxval(abs(gpu_atoms - cpu_atoms)), 0.0_dp, thr=1.0e-8_dp, &
                    message="the atoms' rows differ")
         if (allocated(error)) return
         do i = 1, 3
            coordinates(:, ATOMS(i, 2) + 1) = coordinates(:, ATOMS(i, 2) + 1) + STEP
         end do
      end do
      call release_terco_efp()
   end subroutine test_efp_matches_cpu

   subroutine expect_property_refusal(error, settings, fragment, word, want_gradient, &
                                      want_hessian)
      !! A request that must come back with an error naming `word`, no energy
      !! and nothing computed. The word is checked where terco is linked; a
      !! stub build refuses everything.
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      character(len=*), intent(in) :: word
      logical, intent(in), optional :: want_gradient
      logical, intent(in), optional :: want_hessian

      type(calculation_result_t) :: result

      call run_terco_scf(settings, fragment, result, want_gradient, want_hessian)
      call check(error, result%has_error, "this was not refused: "//word)
      if (allocated(error)) return
      ! `scf_iterations` is set once the SCF has run, so zero says the refusal
      ! came before it.
      call check(error,.not. result%has_energy .and. .not. result%has_excited_states &
                 .and. .not. result%has_polarizability .and. .not. result%has_hessian &
                 .and. .not. allocated(result%nmr_shielding) &
                 .and. .not. allocated(result%spin_spin_coupling) &
                 .and. result%scf_iterations == 0, &
                 "a refused run still computed something: "//word)
      if (allocated(error)) return
      if (.not. terco_backend_available()) return
      call check(error, index(result%error%get_message(), word) > 0, &
                 "the refusal does not name '"//word//"': "//result%error%get_message())
   end subroutine expect_property_refusal

   subroutine excited_settings(settings, method)
      !! Five singlets over cc-pVDZ Hartree-Fock, converged far enough to
      !! compare two programs
      type(cuest_scf_settings_t), intent(out) :: settings
      character(len=*), intent(in) :: method

      settings%basis_set = "cc-pvdz"
      settings%energy_tol = 1.0e-12_dp
      settings%grad_tol = 1.0e-9_dp
      settings%density_tol = 1.0e-9_dp
      settings%excited%enabled = .true.
      settings%excited%n_states = 5
      settings%excited%method = method
      settings%excited%spin = "singlet"
      settings%excited%tolerance = 1.0e-8_dp
      settings%excited%max_iter = 200
   end subroutine excited_settings

   subroutine property_settings(settings)
      !! 6-31G* Hartree-Fock, converged far enough to compare two responses
      type(cuest_scf_settings_t), intent(out) :: settings

      settings%basis_set = "6-31g*"
      settings%energy_tol = 1.0e-12_dp
      settings%grad_tol = 1.0e-9_dp
      settings%density_tol = 1.0e-9_dp
   end subroutine property_settings

   subroutine polarizability_settings(settings)
      !! 6-31G*, whose d shells this repository's file declares Cartesian
      type(cuest_scf_settings_t), intent(out) :: settings

      settings%basis_set = "6-31g*"
      settings%energy_tol = 1.0e-12_dp
      settings%grad_tol = 1.0e-9_dp
      settings%density_tol = 1.0e-9_dp
      settings%polarizability = .true.
   end subroutine polarizability_settings

   subroutine bent_water(fragment)
      !! A water with no symmetry, oxygen second, in Bohr
      type(physical_fragment_t), intent(out) :: fragment

      fragment%n_atoms = 3
      fragment%charge = 0
      fragment%multiplicity = 1
      fragment%nelec = 10
      fragment%n_caps = 0
      fragment%element_numbers = [1, 8, 1]
      fragment%coordinates = reshape([0.05_dp, 1.50_dp, 1.02_dp, &
                                      0.0_dp, 0.0_dp, 0.0_dp, &
                                      -0.10_dp, -1.35_dp, 1.21_dp], [3, 3])
   end subroutine bent_water

   subroutine water(fragment)
      !! One water, near equilibrium, in Bohr
      type(physical_fragment_t), intent(out) :: fragment

      fragment%n_atoms = 3
      fragment%charge = 0
      fragment%multiplicity = 1
      fragment%nelec = 10
      fragment%n_caps = 0

      allocate (fragment%element_numbers(3))
      allocate (fragment%coordinates(3, 3))

      fragment%element_numbers = [8, 1, 1]
      fragment%coordinates(:, 1) = [0.0_dp, 0.0_dp, 0.0_dp]
      fragment%coordinates(:, 2) = [0.0_dp, 1.4304_dp, 1.1071_dp]
      fragment%coordinates(:, 3) = [0.0_dp, -1.4304_dp, 1.1071_dp]
   end subroutine water

end module test_mqc_terco_backend

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_terco_backend, only: collect_mqc_terco_backend_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_terco_backend", collect_mqc_terco_backend_tests)]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if
end program tester
