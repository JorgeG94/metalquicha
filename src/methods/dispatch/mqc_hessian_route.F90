!! Which references are likely to have an analytic Hessian
module mqc_hessian_route
   !! The part of the answer Hartree-Fock and Kohn-Sham share. An estimate for
   !! scheduling: see `expects_analytic_hessian` in `mqc_method_base`.
   use mqc_calculation_defaults, only: HESSIAN_METHOD_ANALYTIC
   use mqc_cuest_iface, only: BACKEND_CUEST, cuest_scf_settings_t, parse_backend_name
#ifdef MQC_WITH_CUEST
   use mqc_cuest_iface, only: BACKEND_CZT, BACKEND_TERCO
#endif
   use mqc_error, only: error_t
   use mqc_method_config, only: scf_options_t
   use mqc_physical_fragment, only: physical_fragment_t
   implicit none
   private

   public :: reference_has_analytic_hessian

contains

   function reference_has_analytic_hessian(options, fragment) result(expected)
      !! Whether the reference is one the backends differentiate twice
      !!
      !! What `run_czt_hf` tests that can be seen before the SCF. Drift from it
      !! costs time and not correctness.
      class(scf_options_t), intent(in) :: options
      type(physical_fragment_t), intent(in) :: fragment
      logical :: expected

      type(cuest_scf_settings_t) :: settings
      type(error_t) :: error

      expected = .false.
      if (options%hessian_method /= HESSIAN_METHOD_ANALYTIC) return
      if (fragment%n_caps > 0) return
      if (fragment%multiplicity /= 1 .or. mod(fragment%nelec, 2) /= 0) return
      if (options%unrestricted .or. options%pcm%enabled .or. options%local%enabled) return
      if (len_trim(options%ecp_set) > 0 .or. trim(options%relativistic) /= "none") return

      ! cuEST has no Hessian, and is what `auto` means in a build that has it.
      call parse_backend_name(options%backend, settings%backend, error)
      if (error%has_error()) return
#ifdef MQC_WITH_CUEST
      expected = settings%backend == BACKEND_CZT .or. settings%backend == BACKEND_TERCO
#else
      expected = settings%backend /= BACKEND_CUEST
#endif
   end function reference_has_analytic_hessian

end module mqc_hessian_route
