!! Hartree-Fock method implementation for metalquicha
module mqc_method_hf
   !! Hartree-Fock, and the MP2 and coupled-cluster corrections built on it.
   !!
   !! Dispatches to whichever backend `model.backend` names: the CPU one
   !! through `mqc_czt_bridge`, or the GPU one through `mqc_cuest_bridge`.
   !! cuEST has no conventional four-index ERI path, so J and K are always
   !! density-fitted there and an auxiliary (JKFIT) basis is required alongside
   !! the orbital basis.
   use pic_types, only: dp
   use mqc_scf_types, only: guess_step_t
   use mqc_method_base, only: qc_method_t
   use mqc_method_config, only: scf_options_t, pcm_config_t, properties_config_t
   use mqc_result_types, only: calculation_result_t
   use mqc_physical_fragment, only: physical_fragment_t
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_semi_numerical_hessian, only: finite_difference_hessian, finite_difference_hessian_energies, &
                                         suggest_numerical_hessian
   use mqc_calculation_defaults, only: HESSIAN_METHOD_NUMERICAL
   use mqc_hessian_route, only: reference_has_analytic_hessian
   use mqc_cuest_iface, only: apply_properties_settings, apply_scf_settings, cuest_scf_settings_t, parse_backend_name, &
                              BACKEND_CUEST, BACKEND_CZT, BACKEND_TERCO
   use mqc_cuest_bridge, only: run_cuest_scf
   use mqc_terco_bridge, only: run_terco_scf
   use mqc_czt_bridge, only: run_czt_hf
   implicit none
   private

   public :: hf_method_t, hf_options_t
   public :: hf_backend_settings

   type, extends(scf_options_t) :: hf_options_t
      !! Hartree-Fock calculation options
      logical :: run_mp2 = .false.
         !! Follow the reference with an MP2 correction. Set by the factory
         !! from the method name, not by a deck keyword.
      logical :: run_f12 = .false.
         !! Correct that MP2, or the coupled cluster energy, with explicitly
         !! correlated pairs. Set only beside `run_mp2` or `run_cc`.
      real(dp) :: f12_exponent = 1.0_dp          !! See `f12_config_t`
      character(len=32) :: cabs_basis_set = ""   !! See `f12_config_t`
      character(len=8) :: cc_f12_variant = "(2)"  !! See `f12_config_t`
      logical :: corr_density_fitting = .false.
      real(dp) :: scs_ss = 1.0_dp
      real(dp) :: scs_os = 1.0_dp
      logical :: run_cc = .false.
         !! Follow the reference with coupled cluster. Set by the factory from
         !! the method name, not by a deck keyword.
      logical :: cc_triples = .false.
      integer :: cc_max_iter = 100
      real(dp) :: cc_tolerance = 1.0e-8_dp
      integer :: cc_diis_size = 8
      logical :: cc_spin_adapted = .true.
         !! Spatial-orbital coupled cluster rather than spin orbitals
   end type hf_options_t

   type, extends(qc_method_t) :: hf_method_t
      !! Hartree-Fock method implementation
      type(hf_options_t) :: options
   contains
      procedure :: calc_energy => hf_calc_energy
      procedure :: calc_gradient => hf_calc_gradient
      procedure :: calc_hessian => hf_calc_hessian
      procedure :: try_analytic_hessian => hf_try_analytic_hessian
      procedure :: expects_analytic_hessian => hf_expects_analytic_hessian
   end type hf_method_t

contains

   subroutine hf_calc_energy(this, fragment, result)
      !! Electronic energy of a fragment
      class(hf_method_t), intent(in) :: this
      type(physical_fragment_t), intent(in) :: fragment
      type(calculation_result_t), intent(out) :: result

      call hf_run(this, fragment, result, want_gradient=.false.)
   end subroutine hf_calc_energy

   subroutine hf_backend_settings(options, settings, error)
      !! `cuest_scf_settings_t` for a Hartree-Fock (+ MP2/CC) calculation
      !!
      !! What `hf_run` needs before it can dispatch to a backend: everything
      !! `apply_scf_settings`/`apply_properties_settings` copy, the MP2/CC
      !! fields neither covers, `functional` cleared to select Hartree-Fock,
      !! and `settings%backend` parsed from `options%backend`. Also what the
      !! fragment solver needs to run the same reference a deck's unfragmented
      !! run would.
      type(hf_options_t), intent(in) :: options
      type(cuest_scf_settings_t), intent(out) :: settings
      type(error_t), intent(inout) :: error

      call apply_scf_settings(settings, options)
      call apply_properties_settings(settings, options%properties)
      settings%run_mp2 = options%run_mp2
      settings%run_f12 = options%run_f12
      settings%f12_exponent = options%f12_exponent
      settings%cabs_basis_set = options%cabs_basis_set
      settings%cc_f12_variant = options%cc_f12_variant
      settings%corr_density_fitting = options%corr_density_fitting
      settings%run_cc = options%run_cc
      settings%cc_triples = options%cc_triples
      settings%cc_max_iter = options%cc_max_iter
      settings%cc_tolerance = options%cc_tolerance
      settings%cc_diis_size = options%cc_diis_size
      settings%cc_spin_adapted = options%cc_spin_adapted
      settings%scs_ss = options%scs_ss
      settings%scs_os = options%scs_os
      settings%functional = ""        ! empty selects pure Hartree-Fock
      call parse_backend_name(options%backend, settings%backend, error)
   end subroutine hf_backend_settings

   subroutine hf_run(this, fragment, result, want_gradient, want_hessian)
      !! Run the SCF through whichever backend `options%backend` resolves to
      class(hf_method_t), intent(in) :: this
      type(physical_fragment_t), intent(in) :: fragment
      type(calculation_result_t), intent(inout) :: result
      logical, intent(in) :: want_gradient
      logical, intent(in), optional :: want_hessian
         !! The CPU and terco backends have an analytic Hessian, each for some
         !! of what reaches it; the backend decides, not this routine.

      type(cuest_scf_settings_t) :: settings
      type(error_t) :: backend_error

      call hf_backend_settings(this%options, settings, backend_error)
      if (backend_error%has_error()) then
         call result%error%set(ERROR_VALIDATION, backend_error%get_message())
         result%has_error = .true.
         return
      end if

      ! Which backend, and refuse a request that cannot be honoured. Asking for
      ! cuEST on a CPU-only build reaches the stub `run_cuest_scf`, which
      ! reports the missing build rather than falling through to libcint.
      ! TODO(mqc): the MP2/CC refusal below guards BACKEND_CUEST only. On a
      ! cuEST build `backend: auto` falls into the default branch and runs
      ! `run_cuest_scf` for an MP2 or CC deck too -- which is exactly what the
      ! refusal's own message advises the user to do. The deck then returns an
      ! SCF-only energy, without its correlation and without a word. A
      ! checkpoint of one hashes as a fitted deck, so a CPU run of the same
      ! deck refuses it, unless that deck asked for density_fitting itself.
      if (settings%local%enabled .and. &
          (settings%backend == BACKEND_CUEST .or. settings%backend == BACKEND_TERCO)) then
         call result%error%set(ERROR_VALIDATION, "DLPNO-MP2 (keywords.correlation.local) "// &
                               "has no GPU implementation: ask for backend 'libcint' or "// &
                               "'auto'.")
         result%has_error = .true.
         return
      end if
      select case (settings%backend)
      case (BACKEND_CUEST)
         if (settings%cartesian) then
            call result%error%set(ERROR_VALIDATION, "backend 'cuest' was asked for, but "// &
                                  "'model.cartesian' is on and the GPU path builds its "// &
                                  "AO shells spherical whatever the basis says. Running "// &
                                  "it would answer with a different basis than the deck "// &
                                  "asked for and say nothing. Ask for backend 'libcint', "// &
                                  "or drop 'model.cartesian'.")
            result%has_error = .true.
            return
         end if
         if (settings%run_mp2 .or. settings%run_cc) then
            call result%error%set(ERROR_VALIDATION, "backend 'cuest' was asked for, but "// &
                                  "MP2 and coupled cluster have no GPU implementation "// &
                                  "here -- they run through the CPU backend. Ask for "// &
                                  "'auto', or drop the correlated method.")
            result%has_error = .true.
            return
         end if
         if (settings%excited%enabled) then
            call result%error%set(ERROR_VALIDATION, "backend 'cuest' was asked for, but "// &
                                  "keywords.excited_states has no GPU implementation "// &
                                  "here -- the linear-response solver lives on the CPU "// &
                                  "backend. Ask for 'auto' or 'libcint', or drop the "// &
                                  "excited states.")
            result%has_error = .true.
            return
         end if
         call run_cuest_scf(settings, fragment, result, want_gradient)
      case (BACKEND_TERCO)
         ! Every refusal terco needs -- what its gradient does not cover,
         ! correlated methods, spherical d, the linked build's angular
         ! momentum ceiling, an ECP -- is made inside the driver, against the
         ! basis it actually built. Repeating them here would be a second
         ! copy to keep in step.
         call run_terco_scf(settings, fragment, result, want_gradient, want_hessian)
      case (BACKEND_CZT)
         call run_czt_hf(settings, fragment, result, want_gradient, want_hessian)
      case default
#ifdef MQC_WITH_CUEST
         ! The GPU backend builds its own non-relativistic core Hamiltonian and
         ! refuses model.relativistic; the CPU backend carries it. 'auto' named
         ! no backend, so it resolves to the one that can run the deck. Local
         ! and explicit correlation are the CPU backend's alone in the same way.
         if (trim(settings%relativistic) /= "none" .or. settings%local%enabled &
             .or. settings%run_f12) then
            call run_czt_hf(settings, fragment, result, want_gradient, want_hessian)
         else
            if (settings%cartesian) then
               call result%error%set(ERROR_VALIDATION, "'model.cartesian' is on and this "// &
                                     "build resolves 'auto' to the GPU backend, which "// &
                                     "builds its AO shells spherical whatever the basis "// &
                                     "says. Ask for backend 'libcint', or drop "// &
                                     "'model.cartesian'.")
               result%has_error = .true.
               return
            end if
            ! The same refusal as the explicit request above. Asking for
            ! excited states on a build that resolves 'auto' to the GPU would
            ! otherwise reach `run_cuest_scf`, which knows nothing about the
            ! block and would answer with a ground state and no complaint.
            if (settings%excited%enabled) then
               call result%error%set(ERROR_VALIDATION, "this build resolves 'auto' to the "// &
                                     "GPU backend, which has no linear-response solver, "// &
                                     "and keywords.excited_states asked for roots. Ask "// &
                                     "for backend 'libcint', or drop the excited states.")
               result%has_error = .true.
               return
            end if
            call run_cuest_scf(settings, fragment, result, want_gradient)
         end if
#else
         call run_czt_hf(settings, fragment, result, want_gradient, want_hessian)
#endif
      end select
   end subroutine hf_run

   subroutine hf_calc_gradient(this, fragment, result)
      !! Energy and nuclear gradient of a fragment
      class(hf_method_t), intent(in) :: this
      type(physical_fragment_t), intent(in) :: fragment
      type(calculation_result_t), intent(out) :: result

      call hf_run(this, fragment, result, want_gradient=.true.)
   end subroutine hf_calc_gradient

   subroutine hf_try_analytic_hessian(this, fragment, result)
      !! Ask the backend for the analytic Hessian; `has_hessian` is its answer
      class(hf_method_t), intent(in) :: this
      type(physical_fragment_t), intent(in) :: fragment
      type(calculation_result_t), intent(out) :: result

      call hf_run(this, fragment, result, want_gradient=.true., want_hessian=.true.)
      if (result%has_error) call suggest_numerical_hessian(result)
   end subroutine hf_try_analytic_hessian

   function hf_expects_analytic_hessian(this, fragment) result(expected)
      !! See `expects_analytic_hessian` of the base type
      class(hf_method_t), intent(in) :: this
      type(physical_fragment_t), intent(in) :: fragment
      logical :: expected

      expected = reference_has_analytic_hessian(this%options, fragment) &
                 .and. .not. this%options%run_cc &
                 .and. this%options%scs_ss == 1.0_dp .and. this%options%scs_os == 1.0_dp
   end function hf_expects_analytic_hessian

   subroutine hf_calc_hessian(this, fragment, result)
      !! The analytic Hessian where there is one, central differences otherwise
      !!
      !! **The backend decides, not this routine.** The request goes down and
      !! the answer comes back as `has_hessian`: true means it was computed,
      !! false with no error means it was declined and finite differences take
      !! over. Unlike a gradient, a declined Hessian is not a failure.
      !!
      !! `keywords.hessian.method = "numerical"` never asks the backend: the
      !! Hessian is second differences of energies, and no gradient is run.
      class(hf_method_t), intent(in) :: this
      type(physical_fragment_t), intent(in) :: fragment
      type(calculation_result_t), intent(out) :: result

      if (this%options%hessian_method == HESSIAN_METHOD_NUMERICAL) then
         call finite_difference_hessian_energies(this, fragment, result, verbose=this%options%verbose, &
                                                 displacement_in=this%options%hessian_displacement)
         return
      end if

      call this%try_analytic_hessian(fragment, result)
      if (result%has_error .or. result%has_hessian) return

      ! Declined. The finite-difference path runs its own reference point, so
      ! nothing computed above is reusable -- except the polarizability
      ! derivatives of a Raman request, which the backend takes at the
      ! reference geometry on a declined Hessian too and which no displaced
      ! gradient can supply.
      block
         real(dp), allocatable :: dalpha(:, :)
         real(dp) :: alpha(3, 3)
         logical :: has_alpha

         if (allocated(result%polarizability_derivatives)) then
            call move_alloc(result%polarizability_derivatives, dalpha)
         end if
         has_alpha = result%has_polarizability
         alpha = result%polarizability
         call result%destroy()
         call finite_difference_hessian(this, fragment, result, verbose=this%options%verbose, &
                                        displacement_in=this%options%hessian_displacement)
         if (allocated(dalpha) .and. .not. result%has_error) then
            call move_alloc(dalpha, result%polarizability_derivatives)
            result%polarizability = alpha
            result%has_polarizability = has_alpha
         end if
      end block
      call suggest_numerical_hessian(result)
   end subroutine hf_calc_hessian

end module mqc_method_hf
