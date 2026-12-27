!! Density Functional Theory (DFT) method implementation for metalquicha
module mqc_method_dft
   !! Kohn-Sham density functional theory.
   !!
   !! Dispatches to whichever backend `model.backend` names, exactly as
   !! `mqc_method_hf` does; the CPU path is `run_czt_hf`, which takes the
   !! functional as one more setting on the same SCF.
   !!
   !! Density fitting is not optional on cuEST: it has no conventional
   !! four-index ERI path, so J (and K for hybrids) are always fitted and an
   !! auxiliary JKFIT basis is required. `density_fitting` is ignored by that
   !! backend rather than switchable. The amount of exact exchange is queried
   !! from cuEST's XC plan rather than assumed from the functional name, so a
   !! hybrid cannot end up with mismatched Coulomb and XC definitions.
   use pic_types, only: dp
   use mqc_scf_types, only: guess_step_t
   use mqc_method_config, only: scf_options_t, pcm_config_t, properties_config_t
   use mqc_method_base, only: qc_method_t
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
   use mqc_dispersion_apply, only: dispersion_apply
   use pic_logger, only: logger => global_logger
   implicit none
   private

   public :: dft_method_t, dft_options_t
   public :: dft_backend_settings

   type, extends(scf_options_t) :: dft_options_t
      !! DFT calculation options
      character(len=32) :: functional = "b3lyp"
         !! Exchange-correlation functional
      character(len=16) :: grid_type = "medium"
         !! Integration grid quality
      integer :: radial_points = 75
         !! Number of radial grid points per atom
      integer :: angular_points = 302
         !! Number of angular grid points (Lebedev order)
      integer :: grid_level = 3
         !! 0 to 9, the standard tables. Three is the usual default.
      integer :: nlc_grid_level = -1
         !! VV10's quadrature level; negative means the backend default.
      real(dp) :: screening_tolerance = 1.0e-12_dp
         !! AO value below which a shell is dropped from a grid block.
      real(dp) :: small_rho_cutoff = 0.0_dp
         !! Grid points with `abs(rho*w)` not above this over the grid size, on the
         !! guess density, are dropped once per SCF; zero or negative keeps the whole grid. The
         !! factory fills it from the deck, whose default is 1e-7.
      integer :: block_size = -1
         !! Grid points per block; -1 keeps the backend default.
      logical :: use_dispersion = .false.
         !! Add empirical dispersion correction
      character(len=16) :: dispersion_type = "d3bj"
         !! Which correction, in the spelling `keywords.dft.dispersion` uses:
         !! "d3bj" or "d4". See `DISPERSION_KINDS` in `mqc_dispersion_names`.
   end type dft_options_t

   type, extends(qc_method_t) :: dft_method_t
      !! Kohn-Sham DFT with a configurable functional and integration grid
      type(dft_options_t) :: options
   contains
      procedure :: calc_energy => dft_calc_energy
      procedure :: calc_gradient => dft_calc_gradient
      procedure :: calc_hessian => dft_calc_hessian
      procedure :: try_analytic_hessian => dft_try_analytic_hessian
      procedure :: expects_analytic_hessian => dft_expects_analytic_hessian
   end type dft_method_t

contains

   subroutine dft_calc_energy(this, fragment, result)
      !! Electronic energy of a fragment
      class(dft_method_t), intent(in) :: this
      type(physical_fragment_t), intent(in) :: fragment
      type(calculation_result_t), intent(out) :: result

      call dft_run(this, fragment, result, want_gradient=.false.)
   end subroutine dft_calc_energy

   subroutine dft_backend_settings(options, settings, error)
      !! `cuest_scf_settings_t` for a Kohn-Sham calculation
      !!
      !! What `dft_run` needs before it can dispatch to a backend: everything
      !! `apply_scf_settings`/`apply_properties_settings` copy, the functional
      !! and grid fields neither covers, `settings%backend` parsed from
      !! `options%backend`, and the refusal of a bonding analysis asked of a
      !! Kohn-Sham reference (defined only for Hartree-Fock or MCSCF). Also
      !! what the fragment solver needs to run the same reference a deck's
      !! unfragmented run would; dispersion is not part of it and stays in
      !! `dft_run`, since the fragment solver does not add it.
      type(dft_options_t), intent(in) :: options
      type(cuest_scf_settings_t), intent(out) :: settings
      type(error_t), intent(inout) :: error

      call apply_scf_settings(settings, options)
      settings%functional = options%functional
      call parse_backend_name(options%backend, settings%backend, error)
      if (error%has_error()) return
      settings%radial_points = options%radial_points
      settings%angular_points = options%angular_points
      settings%grid_level = options%grid_level
      settings%nlc_grid_level = options%nlc_grid_level
      settings%screening_tolerance = options%screening_tolerance
      settings%small_rho_cutoff = options%small_rho_cutoff
      settings%block_size = options%block_size
      ! TODO(mqc): `grid_type` is not copied here, and is read nowhere in the
      ! tree, although the factory fills it from `dft.grid_type`. A deck naming
      ! it silently gets whatever `grid_level` and the point counts above chose.
      ! The quasi-atomic bonding analysis is refused, not ignored: it is defined
      ! against a Hartree-Fock or MCSCF wavefunction, and `run_czt_hf`
      ! dispatches on the deck naming an analysis alone, so passing it on would
      ! decompose Kohn-Sham orbitals and report numbers for it. Tested on the
      ! name rather than through `bonding_analysis_kind`, which lives in a
      ! backend module this one must not depend on.
      if (len_trim(options%properties%bonding_analysis) > 0 .and. &
          trim(adjustl(options%properties%bonding_analysis)) /= "none") then
         call error%set(ERROR_VALIDATION, "the quasi-atomic bonding analysis is "// &
                        "not available for a Kohn-Sham reference: it is defined "// &
                        "against a Hartree-Fock or MCSCF wavefunction. Request it "// &
                        "on one of those instead.")
         return
      end if
      call apply_properties_settings(settings, options%properties)
   end subroutine dft_backend_settings

   subroutine dft_run(this, fragment, result, want_gradient, want_hessian)
      !! Run the SCF through whichever backend `options%backend` resolves to
      class(dft_method_t), intent(in) :: this
      type(physical_fragment_t), intent(in) :: fragment
      type(calculation_result_t), intent(inout) :: result
      logical, intent(in) :: want_gradient
      logical, intent(in), optional :: want_hessian
         !! The CPU and terco backends have an analytic Hessian, each for some
         !! of what reaches it; the backend decides, not this routine.

      type(cuest_scf_settings_t) :: settings
      type(error_t) :: backend_error
      type(error_t) :: dispersion_error
      real(dp) :: e_dispersion
      real(dp), allocatable :: g_dispersion(:, :)

      ! The empirical dispersion correction, computed before the SCF rather
      ! than after it.
      !
      ! It costs microseconds and depends on nothing but the nuclei, so running
      ! it first buys the refusals for free: an unknown correction, a functional
      ! with no published damping parameters, or a build with no dispersion
      ! library is reported before an SCF is started rather than after one has
      ! converged. The numbers are held until the backend has returned something
      ! to add them to.
      !
      ! Here rather than in a backend, because the correction is a function of
      ! the nuclei alone: cenzontle, cuEST and terco would each need the same
      ! code and could each get it subtly differently.
      e_dispersion = 0.0_dp
      if (this%options%use_dispersion) then
         ! `fragment%charge` and not zero. D4 equilibrates atomic partial
         ! charges from the total before it interpolates a single dispersion
         ! coefficient, so an ion run at neutrality returns a number that is
         ! wrong and plausible at once. D3 has no charge dependence and
         ! `dispersion_apply` drops it there. The fragment's own charge is the
         ! right one on a fragmented run too: it is the charge of the system
         ! whose nuclei are being handed over.
         if (want_gradient) then
            allocate (g_dispersion(3, fragment%n_atoms), source=0.0_dp)
            call dispersion_apply(this%options%dispersion_type, this%options%functional, &
                                  real(fragment%charge, dp), &
                                  fragment%element_numbers, fragment%coordinates, &
                                  e_dispersion, g_dispersion, dispersion_error)
         else
            call dispersion_apply(this%options%dispersion_type, this%options%functional, &
                                  real(fragment%charge, dp), &
                                  fragment%element_numbers, fragment%coordinates, &
                                  e_dispersion, error=dispersion_error)
         end if
         if (dispersion_error%has_error()) then
            call result%error%set(ERROR_VALIDATION, dispersion_error%get_message())
            result%has_error = .true.
            return
         end if
      end if

      call dft_backend_settings(this%options, settings, backend_error)
      if (backend_error%has_error()) then
         call result%error%set(ERROR_VALIDATION, backend_error%get_message())
         result%has_error = .true.
         return
      end if

      ! Which backend, and refuse a request that cannot be honoured. Asking for
      ! cuEST on a CPU-only build reaches the stub `run_cuest_scf`, which
      ! reports the missing build rather than falling through to libcint.
      ! TODO(mqc): the MP2/CC refusal below is copied from `hf_run` and is dead
      ! here -- nothing on this path ever sets `run_mp2` or `run_cc`.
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
         if (len_trim(settings%corr_aux_basis_set) > 0) then
            call result%error%set(ERROR_VALIDATION, "keywords.correlation.aux_basis was "// &
                                  "given, and backend 'cuest' fits no correlation. Remove "// &
                                  "it, or ask for backend 'libcint'.")
            result%has_error = .true.
            return
         end if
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
         ! correlation is the CPU backend's alone in the same way.
         if (trim(settings%relativistic) /= "none" .or. settings%local%enabled) then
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

      call add_dispersion(this%options%use_dispersion, e_dispersion, g_dispersion, result)
   end subroutine dft_run

   subroutine add_dispersion(requested, energy, gradient, result)
      !! Fold the dispersion correction into a result the backend has filled in
      !!
      !! Kept beside the total rather than added into `energy%scf`: the
      !! correction is not a functional of the density and converged nothing,
      !! and a total that hides it cannot be compared with a published DFT-D
      !! number or with the same geometry run without it. `energy%total()` adds
      !! it, so every consumer of the total already has it.
      !!
      !! The gradient sign is the library's, unchanged: s-dftd3 and dftd4 both
      !! return dE/dR in Hartree per Bohr, which is what `result%gradient` holds, so the two
      !! simply add. Over the fragment's own atoms, H-caps included -- the same
      !! atoms the SCF gradient covers, so the cap redistribution downstream
      !! sees one consistent gradient rather than two conventions.
      logical, intent(in) :: requested
      real(dp), intent(in) :: energy
      real(dp), allocatable, intent(in) :: gradient(:, :)
      type(calculation_result_t), intent(inout) :: result

      character(len=80) :: line

      if (.not. requested) return
      if (result%has_error) return

      result%energy%dispersion = energy
      if (result%has_gradient .and. allocated(gradient) .and. allocated(result%gradient)) then
         result%gradient = result%gradient + gradient
      end if

      ! On its own line, and unconditionally. A correction of a few millihartree
      ! that appears only inside a total is the kind of thing a run is later
      ! unable to say whether it had.
      write (line, "(a,f20.12)") "  empirical dispersion ", result%energy%dispersion
      call logger%info(trim(line))
   end subroutine add_dispersion

   subroutine dft_calc_gradient(this, fragment, result)
      !! Energy and nuclear gradient of a fragment
      class(dft_method_t), intent(in) :: this
      type(physical_fragment_t), intent(in) :: fragment
      type(calculation_result_t), intent(out) :: result

      call dft_run(this, fragment, result, want_gradient=.true.)
   end subroutine dft_calc_gradient

   subroutine dft_try_analytic_hessian(this, fragment, result)
      !! Ask the backend for the analytic Hessian; `has_hessian` is its answer
      class(dft_method_t), intent(in) :: this
      type(physical_fragment_t), intent(in) :: fragment
      type(calculation_result_t), intent(out) :: result

      ! Dispersion goes straight to finite differences, without asking the
      ! backend whether it has an analytic Hessian. Neither library's C API
      ! offers a second derivative this code could add -- s-dftd3 returns an
      ! energy, a gradient and a virial, and dftd4's only Hessian is its own
      ! numerical one -- so an analytic
      ! Kohn-Sham Hessian plus this correction would be a Hessian missing one of
      ! its terms with nothing to say so. Differencing `calc_gradient`, which
      ! does carry the correction, gives the whole thing.
      if (.not. this%options%use_dispersion) then
         call dft_run(this, fragment, result, want_gradient=.true., want_hessian=.true.)
         if (result%has_error) call suggest_numerical_hessian(result)
      end if
   end subroutine dft_try_analytic_hessian

   function dft_expects_analytic_hessian(this, fragment) result(expected)
      !! See `expects_analytic_hessian` of the base type
      !!
      !! Which double hybrids qualify is left to the backend.
      class(dft_method_t), intent(in) :: this
      type(physical_fragment_t), intent(in) :: fragment
      logical :: expected

      expected = reference_has_analytic_hessian(this%options, fragment) &
                 .and. .not. this%options%use_dispersion
   end function dft_expects_analytic_hessian

   subroutine dft_calc_hessian(this, fragment, result)
      !! The analytic Hessian where there is one, central differences otherwise
      !!
      !! The same shape as `hf_calc_hessian`: the request goes down and
      !! `has_hessian` comes back, true meaning it was computed and false with
      !! no error meaning it was declined and finite differences take over.
      !! Which functionals qualify is a fact about the backend, not about
      !! anything visible here.
      class(dft_method_t), intent(in) :: this
      type(physical_fragment_t), intent(in) :: fragment
      type(calculation_result_t), intent(out) :: result

      type(dft_method_t) :: unpruned

      ! Differences are taken between runs on a grid that is not pruned. Which
      ! points `small_rho_cutoff` removes depends on the geometry, so each
      ! displaced run would integrate on a different point set and the
      ! difference would carry a step the size of the pruning error.
      unpruned = this
      unpruned%options%small_rho_cutoff = 0.0_dp

      ! `keywords.hessian.method = "numerical"` differences energies, which
      ! carry the dispersion correction as they carry everything else, so
      ! there is nothing to ask the backend and no gradient to run.
      if (this%options%hessian_method == HESSIAN_METHOD_NUMERICAL) then
         call finite_difference_hessian_energies(unpruned, fragment, result, verbose=this%options%verbose, &
                                                 displacement_in=this%options%hessian_displacement)
         return
      end if

      call this%try_analytic_hessian(fragment, result)
      if (result%has_error .or. result%has_hessian) return

      ! Declined. The finite-difference path runs its own reference point, so
      ! nothing computed above is reusable.
      call result%destroy()
      call finite_difference_hessian(unpruned, fragment, result, verbose=this%options%verbose, &
                                     displacement_in=this%options%hessian_displacement)
      call suggest_numerical_hessian(result)
   end subroutine dft_calc_hessian

end module mqc_method_dft
