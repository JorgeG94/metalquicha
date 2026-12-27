!! Real terco bridge, compiled only by CMake with the backend
module mqc_terco_bridge
   !! Forwards to the terco driver. The stub form of this module, in
   !! `src/methods/stubs/mqc_terco_bridge_stub.f90`, is what every other build
   !! compiles; CMake compiles this one instead when MQC_ENABLE_TERCO is ON, so
   !! the method files see a working `run_terco_scf` without any preprocessor
   !! conditionals of their own.
   use pic_types, only: dp
   use mqc_error, only: error_t
   use mqc_program_limits, only: N_EFP_TERMS
   use mqc_rigid_gradient, only: rigid_gradient_t
   use mqc_cuest_iface, only: cuest_scf_settings_t
   use mqc_physical_fragment, only: physical_fragment_t
   use mqc_result_types, only: calculation_result_t
   use mqc_terco_driver, only: driver_run_terco_scf => run_terco_scf
   use mqc_terco_efp, only: efp_run_terco_efp => run_terco_efp, &
                            efp_release_terco_efp => release_terco_efp
   implicit none
   private

   public :: run_terco_scf
   public :: run_terco_efp, release_terco_efp
   public :: terco_backend_available

contains

   pure function terco_backend_available() result(available)
      !! .true. -- this build has terco
      !!
      !! The stub next door answers .false., so the question is a property of
      !! the binary that linked rather than of the flags somebody believes they
      !! configured with.
      logical :: available

      available = .true.
   end function terco_backend_available

   subroutine run_terco_scf(settings, fragment, result, want_gradient, want_hessian)
      !! Hand the calculation to the terco driver
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      type(calculation_result_t), intent(inout) :: result
      logical, intent(in), optional :: want_gradient
      logical, intent(in), optional :: want_hessian

      call driver_run_terco_scf(settings, fragment, result, want_gradient, want_hessian)
   end subroutine run_terco_scf

   subroutine run_terco_efp(potentials, fragment_sizes, fragment_atoms, coordinates, terms, &
                            error, gradient, atom_gradient)
      !! Hand the fragments to terco
      character(len=*), intent(in) :: potentials(:)     !! One file per fragment
      integer, intent(in) :: fragment_sizes(:)
      integer, intent(in) :: fragment_atoms(:, :)       !! (max atoms, fragments), 0-based
      real(dp), intent(in) :: coordinates(:, :)         !! (3, n_atoms), Bohr
      real(dp), intent(out) :: terms(N_EFP_TERMS)       !! Hartree, the total last
      type(error_t), intent(inout) :: error
      type(rigid_gradient_t), intent(out), optional :: gradient
      real(dp), allocatable, intent(out), optional :: atom_gradient(:, :)

      call efp_run_terco_efp(potentials, fragment_sizes, fragment_atoms, coordinates, terms, &
                             error, gradient, atom_gradient)
   end subroutine run_terco_efp

   subroutine release_terco_efp()
      !! Let go of the potentials `run_terco_efp` keeps on the device

      call efp_release_terco_efp()
   end subroutine release_terco_efp

end module mqc_terco_bridge
