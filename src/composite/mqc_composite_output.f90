!! The report and the output document of a composite calculation
module mqc_composite_output
   !! Prints the terms of a composite energy and writes them to
   !! `output_<name>.json`.
   use pic_types, only: dp
   use pic_logger, only: logger => global_logger
   use json_module, only: json_core, json_value
   use mqc_composite_types, only: composite_settings_t, composite_energies_t
   use mqc_elements, only: element_number_to_symbol
   use mqc_error, only: error_t, ERROR_IO
   use mqc_io_helpers, only: get_basename, get_output_json_filename
   use mqc_physical_fragment, only: system_geometry_t, to_angstrom
   use mqc_program_limits, only: JSON_REAL_FORMAT
   use mqc_thermochemistry, only: thermochemistry_result_t
   implicit none
   private

   public :: composite_record_t
   public :: print_composite_report
   public :: write_composite_json

   type :: composite_record_t
      !! Everything a composite run is worth reporting afterwards
      type(composite_settings_t) :: settings
      type(composite_energies_t) :: energies
      character(len=:), allocatable :: geometry_level
         !! Method and basis of the geometry and the frequencies
      logical :: optimized = .false.
      logical :: has_thermochemistry = .false.
      type(thermochemistry_result_t) :: thermo
         !! From the scaled frequencies
      real(dp), allocatable :: frequencies(:)
         !! Harmonic, unscaled, cm-1, without translations and rotations;
         !! an imaginary one is negative
   end type composite_record_t

contains

   subroutine print_composite_report(record)
      !! The terms, their sum, and the thermochemistry built on it
      type(composite_record_t), intent(in) :: record

      character(len=128) :: line
      real(dp) :: electronic

      electronic = record%energies%total()

      call logger%info(" ")
      call logger%info("============================================")
      call logger%info("Composite energy (Hartree)")
      call logger%info("============================================")
      associate (e => record%energies, s => record%settings)
         call row("E(HF), "//trim(s%cbs_basis(1)), e%hf(1))
         call row("E(HF), "//trim(s%cbs_basis(2)), e%hf(2))
         call row("Ecorr(RI-MP2), "//trim(s%cbs_basis(1)), e%mp2(1))
         call row("Ecorr(RI-MP2), "//trim(s%cbs_basis(2)), e%mp2(2))
         call row("Ecorr(RI-MP2), "//trim(s%cc_basis), e%mp2_small)
         call row("Ecorr(RI-CCSD(T)), "//trim(s%cc_basis), e%ccsd_t_small)
         call logger%info("  "//repeat("-", 62))
         call row("E(HF), basis set limit", e%hf_cbs)
         call row("Ecorr(RI-MP2), basis set limit", e%mp2_cbs)
         call row("RI-CCSD(T) - RI-MP2", e%delta_cc())
         if (e%has_core_valence) call row("Core correlation (RI-MP2)", e%delta_core())
         call logger%info("  "//repeat("-", 62))
         call row("Composite electronic energy", electronic)
      end associate

      if (record%has_thermochemistry) then
         associate (t => record%thermo)
            call logger%info(" ")
            write (line, "(a,f8.5)") "  Frequencies scaled by ", record%settings%frequency_scale
            call logger%info(trim(line))
            if (size(record%frequencies) > 0 .and. &
                abs(record%settings%frequency_scale - 1.0_dp) < epsilon(1.0_dp)) then
               call logger%warning("  the zero-point energy is harmonic and unscaled; set "// &
                                   "keywords.composite.frequency_scale to correct it")
            end if
            write (line, "(a,f8.2,a,f8.4,a,i0)") "  T = ", t%temperature, " K, P = ", &
               t%pressure, " atm, symmetry number ", t%symmetry_number
            call logger%info(trim(line))
            call row("Zero-point energy", t%zpe_hartree)
            call row("E(0 K)", electronic + t%zpe_hartree)
            call row("E(T)", electronic + t%thermal_correction_energy)
            call row("H(T)", electronic + t%thermal_correction_enthalpy)
            call row("G(T)", electronic + t%thermal_correction_gibbs)
         end associate
      end if
      call logger%info("============================================")
      call logger%info(" ")

   contains

      subroutine row(label, value)
         !! One line of the table
         character(len=*), intent(in) :: label
         real(dp), intent(in) :: value

         character(len=128) :: text

         write (text, "(2x,a,t44,f20.10)") label, value
         call logger%info(trim(text))
      end subroutine row

   end subroutine print_composite_report

   subroutine write_composite_json(record, sys_geom, error)
      !! Write `output_<name>.json`, replacing what an earlier step left there
      !!
      !! `total_energy` is the composite electronic energy.
      type(composite_record_t), intent(in) :: record
      type(system_geometry_t), intent(in) :: sys_geom
      type(error_t), intent(inout) :: error

      type(json_core) :: json
      type(json_value), pointer :: root, main_obj, comp, part, symbols
      character(len=:), allocatable :: path
      real(dp) :: electronic
      integer :: i, j
      logical :: failed

      electronic = record%energies%total()
      path = trim(get_output_json_filename())

      call json%initialize(real_format=JSON_REAL_FORMAT)
      call json%create_object(root, "")
      call json%create_object(main_obj, trim(get_basename()))
      call json%add(root, main_obj)
      call json%add(main_obj, "total_energy", electronic)

      call json%create_object(comp, "composite")
      call json%add(main_obj, comp)
      if (allocated(record%geometry_level)) then
         call json%add(comp, "geometry_level", record%geometry_level)
      end if
      call json%add(comp, "geometry_optimized", record%optimized)

      associate (e => record%energies, s => record%settings)
         call json%create_object(part, "hf")
         call json%add(comp, part)
         call json%add(part, trim(s%cbs_basis(1)), e%hf(1))
         call json%add(part, trim(s%cbs_basis(2)), e%hf(2))
         call json%add(part, "limit", e%hf_cbs)
         nullify (part)

         call json%create_object(part, "mp2_correlation")
         call json%add(comp, part)
         call json%add(part, trim(s%cbs_basis(1)), e%mp2(1))
         call json%add(part, trim(s%cbs_basis(2)), e%mp2(2))
         call json%add(part, "limit", e%mp2_cbs)
         nullify (part)

         call json%create_object(part, "ccsd_t_correction")
         call json%add(comp, part)
         call json%add(part, "basis", trim(s%cc_basis))
         call json%add(part, "ccsd_t_correlation", e%ccsd_t_small)
         call json%add(part, "mp2_correlation", e%mp2_small)
         call json%add(part, "value", e%delta_cc())
         nullify (part)

         if (e%has_core_valence) then
            call json%create_object(part, "core_valence_correction")
            call json%add(comp, part)
            call json%add(part, "basis", trim(s%core_valence_basis))
            call json%add(part, "mp2_correlation_all_electron", e%mp2_all)
            call json%add(part, "mp2_correlation_frozen_core", e%mp2_valence)
            call json%add(part, "value", e%delta_core())
            nullify (part)
         end if
      end associate

      if (record%has_thermochemistry) then
         call json%create_object(part, "thermochemistry")
         call json%add(comp, part)
         associate (t => record%thermo)
            call json%add(part, "temperature_kelvin", t%temperature)
            call json%add(part, "pressure_atm", t%pressure)
            call json%add(part, "symmetry_number", t%symmetry_number)
            call json%add(part, "frequency_scale", record%settings%frequency_scale)
            if (allocated(record%frequencies)) then
               call json%add(part, "harmonic_frequencies_cm1", record%frequencies)
            end if
            call json%add(part, "imaginary_frequencies", t%n_imag_freqs)
            call json%add(part, "zero_point_energy", t%zpe_hartree)
            call json%add(part, "energy_0k", electronic + t%zpe_hartree)
            call json%add(part, "energy", electronic + t%thermal_correction_energy)
            call json%add(part, "enthalpy", electronic + t%thermal_correction_enthalpy)
            call json%add(part, "gibbs_energy", electronic + t%thermal_correction_gibbs)
         end associate
         nullify (part)
      end if

      call json%create_object(part, "geometry")
      call json%add(comp, part)
      call json%add(part, "units", "angstrom")
      call json%create_array(symbols, "symbols")
      call json%add(part, symbols)
      do i = 1, sys_geom%total_atoms
         call json%add(symbols, "", trim(element_number_to_symbol(sys_geom%element_numbers(i))))
      end do
      call json%add(part, "coordinates", &
                    [((to_angstrom(sys_geom%coordinates(j, i)), j=1, 3), i=1, sys_geom%total_atoms)])

      call json%print(root, path)
      failed = json%failed()
      call json%destroy(root)
      if (failed) then
         call error%set(ERROR_IO, "Could not write the composite energy to "//path)
         return
      end if
      call logger%info("JSON output written to "//path)
   end subroutine write_composite_json

end module mqc_composite_output
