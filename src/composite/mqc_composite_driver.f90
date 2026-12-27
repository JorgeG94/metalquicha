!! Geometry, frequencies and single points, put together into one energy
module mqc_composite_driver
   !! `driver: "Composite"`: RI-MP2 for the geometry, the frequencies and the
   !! basis set limit, RI-CCSD(T) in a small basis for what RI-MP2 misses.
   !!
   !! Like an optimization, this is a sequence of calculations and sits above
   !! `run_calculation`; `main` dispatches to it.
   !!
   !! **MPI shape.** Every rank calls this. The optimization and the Hessian
   !! use all of them. A single point runs on rank 0, so the energies, the
   !! thermochemistry and the output exist there alone.
   use pic_types, only: dp, int32
   use pic_logger, only: logger => global_logger
   use pic_io, only: to_char
   use pic_mpi_lib, only: bcast
   use mqc_basis_utils, only: find_basis_file
   use mqc_calc_types, only: CALC_TYPE_ENERGY, CALC_TYPE_HESSIAN, CALC_TYPE_OPTIMIZE
   use mqc_cgto, only: molecular_basis_type
   use mqc_composite_output, only: composite_record_t, print_composite_report, &
                                   write_composite_json
   use mqc_composite_types, only: cardinal_number, fitting_set
   use mqc_config_adapter, only: driver_config_t
   use mqc_config_types, only: bond_t
   use mqc_driver, only: run_calculation
   use mqc_elements, only: core_orbital_count, element_number_to_symbol
   use mqc_error, only: error_t, ERROR_GENERIC, ERROR_VALIDATION
   use mqc_geometry_optimizer, only: run_geometry_optimization
   use mqc_json_basis_reader, only: build_molecular_basis_json
   use mqc_method_types, only: METHOD_TYPE_CCSD_T, METHOD_TYPE_MP2
   use mqc_optimizer_types, only: OPT_TARGET_SADDLE
   use mqc_physical_fragment, only: system_geometry_t
   use mqc_resources, only: resources_t
   use mqc_result_types, only: calculation_result_t
   use mqc_thermochemistry, only: compute_thermochemistry
   use mqc_vibrational_analysis, only: compute_vibrational_analysis
   implicit none
   private

   public :: run_composite

   real(dp), parameter :: ZERO_FREQ_CM = 10.0_dp
      !! Below this a projected mode is a translation or a rotation, the number
      !! the thermochemistry leaves modes out by.

contains

   subroutine run_composite(resources, config, sys_geom, bonds, error)
      !! Run the whole recipe on `sys_geom`, moving it if it is optimized
      type(resources_t), intent(in) :: resources
      type(driver_config_t), intent(in) :: config
      type(system_geometry_t), intent(inout) :: sys_geom
      type(bond_t), intent(in), optional :: bonds(:)
      type(error_t), intent(inout) :: error

      type(composite_record_t) :: record
      type(driver_config_t) :: step
      logical :: is_root, one_atom

      is_root = resources%mpi_comms%world_comm%rank() == 0
      one_atom = sys_geom%total_atoms == 1

      call check_system(config, sys_geom, error)
      if (error%has_error()) return

      record%settings = config%composite
      record%geometry_level = "RI-MP2/"//trim(config%method_config%basis_set)

      ! An atom has nothing to optimize and no frequencies.
      if (config%composite%optimize .and. .not. one_atom) then
         if (is_root) call announce("geometry, "//record%geometry_level)
         step = config
         step%calc_type = CALC_TYPE_OPTIMIZE
         call run_geometry_optimization(resources, step, sys_geom, bonds, error)
         if (error%has_error()) return
         call share_coordinates(resources, sys_geom)
         record%optimized = .true.
      end if

      if (config%composite%frequencies) then
         call run_frequencies(resources, config, sys_geom, bonds, record, error)
         if (error%has_error()) return
      end if

      call run_energies(resources, config, sys_geom, bonds, record, error)
      if (error%has_error()) return

      if (.not. is_root) return
      call print_composite_report(record)
      if (.not. config%skip_json_output) call write_composite_json(record, sys_geom, error)
   end subroutine run_composite

   subroutine share_coordinates(resources, sys_geom)
      !! Give every rank the coordinates of rank 0
      !!
      !! The optimizer leaves the optimized ones on rank 0 alone, and a Hessian
      !! over several ranks displaces each rank's own copy.
      type(resources_t), intent(in) :: resources
      type(system_geometry_t), intent(inout) :: sys_geom

      real(dp), allocatable :: flat(:)   !! pic-mpi broadcasts rank-1 arrays only

      flat = reshape(sys_geom%coordinates, [size(sys_geom%coordinates)])
      call bcast(resources%mpi_comms%world_comm, flat, size(flat, kind=int32), 0_int32)
      sys_geom%coordinates = reshape(flat, shape(sys_geom%coordinates))
   end subroutine share_coordinates

   subroutine check_system(config, sys_geom, error)
      !! Refuse, before any step is paid for, a molecule a later step cannot take
      type(driver_config_t), intent(in) :: config
      type(system_geometry_t), intent(in) :: sys_geom
      type(error_t), intent(inout) :: error

      integer :: n_electrons

      n_electrons = sum(sys_geom%element_numbers) - sys_geom%charge
      if (sys_geom%multiplicity /= 1 .or. mod(n_electrons, 2) /= 0) then
         call error%set(ERROR_VALIDATION, 'driver "Composite" is implemented for closed '// &
                        "shells only: RI-CCSD(T) has no unrestricted form here")
         return
      end if

      associate (s => config%composite)
         call check_basis_pair(sys_geom, trim(s%cbs_basis(1)), error)
         if (.not. error%has_error()) call check_basis_pair(sys_geom, trim(s%cbs_basis(2)), error)
         if (.not. error%has_error()) call check_basis_pair(sys_geom, trim(s%cc_basis), error)
         if (.not. error%has_error() .and. wants_core(config, sys_geom)) then
            call check_basis_pair(sys_geom, trim(s%core_valence_basis), error)
            if (error%has_error()) then
               call error%add_context("keywords.composite.core_valence (false leaves the core out)")
            end if
         end if
      end associate
   end subroutine check_system

   pure function wants_core(config, sys_geom) result(yes)
      !! Whether there is a core to correlate and the deck wants it done
      type(driver_config_t), intent(in) :: config
      type(system_geometry_t), intent(in) :: sys_geom
      logical :: yes

      yes = config%composite%core_valence .and. core_orbital_count(sys_geom%element_numbers) > 0
   end function wants_core

   subroutine check_basis_pair(sys_geom, basis_name, error)
      !! Whether an orbital set and its fitting set exist for every element
      type(system_geometry_t), intent(in) :: sys_geom
      character(len=*), intent(in) :: basis_name
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: path, name
      character(len=2), allocatable :: symbols(:)
      type(molecular_basis_type) :: basis
      type(error_t) :: read_error
      integer :: i

      allocate (symbols(sys_geom%total_atoms))
      do i = 1, sys_geom%total_atoms
         symbols(i) = element_number_to_symbol(sys_geom%element_numbers(i))
      end do

      do i = 1, 2
         name = basis_name
         if (i == 2) name = fitting_set(basis_name)
         call find_basis_file(name, path, read_error)
         if (.not. read_error%has_error()) then
            call build_molecular_basis_json(path, symbols, basis, read_error)
            call basis%destroy()
         end if
         if (read_error%has_error()) then
            call error%set(ERROR_VALIDATION, "the composite energy needs the basis set '"// &
                           name//"': "//read_error%get_message())
            return
         end if
      end do
   end subroutine check_basis_pair

   subroutine run_frequencies(resources, config, sys_geom, bonds, record, error)
      !! The Hessian at the level of `model`, and the thermochemistry from it
      type(resources_t), intent(in) :: resources
      type(driver_config_t), intent(in) :: config
      type(system_geometry_t), intent(in) :: sys_geom
      type(bond_t), intent(in), optional :: bonds(:)
      type(composite_record_t), intent(inout) :: record
      type(error_t), intent(inout) :: error

      type(driver_config_t) :: step
      type(calculation_result_t) :: result
      real(dp), allocatable :: all_modes(:), reduced_masses(:), force_constants(:), modes(:, :)
      integer :: n_imaginary, n_wanted
      logical :: is_root

      is_root = resources%mpi_comms%world_comm%rank() == 0

      if (sys_geom%total_atoms == 1) then
         allocate (record%frequencies(0))
      else
         if (is_root) then
            call announce("frequencies, "//record%geometry_level)
            if (.not. record%optimized) then
               call logger%warning("  keywords.composite.optimize is off: the frequencies "// &
                                   "mean nothing unless this geometry is already a "// &
                                   "stationary point of "//record%geometry_level)
            end if
         end if
         step = config
         step%calc_type = CALC_TYPE_HESSIAN
         call run_calculation(resources, step, sys_geom, bonds, result_out=result, &
                              write_output=.false.)
         if (.not. is_root) return
         if (result%has_error .or. .not. result%has_hessian) then
            call error%set(ERROR_GENERIC, "the Hessian of the composite calculation failed")
            return
         end if
         call compute_vibrational_analysis(result%hessian, sys_geom%element_numbers, all_modes, &
                                           reduced_masses, force_constants, modes, &
                                           coordinates=sys_geom%coordinates, &
                                           project_trans_rot=.true.)
         if (.not. allocated(all_modes)) then
            call error%set(ERROR_GENERIC, "the Hessian of the composite calculation gave no "// &
                           "frequencies")
            return
         end if
         record%frequencies = pack(all_modes, abs(all_modes) >= ZERO_FREQ_CM)
      end if
      if (.not. is_root) return

      call compute_thermochemistry(sys_geom%coordinates, sys_geom%element_numbers, &
                                   config%composite%frequency_scale*record%frequencies, &
                                   sys_geom%total_atoms, size(record%frequencies), record%thermo, &
                                   temperature=config%hessian%temperature, &
                                   pressure=config%hessian%pressure, &
                                   symmetry_number=config%composite%symmetry_number, &
                                   spin_multiplicity=sys_geom%multiplicity)
      record%has_thermochemistry = .true.

      n_imaginary = count(record%frequencies < 0.0_dp)
      n_wanted = 0
      if (config%optimization%target == OPT_TARGET_SADDLE) n_wanted = 1
      if (n_imaginary /= n_wanted) then
         call logger%warning("  "//to_char(n_imaginary)//" imaginary frequencies where "// &
                             to_char(n_wanted)//" belong: the zero-point and thermal "// &
                             "corrections are not those of the structure asked for")
      end if
   end subroutine run_frequencies

   subroutine run_energies(resources, config, sys_geom, bonds, record, error)
      !! Every single point of the recipe, into `record%energies`
      type(resources_t), intent(in) :: resources
      type(driver_config_t), intent(in) :: config
      type(system_geometry_t), intent(in) :: sys_geom
      type(bond_t), intent(in), optional :: bonds(:)
      type(composite_record_t), intent(inout) :: record
      type(error_t), intent(inout) :: error

      real(dp) :: hf
      integer :: i

      associate (s => config%composite, e => record%energies)
         do i = 1, 2
            call single_point(METHOD_TYPE_MP2, s%cbs_basis(i), .true., e%hf(i), e%mp2(i))
            if (error%has_error()) return
         end do
         call e%extrapolate(cardinal_number(s%cbs_basis(1)), cardinal_number(s%cbs_basis(2)))

         call single_point(METHOD_TYPE_MP2, s%cc_basis, .true., hf, e%mp2_small)
         if (error%has_error()) return
         call single_point(METHOD_TYPE_CCSD_T, s%cc_basis, .true., hf, e%ccsd_t_small)
         if (error%has_error()) return

         if (wants_core(config, sys_geom)) then
            call single_point(METHOD_TYPE_MP2, s%core_valence_basis, .true., hf, e%mp2_valence)
            if (error%has_error()) return
            call single_point(METHOD_TYPE_MP2, s%core_valence_basis, .false., hf, e%mp2_all)
            if (error%has_error()) return
            e%has_core_valence = .true.
         end if
      end associate

   contains

      subroutine single_point(method, basis_name, freeze_core, e_hf, e_correlation)
         !! One fitted correlated energy over an exact Hartree-Fock reference
         integer(int32), intent(in) :: method   !! `METHOD_TYPE_MP2` or `METHOD_TYPE_CCSD_T`
         character(len=*), intent(in) :: basis_name
         logical, intent(in) :: freeze_core
         real(dp), intent(out) :: e_hf, e_correlation   !! Hartree

         type(driver_config_t) :: step
         type(calculation_result_t) :: result
         character(len=:), allocatable :: label

         e_hf = 0.0_dp
         e_correlation = 0.0_dp

         label = "RI-MP2/"//trim(basis_name)
         if (method == METHOD_TYPE_CCSD_T) label = "RI-CCSD(T)/"//trim(basis_name)
         if (.not. freeze_core) label = label//", all electrons"
         if (resources%mpi_comms%world_comm%rank() == 0) call announce(label)

         step = config
         step%calc_type = CALC_TYPE_ENERGY
         step%method_config%method_type = method
         step%method_config%basis_set = basis_name
         step%method_config%scf%aux_basis_set = ""
         step%method_config%scf%aux_basis_named = .false.
         step%method_config%corr%use_df = .true.
         step%method_config%corr%aux_basis_set = fitting_set(basis_name)
         step%method_config%corr%freeze_core = freeze_core
         step%method_config%cc%include_triples = .true.
         call run_calculation(resources, step, sys_geom, bonds, result_out=result, &
                              write_output=.false.)
         if (resources%mpi_comms%world_comm%rank() /= 0) return
         if (result%has_error .or. .not. result%has_energy) then
            call error%set(ERROR_GENERIC, "the "//label//" step of the composite energy failed")
            return
         end if

         e_hf = result%energy%scf
         if (method == METHOD_TYPE_CCSD_T) then
            e_correlation = result%energy%cc%total()
         else
            e_correlation = result%energy%mp2%total()
         end if
      end subroutine single_point

   end subroutine run_energies

   subroutine announce(what)
      !! Say which step of the recipe is starting
      character(len=*), intent(in) :: what

      call logger%large_info(" ")
      call logger%large_info("Composite step: "//what)
   end subroutine announce

end module mqc_composite_driver
