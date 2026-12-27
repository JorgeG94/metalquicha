!! Generalized Many-Body Expansion (GMBE) fragment distribution module
module mqc_gmbe_fragment_distribution_scheme
   !! Serial and MPI-parallel evaluation of a GMBE PIE term list, and the
   !! accumulation of the results back into one energy, gradient or Hessian.
   use pic_types, only: int32, int64, dp
   use pic_timer, only: timer_type
   use mqc_calc_types, only: CALC_TYPE_GRADIENT
   use pic_mpi_lib, only: comm_t, send, recv, isend, irecv, &
                          wait, iprobe, MPI_Status, request_t, MPI_ANY_SOURCE, MPI_ANY_TAG
   use mqc_abort, only: abort_run
   use pic_logger, only: logger => global_logger
   use pic_io, only: to_char
   use mqc_mpi_tags, only: TAG_WORKER_REQUEST, TAG_WORKER_FRAGMENT, TAG_WORKER_FINISH, &
                           TAG_WORKER_SCALAR_RESULT, &
                           TAG_NODE_REQUEST, TAG_NODE_FRAGMENT, TAG_NODE_FINISH, &
                           TAG_NODE_SCALAR_RESULT, &
                           TAG_GROUP_ASSIGN, TAG_GROUP_POLYMERS, TAG_GROUP_RESULT, TAG_GROUP_DONE
   use mqc_physical_fragment, only: system_geometry_t, physical_fragment_t, build_fragment_from_indices, &
                                    build_fragment_from_atom_list, accumulate_fragment_shielding
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_result_types, only: calculation_result_t, result_send, result_isend, &
                               result_recv, result_irecv, mbe_result_t
   use mqc_mbe_fragment_distribution_scheme, only: do_fragment_work
   use mqc_method_base, only: qc_method_t
   use mqc_method_config, only: method_config_t
   use mqc_method_factory, only: create_method
   use mqc_json_output_types, only: json_output_data_t, OUTPUT_MODE_GMBE_PIE
   use mqc_vibrational_analysis, only: compute_vibrational_analysis, print_vibrational_analysis
   use mqc_thermochemistry, only: thermochemistry_result_t, compute_thermochemistry
   use mqc_calculation_defaults, only: FRAGMENT_TYPE_ATOMS, DISP_WHOLE_FRAGMENT, HESSIAN_METHOD_NUMERICAL, &
                                       TASK_WHOLE
   use mqc_program_limits, only: GROUP_RESULT_BATCH_SIZE
   use mqc_work_queue, only: queue_t, queue_init_from_list, queue_pop, queue_is_empty
   use mqc_group_shard_io, only: send_group_assignment_matrix, receive_group_assignment_matrix
   use mqc_group_batching, only: flush_group_results, handle_local_worker_results_to_batch, &
                                 handle_node_results_to_batch, handle_group_results
   implicit none

   integer, parameter :: N_TERM_PAYLOAD_MSGS = 5
      !! Messages in one term payload: term index, fragment type, atom count,
      !! atom list, displacement code.
   private

   ! Public interface
   public :: serial_gmbe_pie_processor  !! PIE-based serial processor
   public :: gmbe_pie_coordinator  !! PIE-based MPI coordinator
   public :: gmbe_group_global_coordinator
   public :: assemble_pie_shieldings  !! Shieldings of the system from those of the PIE terms

contains

   subroutine serial_gmbe_pie_processor(pie_atom_sets, pie_coefficients, n_pie_terms, &
                                        sys_geom, method_config, calc_type, json_data)
      !! Evaluate every PIE term on one rank and sum them with their coefficients
      !!
      !! Energy, gradient or Hessian, by `calc_type`. Bonds come from
      !! `sys_geom%bonds`; `json_data`, when present, is filled for the caller
      !! to write.
      use mqc_calc_types, only: CALC_TYPE_GRADIENT, CALC_TYPE_HESSIAN, CALC_TYPE_ENERGY, calc_type_to_string
      use mqc_physical_fragment, only: redistribute_cap_gradients, redistribute_cap_hessian, &
                                       redistribute_cap_dipole_derivatives
      use mqc_error, only: error_t
      use pic_logger, only: info_level
      integer, intent(in) :: pie_atom_sets(:, :)  !! Unique atom sets (max_atoms, n_pie_terms)
      integer, intent(in) :: pie_coefficients(:)  !! PIE coefficient for each term
      integer(int64), intent(in) :: n_pie_terms
      type(system_geometry_t), intent(in) :: sys_geom
      type(method_config_t), intent(in) :: method_config  !! Method configuration
      integer(int32), intent(in) :: calc_type
      type(json_output_data_t), intent(out), optional :: json_data  !! JSON output data

      type(physical_fragment_t) :: phys_frag
      type(calculation_result_t), allocatable :: results(:)
      type(error_t) :: error
      integer :: n_atoms, max_atoms, iatom, current_log_level, hess_dim
      integer(int64) :: term_idx
      integer, allocatable :: atom_list(:)
      real(dp) :: total_energy, term_energy
      real(dp), allocatable :: pie_energies(:)  !! Store individual energies for JSON output
      real(dp), allocatable :: total_gradient(:, :)  !! Total gradient (3, total_atoms)
      real(dp), allocatable :: term_gradient(:, :)  !! Temporary gradient for each term
      real(dp), allocatable :: total_hessian(:, :)  !! Total Hessian (3*total_atoms, 3*total_atoms)
      real(dp), allocatable :: term_hessian(:, :)  !! Temporary Hessian for each term
      real(dp), allocatable :: total_dipole_derivs(:, :)  !! Total dipole derivatives (3, 3*total_atoms)
      real(dp), allocatable :: term_dipole_derivs(:, :)   !! Temporary dipole derivatives for each term
      real(dp), allocatable :: ir_intensities(:)          !! IR intensities in km/mol
      integer :: coeff

      if (int(size(pie_atom_sets, 2), int64) < n_pie_terms .or. &
          int(size(pie_coefficients), int64) < n_pie_terms) then
         call logger%error("PIE term arrays are smaller than n_pie_terms")
         error stop "Invalid PIE term array sizes"
      end if

      call logger%info("Processing "//to_char(n_pie_terms)//" unique PIE terms...")
      call logger%info("  Calculation type: "//calc_type_to_string(calc_type))

      total_energy = 0.0_dp
      max_atoms = size(pie_atom_sets, 1)
      allocate (pie_energies(n_pie_terms))
      allocate (results(n_pie_terms))

      ! Allocate gradient and Hessian arrays if needed
      if (calc_type == CALC_TYPE_GRADIENT .or. calc_type == CALC_TYPE_HESSIAN) then
         allocate (total_gradient(3, sys_geom%total_atoms))
         allocate (term_gradient(3, sys_geom%total_atoms))
         total_gradient = 0.0_dp
      end if

      if (calc_type == CALC_TYPE_HESSIAN) then
         hess_dim = 3*sys_geom%total_atoms
         allocate (total_hessian(hess_dim, hess_dim))
         allocate (term_hessian(hess_dim, hess_dim))
         total_hessian = 0.0_dp
         ! Allocate dipole derivative arrays for IR intensities
         allocate (total_dipole_derivs(3, hess_dim))
         allocate (term_dipole_derivs(3, hess_dim))
         total_dipole_derivs = 0.0_dp
      end if

      ! Terms run one at a time here, so leave the thread count alone and let
      ! each method's own threading use the whole machine, the same way the
      ! serial MBE processor and the unfragmented path do.
      do term_idx = 1_int64, n_pie_terms
         coeff = pie_coefficients(term_idx)

         ! Skip terms with zero coefficient (shouldn't happen, but safety check)
         if (coeff == 0) then
            pie_energies(term_idx) = 0.0_dp  ! Mark as skipped
            cycle
         end if

         ! Extract atom list for this term
         n_atoms = 0
         do while (n_atoms < max_atoms .and. pie_atom_sets(n_atoms + 1, term_idx) >= 0)
            n_atoms = n_atoms + 1
         end do

         if (n_atoms == 0) then
            pie_energies(term_idx) = 0.0_dp  ! Mark as skipped
            cycle
         end if

         allocate (atom_list(n_atoms))
         atom_list = pie_atom_sets(1:n_atoms, term_idx)

         ! Build fragment from atom list
         call build_fragment_from_atom_list(sys_geom, atom_list, n_atoms, phys_frag, error, sys_geom%bonds)
         if (error%has_error()) then
            call logger%error(error%get_full_trace())
            error stop "Failed to build intersection fragment"
         end if

         ! Compute energy (and gradient if requested)
         call do_fragment_work(term_idx, results(term_idx), method_config, phys_frag, calc_type)

         ! Check for calculation errors
         if (results(term_idx)%has_error) then
            call logger%error("PIE term "//to_char(term_idx)//" calculation failed: "// &
                              results(term_idx)%error%get_message())
            error stop "PIE term calculation failed in serial processing"
         end if

         term_energy = results(term_idx)%energy%total()

         ! Store energy for JSON output
         pie_energies(term_idx) = term_energy

         ! Accumulate with PIE coefficient
         total_energy = total_energy + real(coeff, dp)*term_energy

         ! Accumulate gradient if present
         if ((calc_type == CALC_TYPE_GRADIENT .or. calc_type == CALC_TYPE_HESSIAN) .and. &
             results(term_idx)%has_gradient) then
            ! Map fragment gradient to system coordinates with proper cap handling
            term_gradient = 0.0_dp
            call redistribute_cap_gradients(phys_frag, results(term_idx)%gradient, term_gradient)

            ! Accumulate with PIE coefficient
            total_gradient = total_gradient + real(coeff, dp)*term_gradient
         end if

         ! Accumulate Hessian if present
         if (calc_type == CALC_TYPE_HESSIAN .and. results(term_idx)%has_hessian) then
            ! Map fragment Hessian to system coordinates with proper cap handling
            term_hessian = 0.0_dp
            call redistribute_cap_hessian(phys_frag, results(term_idx)%hessian, term_hessian)

            ! Accumulate with PIE coefficient
            total_hessian = total_hessian + real(coeff, dp)*term_hessian

            ! Accumulate dipole derivatives if present (for IR intensities)
            if (results(term_idx)%has_dipole_derivatives) then
               term_dipole_derivs = 0.0_dp
               call redistribute_cap_dipole_derivatives(phys_frag, results(term_idx)%dipole_derivatives, &
                                                        term_dipole_derivs)
               total_dipole_derivs = total_dipole_derivs + real(coeff, dp)*term_dipole_derivs
            end if
         end if

         call logger%verbose("PIE term "//to_char(term_idx)//"/"//to_char(n_pie_terms)// &
                             ": "//to_char(n_atoms)//" atoms, coeff="//to_char(coeff)// &
                             ", E="//to_char(term_energy))

         deallocate (atom_list)
         call phys_frag%destroy()
      end do

      call logger%info(" ")
      call logger%info("GMBE PIE calculation completed successfully")
      call logger%info("Final GMBE energy: "//to_char(total_energy)//" Hartree")

      ! Print gradient info if computed
      if (calc_type == CALC_TYPE_GRADIENT .or. calc_type == CALC_TYPE_HESSIAN) then
         call logger%large_info("GMBE PIE gradient computation completed")
         call logger%info("  Total gradient norm: "//to_char(sqrt(sum(total_gradient**2))))

         ! Print detailed gradient if info level and small system
         call logger%configuration(level=current_log_level)
         if (sys_geom%total_atoms < 100) then
            call logger%large_info(" ")
            call logger%large_info("Total GMBE PIE Gradient (Hartree/Bohr):")
            do iatom = 1, sys_geom%total_atoms
               block
                  character(len=256) :: grad_line
                  write (grad_line, "(a,i5,a,3f20.12)") "  Atom ", iatom, ": ", &
                     total_gradient(1, iatom), total_gradient(2, iatom), total_gradient(3, iatom)
                  call logger%large_info(trim(grad_line))
               end block
            end do
            call logger%large_info(" ")
         end if
      end if

      ! Print Hessian info if computed
      if (calc_type == CALC_TYPE_HESSIAN) then
         call logger%info("GMBE PIE Hessian computation completed")
         call logger%info("  Total Hessian Frobenius norm: "//to_char(sqrt(sum(total_hessian**2))))

         ! Compute and print full vibrational analysis with thermochemistry
         block
            real(dp), allocatable :: frequencies(:), reduced_masses(:), force_constants(:)
            real(dp), allocatable :: cart_disp(:, :), fc_mdyne(:)
            type(thermochemistry_result_t) :: thermo_result
            type(mbe_result_t) :: gmbe_result
            integer :: n_at, n_modes

            call logger%info("  Computing vibrational analysis (projecting trans/rot modes)...")
            call compute_vibrational_analysis(total_hessian, sys_geom%element_numbers, frequencies, &
                                              reduced_masses, force_constants, cart_disp, &
                                              coordinates=sys_geom%coordinates, &
                                              project_trans_rot=.true., &
                                              force_constants_mdyne=fc_mdyne, &
                                              dipole_derivatives=total_dipole_derivs, &
                                              ir_intensities=ir_intensities)

            if (allocated(frequencies)) then
               ! Compute thermochemistry
               n_at = size(sys_geom%element_numbers)
               n_modes = size(frequencies)
               call compute_thermochemistry(sys_geom%coordinates, sys_geom%element_numbers, &
                                            frequencies, n_at, n_modes, thermo_result, &
                                            spin_multiplicity=sys_geom%multiplicity)

               ! Print vibrational analysis to log
               call print_vibrational_analysis(frequencies, reduced_masses, force_constants, &
                                               cart_disp, sys_geom%element_numbers, &
                                               force_constants_mdyne=fc_mdyne, &
                                               ir_intensities=ir_intensities, &
                                               coordinates=sys_geom%coordinates, &
                                               electronic_energy=total_energy, &
                                               spin_multiplicity=sys_geom%multiplicity)

               ! Build temporary mbe_result for JSON output
               gmbe_result%total_energy = total_energy
               gmbe_result%has_energy = .true.
               gmbe_result%has_hessian = .true.
               if (allocated(total_gradient)) then
                  gmbe_result%has_gradient = .true.
                  allocate (gmbe_result%gradient, source=total_gradient)
               end if
               allocate (gmbe_result%hessian, source=total_hessian)

               ! Populate json_data for vibrational output if present
               if (present(json_data)) then
                  json_data%output_mode = OUTPUT_MODE_GMBE_PIE
                  json_data%total_energy = total_energy
                  json_data%has_energy = .true.
                  json_data%has_vibrational = .true.

                  allocate (json_data%frequencies(n_modes))
                  allocate (json_data%reduced_masses(n_modes))
                  allocate (json_data%force_constants(n_modes))
                  json_data%frequencies = frequencies
                  json_data%reduced_masses = reduced_masses
                  json_data%force_constants = fc_mdyne
                  json_data%thermo = thermo_result

                  if (allocated(ir_intensities)) then
                     allocate (json_data%ir_intensities(n_modes))
                     json_data%ir_intensities = ir_intensities
                     json_data%has_ir_intensities = .true.
                  end if

                  if (allocated(total_gradient)) then
                     allocate (json_data%gradient, source=total_gradient)
                     json_data%has_gradient = .true.
                  end if

                  allocate (json_data%hessian, source=total_hessian)
                  json_data%has_hessian = .true.
               end if

               if (allocated(ir_intensities)) deallocate (ir_intensities)
               call gmbe_result%destroy()
               deallocate (frequencies, reduced_masses, force_constants, cart_disp, fc_mdyne)
            end if
         end block
      end if

      call logger%info(" ")

      ! Populate json_data for non-Hessian case if present
      if (present(json_data) .and. calc_type /= CALC_TYPE_HESSIAN) then
         json_data%output_mode = OUTPUT_MODE_GMBE_PIE
         json_data%total_energy = total_energy
         json_data%has_energy = .true.
         json_data%n_pie_terms = n_pie_terms

         ! Copy PIE data
         allocate (json_data%pie_atom_sets, source=pie_atom_sets(:, 1:n_pie_terms))
         allocate (json_data%pie_coefficients(n_pie_terms))
         json_data%pie_coefficients = pie_coefficients(1:n_pie_terms)
         allocate (json_data%pie_energies(n_pie_terms))
         json_data%pie_energies = pie_energies

         if (allocated(total_gradient)) then
            allocate (json_data%gradient, source=total_gradient)
            json_data%has_gradient = .true.
         end if
         if (allocated(total_hessian)) then
            allocate (json_data%hessian, source=total_hessian)
            json_data%has_hessian = .true.
         end if
      end if

      call publish_pie_shieldings(pie_atom_sets, pie_coefficients, n_pie_terms, sys_geom, &
                                  results, method_config%properties%nmr_shielding, json_data)

      deallocate (pie_energies, results)
      if (allocated(total_gradient)) deallocate (total_gradient)
      if (allocated(term_gradient)) deallocate (term_gradient)
      if (allocated(total_hessian)) deallocate (total_hessian)
      if (allocated(term_hessian)) deallocate (term_hessian)
      if (allocated(total_dipole_derivs)) deallocate (total_dipole_derivs)
      if (allocated(term_dipole_derivs)) deallocate (term_dipole_derivs)

   end subroutine serial_gmbe_pie_processor

   subroutine assemble_pie_shieldings(pie_atom_sets, pie_coefficients, n_pie_terms, sys_geom, &
                                      results, shielding, error)
      !! Shielding tensors of the system's atoms from those of the PIE terms
      !!
      !! An atom's tensor is the sum, over the terms that contain it, of its
      !! tensor in the term times the term's coefficient. Those coefficients
      !! add to one for every atom, which is what inclusion-exclusion counts,
      !! so where the terms agree the sum is their common value. A cap
      !! hydrogen's tensor belongs to no atom of the system and is dropped.
      !! An intersection carries its caps where the two fragments it joins
      !! carry theirs, so what a cap does to a nearby atom enters once with
      !! each sign.
      !!
      !! `shielding` comes back unallocated, with no error, when some term
      !! with a coefficient carries no tensors: nothing asked for them.
      integer, intent(in) :: pie_atom_sets(:, :)
         !! (max_atoms, n_pie_terms), 0-based system atoms, a negative entry
         !! ending each column
      integer, intent(in) :: pie_coefficients(:)
      integer(int64), intent(in) :: n_pie_terms
      type(system_geometry_t), intent(in) :: sys_geom
      type(calculation_result_t), intent(in) :: results(:)  !! One per term, in term order
      real(dp), allocatable, intent(out) :: shielding(:, :, :)  !! (3, 3, total_atoms), ppm
      type(error_t), intent(out) :: error

      type(physical_fragment_t) :: phys_frag
      integer(int64) :: term_idx
      integer :: n_atoms, max_atoms

      max_atoms = size(pie_atom_sets, 1)
      do term_idx = 1_int64, n_pie_terms
         if (pie_coefficients(term_idx) == 0) cycle
         if (pie_atom_sets(1, term_idx) < 0) cycle
         if (.not. allocated(results(term_idx)%nmr_shielding)) return
      end do

      allocate (shielding(3, 3, sys_geom%total_atoms))
      shielding = 0.0_dp
      do term_idx = 1_int64, n_pie_terms
         if (pie_coefficients(term_idx) == 0) cycle
         ! The bound and the sentinel are tested in separate statements:
         ! Fortran does not promise to short-circuit `.and.`.
         n_atoms = 0
         do while (n_atoms < max_atoms)
            if (pie_atom_sets(n_atoms + 1, term_idx) < 0) exit
            n_atoms = n_atoms + 1
         end do
         if (n_atoms == 0) cycle

         call build_fragment_from_atom_list(sys_geom, pie_atom_sets(1:n_atoms, term_idx), n_atoms, &
                                            phys_frag, error, sys_geom%bonds)
         if (error%has_error()) then
            deallocate (shielding)
            return
         end if
         if (size(results(term_idx)%nmr_shielding, 3) /= phys_frag%n_atoms) then
            call error%set(ERROR_VALIDATION, "PIE term "//to_char(term_idx)//" returned "// &
                           to_char(size(results(term_idx)%nmr_shielding, 3))// &
                           " shielding tensors for a fragment of "// &
                           to_char(phys_frag%n_atoms)//" atoms")
            call phys_frag%destroy()
            deallocate (shielding)
            return
         end if
         call accumulate_fragment_shielding(phys_frag, results(term_idx)%nmr_shielding, shielding, &
                                            scale=real(pie_coefficients(term_idx), dp))
         call phys_frag%destroy()
      end do
   end subroutine assemble_pie_shieldings

   subroutine publish_pie_shieldings(pie_atom_sets, pie_coefficients, n_pie_terms, sys_geom, &
                                     results, requested, json_data)
      !! Assemble the shieldings and hand them to the output, when both exist
      !!
      !! A failure to assemble is a warning and leaves the energy standing,
      !! as a failed property does everywhere else.
      integer, intent(in) :: pie_atom_sets(:, :)
      integer, intent(in) :: pie_coefficients(:)
      integer(int64), intent(in) :: n_pie_terms
      type(system_geometry_t), intent(in) :: sys_geom
      type(calculation_result_t), intent(in) :: results(:)
      logical, intent(in) :: requested
         !! Whether the deck asked for shieldings. A request that produced
         !! none is said aloud; no request and none is the ordinary run.
      type(json_output_data_t), intent(inout), optional :: json_data

      real(dp), allocatable :: shielding(:, :, :)
      type(error_t) :: error

      call assemble_pie_shieldings(pie_atom_sets, pie_coefficients, n_pie_terms, sys_geom, &
                                   results, shielding, error)
      if (error%has_error()) then
         call logger%warning("GMBE shieldings were not assembled: "//error%get_message())
         return
      end if
      if (.not. allocated(shielding)) then
         if (requested) then
            call logger%warning("GMBE shieldings were not assembled: at least one "// &
                                "term returned none. The energy stands; look for "// &
                                "that term's own warning.")
         end if
         return
      end if
      call logger%info("GMBE shieldings assembled for "//to_char(sys_geom%total_atoms)//" atoms")
      if (present(json_data)) then
         json_data%nmr_shielding = shielding
         json_data%atomic_numbers = sys_geom%element_numbers
      end if
   end subroutine publish_pie_shieldings

   subroutine build_gmbe_task_table(pie_atom_sets, n_pie_terms, sys_geom, expand, method_config, &
                                    task_atom_sets, task_offset, term_natoms, total_tasks, world_comm)
      !! Expand the PIE term list into the flat list of independent evaluations
      !!
      !! One task per term for an energy or gradient run, and for the Hessian of
      !! a term expected to have an analytic one; for any other Hessian, one per
      !! displacement, `6*n_atoms + 1` of them per term. GMBE typically has a
      !! handful of big overlapping fragments, so one task per term would cap
      !! strong scaling at a very small number.
      !!
      !! Atom sets are column-major (max_atoms, n_terms), so the displacement code
      !! rides in one extra row appended to each column. Atom indices are >= 0 and
      !! the list is terminated by a negative, so the payload builder bounds its
      !! scan at max_atoms and reads the code from the row past it.
      use mqc_error, only: error_t
      integer, intent(in) :: pie_atom_sets(:, :)
      integer(int64), intent(in) :: n_pie_terms
      type(system_geometry_t), intent(in) :: sys_geom
      logical, intent(in) :: expand
      type(method_config_t), intent(in) :: method_config
      integer, allocatable, intent(out) :: task_atom_sets(:, :)   !! (max_atoms+1, total_tasks)
      integer(int64), allocatable, intent(out) :: task_offset(:)  !! first task index of each term
      integer, allocatable, intent(out) :: term_natoms(:)
         !! capped atom count of each expanded term, `TASK_WHOLE` for one kept whole
      integer(int64), intent(out) :: total_tasks
      type(comm_t), intent(in) :: world_comm

      type(physical_fragment_t) :: frag
      type(error_t) :: error
      class(qc_method_t), allocatable :: calculator
      integer, allocatable :: atom_list(:)
      integer(int64) :: t, base
      integer :: max_atoms, n_atoms, k, n_disp

      max_atoms = size(pie_atom_sets, 1)
      allocate (term_natoms(n_pie_terms))
      allocate (task_offset(n_pie_terms))
      term_natoms = 0
      if (expand) allocate (calculator, source=create_method(method_config))

      total_tasks = 0_int64
      do t = 1_int64, n_pie_terms
         task_offset(t) = total_tasks + 1_int64
         if (expand) then
            n_atoms = 0
            do while (n_atoms < max_atoms .and. pie_atom_sets(n_atoms + 1, t) >= 0)
               n_atoms = n_atoms + 1
            end do
            if (n_atoms > 0) then
               allocate (atom_list(n_atoms))
               atom_list = pie_atom_sets(1:n_atoms, t)
               call build_fragment_from_atom_list(sys_geom, atom_list, n_atoms, frag, error, sys_geom%bonds)
               if (error%has_error()) then
                  call logger%error("build_gmbe_task_table: "//error%get_full_trace())
                  call abort_run(world_comm, 1)
               end if
               term_natoms(t) = frag%n_atoms
               if (calculator%expects_analytic_hessian(frag)) term_natoms(t) = TASK_WHOLE
               call frag%destroy()
               deallocate (atom_list)
            end if
         end if
         total_tasks = total_tasks + 1_int64
         if (term_natoms(t) /= TASK_WHOLE) then
            total_tasks = total_tasks + 2_int64*3_int64*int(term_natoms(t), int64)
         end if
      end do

      allocate (task_atom_sets(max_atoms + 1, total_tasks))
      task_atom_sets = -1

      do t = 1_int64, n_pie_terms
         base = task_offset(t)

         task_atom_sets(1:max_atoms, base) = pie_atom_sets(:, t)
         if (.not. expand .or. term_natoms(t) == TASK_WHOLE) then
            task_atom_sets(max_atoms + 1, base) = DISP_WHOLE_FRAGMENT
            cycle
         end if
         task_atom_sets(max_atoms + 1, base) = 0

         n_disp = 3*term_natoms(t)
         do k = 1, n_disp
            task_atom_sets(1:max_atoms, base + 2*k - 1) = pie_atom_sets(:, t)
            task_atom_sets(max_atoms + 1, base + 2*k - 1) = k

            task_atom_sets(1:max_atoms, base + 2*k) = pie_atom_sets(:, t)
            task_atom_sets(max_atoms + 1, base + 2*k) = -k
         end do
      end do

   end subroutine build_gmbe_task_table

   subroutine assemble_one_pie_term_hessian(t, pie_atom_sets, sys_geom, task_results, &
                                            task_offset, term_natoms, step, term_result, world_comm)
      !! Fold one PIE term's displacement results into its Hessian, then release them
      use mqc_error, only: error_t
      use mqc_finite_differences, only: finite_diff_hessian_from_gradients, &
                                        finite_diff_dipole_derivatives
      integer(int64), intent(in) :: t
      integer, intent(in) :: pie_atom_sets(:, :)
      type(system_geometry_t), intent(in) :: sys_geom
      type(calculation_result_t), intent(inout) :: task_results(:)
      integer(int64), intent(in) :: task_offset(:)
      integer, intent(in) :: term_natoms(:)
      real(dp), intent(in) :: step  !! Step the displaced geometries were built at (Bohr)
      type(calculation_result_t), intent(inout) :: term_result
      type(comm_t), intent(in) :: world_comm

      type(physical_fragment_t) :: frag
      type(error_t) :: error
      integer, allocatable :: atom_list(:)
      real(dp), allocatable :: fwd_grad(:, :, :), bwd_grad(:, :, :)
      real(dp), allocatable :: fwd_dip(:, :), bwd_dip(:, :)
      integer(int64) :: base
      integer :: max_atoms, n_atoms_list, k, n_disp, n_atoms
      logical :: have_dipoles

      max_atoms = size(pie_atom_sets, 1)

      n_atoms = term_natoms(t)
      base = task_offset(t)

      if (n_atoms == TASK_WHOLE) then
         ! One rank did it all; there is nothing to difference.
         term_result = task_results(base)
         call task_results(base)%destroy()
         return
      end if

      n_disp = 3*n_atoms

      n_atoms_list = 0
      do while (n_atoms_list < max_atoms .and. pie_atom_sets(n_atoms_list + 1, t) >= 0)
         n_atoms_list = n_atoms_list + 1
      end do
      allocate (atom_list(n_atoms_list))
      atom_list = pie_atom_sets(1:n_atoms_list, t)
      call build_fragment_from_atom_list(sys_geom, atom_list, n_atoms_list, frag, error, sys_geom%bonds)
      if (error%has_error()) then
         call logger%error("assemble_pie_term_hessians: "//error%get_full_trace())
         call abort_run(world_comm, 1)
      end if
      deallocate (atom_list)

      allocate (fwd_grad(n_disp, 3, n_atoms), bwd_grad(n_disp, 3, n_atoms))
      allocate (fwd_dip(n_disp, 3), bwd_dip(n_disp, 3))
      fwd_dip = 0.0_dp
      bwd_dip = 0.0_dp
      have_dipoles = .true.

      do k = 1, n_disp
         if (.not. task_results(base + 2*k - 1)%has_gradient .or. &
             .not. task_results(base + 2*k)%has_gradient) then
            call logger%error("Missing gradient for displacement "//to_char(k)// &
                              " of PIE term "//to_char(t))
            call abort_run(world_comm, 1)
         end if
         fwd_grad(k, :, :) = task_results(base + 2*k - 1)%gradient
         bwd_grad(k, :, :) = task_results(base + 2*k)%gradient

         if (task_results(base + 2*k - 1)%has_dipole .and. task_results(base + 2*k)%has_dipole) then
            fwd_dip(k, :) = task_results(base + 2*k - 1)%dipole
            bwd_dip(k, :) = task_results(base + 2*k)%dipole
         else
            have_dipoles = .false.
         end if
      end do

      call finite_diff_hessian_from_gradients(frag, fwd_grad, bwd_grad, step, &
                                              term_result%hessian)
      term_result%has_hessian = .true.

      term_result%energy = task_results(base)%energy
      term_result%has_energy = task_results(base)%has_energy
      term_result%distance = task_results(base)%distance
      if (task_results(base)%has_gradient) then
         term_result%gradient = task_results(base)%gradient
         term_result%has_gradient = .true.
      end if
      if (task_results(base)%has_dipole) then
         term_result%dipole = task_results(base)%dipole
         term_result%has_dipole = .true.
      end if

      if (have_dipoles) then
         call finite_diff_dipole_derivatives(n_atoms, fwd_dip, bwd_dip, step, &
                                             term_result%dipole_derivatives)
         term_result%has_dipole_derivatives = .true.
      end if

      deallocate (fwd_grad, bwd_grad, fwd_dip, bwd_dip)
      call frag%destroy()

      do k = 0, 2*n_disp
         call task_results(base + k)%destroy()
      end do

   end subroutine assemble_one_pie_term_hessian

   subroutine fold_completed_pie_terms(pie_atom_sets, n_pie_terms, sys_geom, task_results, &
                                       task_offset, term_natoms, step, term_results, &
                                       next_term, scan_pos, world_comm)
      !! Fold every PIE term whose displacement results have all landed
      !!
      !! A monotone scan from the oldest unfolded term, so bookkeeping is O(1)
      !! amortised per task. Terms with no atoms carry no Hessian and are
      !! stepped over rather than waited on.
      integer, intent(in) :: pie_atom_sets(:, :)
      integer(int64), intent(in) :: n_pie_terms
      type(system_geometry_t), intent(in) :: sys_geom
      type(calculation_result_t), intent(inout) :: task_results(:)
      integer(int64), intent(in) :: task_offset(:)
      integer, intent(in) :: term_natoms(:)
      real(dp), intent(in) :: step  !! Step the displaced geometries were built at (Bohr)
      type(calculation_result_t), intent(inout) :: term_results(:)
      integer(int64), intent(inout) :: next_term  !! Oldest term not yet folded
      integer(int64), intent(inout) :: scan_pos   !! Next task of next_term to verify
      type(comm_t), intent(in) :: world_comm

      integer(int64) :: last_task

      do while (next_term <= n_pie_terms)
         if (term_natoms(next_term) /= 0) then
            if (term_natoms(next_term) == TASK_WHOLE) then
               if (.not. task_results(task_offset(next_term))%has_hessian) return
            else
               last_task = task_offset(next_term) + 2_int64*3_int64*int(term_natoms(next_term), int64)

               do while (scan_pos <= last_task)
                  if (.not. task_results(scan_pos)%has_gradient) return
                  scan_pos = scan_pos + 1_int64
               end do
            end if

            call assemble_one_pie_term_hessian(next_term, pie_atom_sets, sys_geom, task_results, &
                                               task_offset, term_natoms, step, term_results(next_term), &
                                               world_comm)
         end if

         next_term = next_term + 1_int64
         if (next_term <= n_pie_terms) scan_pos = task_offset(next_term)
      end do

   end subroutine fold_completed_pie_terms

   subroutine gmbe_pie_coordinator(resources, pie_atom_sets, pie_coefficients, n_pie_terms, &
                                   node_leader_ranks, num_nodes, group_leader_ranks, group_ids, global_groups, &
                                   sys_geom, method_config, calc_type, json_data)
      !! Distribute the PIE terms across the ranks and accumulate the results
      !!
      !! Bonds come from `sys_geom%bonds`; `json_data`, when present, is filled
      !! for the caller to write.
      use mqc_calc_types, only: CALC_TYPE_GRADIENT, CALC_TYPE_HESSIAN
      use mqc_physical_fragment, only: redistribute_cap_gradients, redistribute_cap_hessian, &
                                       redistribute_cap_dipole_derivatives
      use mqc_resources, only: resources_t

      type(resources_t), intent(in) :: resources
      integer, intent(in) :: pie_atom_sets(:, :)  !! Unique atom sets (max_atoms, n_pie_terms)
      integer, intent(in) :: pie_coefficients(:)  !! PIE coefficient for each term
      integer(int64), intent(in) :: n_pie_terms
      integer, intent(in) ::  num_nodes
      integer, intent(in) :: node_leader_ranks(:)
      integer, intent(in) :: group_leader_ranks(:)
      integer, intent(in) :: group_ids(:)
      integer, intent(in) :: global_groups
      type(system_geometry_t), intent(in) :: sys_geom
      type(method_config_t), intent(in) :: method_config  !! Method configuration
      integer(int32), intent(in) :: calc_type
      type(json_output_data_t), intent(out), optional :: json_data  !! JSON output data

      type(timer_type) :: coord_timer
      type :: group_shard_t
         integer(int64), allocatable :: term_ids(:)
         integer, allocatable :: atom_sets(:, :)
      end type group_shard_t

      integer(int64) :: results_received, term_idx
      integer :: group_done_count
      integer :: group0_node_count
      integer :: group0_finished_nodes
      integer :: local_finished_workers
      integer :: group_id
      integer :: i
      integer :: local_node_done

      ! Storage for results, indexed by flat task index
      type(calculation_result_t), allocatable :: results(:)
      type(calculation_result_t), allocatable :: term_results(:)

      ! Flat task list: one schedulable evaluation per entry
      integer, allocatable :: task_atom_sets(:, :)
      integer(int64), allocatable :: task_offset(:)
      integer, allocatable :: term_natoms(:)
      integer(int64) :: total_tasks
      integer(int64) :: next_term, scan_pos
      logical :: expand_displacements
      real(dp) :: hessian_step  !! Read once; the folds divide by the step the workers displaced by
      integer(int64) :: worker_term_map(resources%mpi_comms%node_comm%size())
      type(queue_t) :: group0_queue
      integer(int64), allocatable :: group0_term_ids(:)
      integer, allocatable :: group0_atom_sets(:, :)

      integer(int64) :: chunk_id, chunk_size
      integer(int64), allocatable :: group_counts(:)
      integer(int64), allocatable :: group_fill(:)
      integer, allocatable :: group_leader_by_group(:)
      integer, allocatable :: group_node_counts(:)
      integer :: max_atoms
      type(group_shard_t), allocatable :: group_shards(:)
      real(dp) :: total_energy
      real(dp), allocatable :: total_gradient(:, :)
      real(dp), allocatable :: total_hessian(:, :)
      real(dp), allocatable :: total_dipole_derivs(:, :)  !! Total dipole derivatives (3, 3*total_atoms)
      real(dp), allocatable :: ir_intensities(:)          !! IR intensities in km/mol
      integer :: hess_dim

      if (int(size(pie_atom_sets, 2), int64) < n_pie_terms .or. &
          int(size(pie_coefficients), int64) < n_pie_terms) then
         call logger%error("PIE term arrays are smaller than n_pie_terms")
         call abort_run(resources%mpi_comms%world_comm, 1)
      end if

      group_done_count = 0
      group0_finished_nodes = 0
      local_finished_workers = 0
      local_node_done = 0
      results_received = 0_int64
      worker_term_map = 0

      ! A Hessian fans each PIE term that has no analytic one out into its 6N+1
      ! independent gradient evaluations; energy and gradient runs stay one
      ! task per term.
      ! `hessian.method = "numerical"` is the exception: its 1 + 18 N**2 energy
      ! evaluations are not gradient tasks, so each term stays whole and is
      ! differenced by the one rank that takes it (`calc_hessian`).
      expand_displacements = (calc_type == CALC_TYPE_HESSIAN .and. &
                              method_config%hessian_method /= HESSIAN_METHOD_NUMERICAL)
      hessian_step = method_config%hessian_displacement
      call build_gmbe_task_table(pie_atom_sets, n_pie_terms, sys_geom, expand_displacements, &
                                 method_config, task_atom_sets, task_offset, term_natoms, total_tasks, &
                                 resources%mpi_comms%world_comm)

      allocate (results(total_tasks))

      ! PIE term Hessians are folded in as their displacements land, so the targets
      ! have to exist before the coordinator loop starts.
      next_term = 1_int64
      scan_pos = 1_int64
      if (expand_displacements) allocate (term_results(n_pie_terms))

      if (expand_displacements) then
         call logger%info("Hessian tasks in the PIE term queue:")
         call logger%info("  PIE terms:            "//to_char(n_pie_terms))
         call logger%info("  Kept whole, analytic: "//to_char(count(term_natoms == TASK_WHOLE)))
         call logger%info("  Schedulable tasks:    "//to_char(total_tasks))
         call logger%info("  Max useful ranks:     "//to_char(total_tasks)//" (was "// &
                          to_char(n_pie_terms)//")")
         call logger%info("  Finite difference step size: "//to_char(hessian_step)//" Bohr")
      end if

      call logger%verbose("GMBE PIE coordinator starting with "//to_char(total_tasks)// &
                          " tasks for "//to_char(num_nodes)//" nodes and "// &
                          to_char(global_groups)//" groups")

      ! Build group leader map and node counts
      allocate (group_leader_by_group(global_groups))
      group_leader_by_group = -1
      allocate (group_node_counts(global_groups))
      group_node_counts = 0
      do i = 1, size(node_leader_ranks)
         group_id = group_ids(i)
         group_node_counts(group_id) = group_node_counts(group_id) + 1
         if (group_leader_by_group(group_id) == -1) then
            group_leader_by_group(group_id) = group_leader_ranks(i)
         end if
      end do
      group0_node_count = group_node_counts(1)

      ! Partition PIE terms into group shards (chunked round-robin)
      ! Atom sets are stored as (max_atoms, n_terms) and sharded by columns.
      allocate (group_counts(global_groups))
      group_counts = 0_int64
      if (total_tasks > 0_int64) then
         chunk_size = max(1_int64, total_tasks/int(global_groups, int64))
         do term_idx = 1_int64, total_tasks
            chunk_id = (term_idx - 1_int64)/chunk_size + 1_int64
            group_id = int(mod(chunk_id - 1_int64, int(global_groups, int64)) + 1_int64)
            group_counts(group_id) = group_counts(group_id) + 1_int64
         end do
      end if

      max_atoms = size(task_atom_sets, 1)
      allocate (group_shards(global_groups))
      allocate (group_fill(global_groups))
      group_fill = 0_int64
      do i = 1, global_groups
         if (group_counts(i) > 0_int64) then
            allocate (group_shards(i)%term_ids(group_counts(i)))
            allocate (group_shards(i)%atom_sets(max_atoms, group_counts(i)))
         end if
      end do

      if (total_tasks > 0_int64) then
         do term_idx = 1_int64, total_tasks
            chunk_id = (term_idx - 1_int64)/chunk_size + 1_int64
            group_id = int(mod(chunk_id - 1_int64, int(global_groups, int64)) + 1_int64)
            group_fill(group_id) = group_fill(group_id) + 1_int64
            group_shards(group_id)%term_ids(group_fill(group_id)) = term_idx
            group_shards(group_id)%atom_sets(:, group_fill(group_id)) = task_atom_sets(:, term_idx)
         end do
      end if

      ! Dispatch shards to group globals
      do i = 1, global_groups
         if (group_leader_by_group(i) == 0) then
            if (allocated(group_shards(i)%term_ids)) then
               call move_alloc(group_shards(i)%term_ids, group0_term_ids)
               call move_alloc(group_shards(i)%atom_sets, group0_atom_sets)
            else
               allocate (group0_term_ids(0))
               allocate (group0_atom_sets(max_atoms, 0))
            end if
         else if (group_leader_by_group(i) > 0) then
            call send_group_assignment_matrix(resources%mpi_comms%world_comm, group_leader_by_group(i), &
                                              group_shards(i)%term_ids, group_shards(i)%atom_sets)
         end if
         if (allocated(group_shards(i)%term_ids)) deallocate (group_shards(i)%term_ids)
         if (allocated(group_shards(i)%atom_sets)) deallocate (group_shards(i)%atom_sets)
      end do
      deallocate (group_shards)
      deallocate (group_counts)
      deallocate (group_fill)

      ! Initialize local group queue (group 0)
      if (.not. allocated(group0_term_ids)) then
         allocate (group0_term_ids(0))
         allocate (group0_atom_sets(max_atoms, 0))
      end if
      block
         integer(int64), allocatable :: temp_ids(:)
         integer(int64) :: idx

         if (size(group0_term_ids) > 0) then
            ! Queue stores local indices (1..N) into group0_term_ids/group0_atom_sets.
            allocate (temp_ids(size(group0_term_ids)))
            do idx = 1_int64, size(group0_term_ids, kind=int64)
               temp_ids(idx) = idx
            end do
            call queue_init_from_list(group0_queue, temp_ids)
            deallocate (temp_ids)
         else
            group0_queue%count = 0_int64
            group0_queue%head = 1_int64
         end if
      end block

      call coord_timer%start()
      do while (group_done_count < global_groups .or. results_received < total_tasks)

         ! PRIORITY 1: Receive batched results from group globals
         call handle_group_results(resources%mpi_comms%world_comm, results, results_received, &
                                   total_tasks, coord_timer, group_done_count, "task")

         ! PRIORITY 2: Check for incoming results from local workers
         call handle_local_worker_results(resources, worker_term_map, results, results_received, coord_timer, total_tasks)

         ! PRIORITY 3: Check for incoming results from node coordinators (group 0 only)
         call handle_node_results(resources, results, results_received, coord_timer, total_tasks)

         ! Fold any PIE term whose displacements have all landed, releasing its
         ! task gradients while the rest of the queue is still running.
         if (expand_displacements) then
            call fold_completed_pie_terms(pie_atom_sets, n_pie_terms, sys_geom, results, &
                                          task_offset, term_natoms, hessian_step, term_results, next_term, scan_pos, &
                                          resources%mpi_comms%world_comm)
         end if

         ! PRIORITY 4: Remote node coordinator requests for group 0
        call handle_group_node_requests(resources, group0_queue, group0_term_ids, group0_atom_sets, group0_finished_nodes)

         ! PRIORITY 5: Local workers (shared memory) - send new work for group 0
         if (resources%mpi_comms%node_comm%size() > 1 .and. &
             local_finished_workers < resources%mpi_comms%node_comm%size() - 1) then
            call handle_local_worker_requests_group(resources, group0_queue, group0_term_ids, group0_atom_sets, &
                                                    worker_term_map, local_finished_workers)
         end if

         if (local_node_done == 0) then
            if (queue_is_empty(group0_queue) .and. &
                (resources%mpi_comms%node_comm%size() == 1 .or. &
                 local_finished_workers >= resources%mpi_comms%node_comm%size() - 1)) then
               local_node_done = 1
               group0_finished_nodes = group0_finished_nodes + 1
            end if
         end if

         if (group_done_count < 1) then
            if (group0_finished_nodes >= group0_node_count) then
               group_done_count = group_done_count + 1
            end if
         end if
      end do

      call logger%verbose("GMBE PIE coordinator finished all tasks")
      call coord_timer%stop()
      call logger%info("Time to evaluate all tasks "//to_char(coord_timer%get_elapsed_time())//" s")

      ! Fold the flat displacement results back into one Hessian per PIE term
      ! Most terms were folded as their displacements landed; this only mops up
      ! whatever a straggler at the head of the scan held back.
      if (expand_displacements) then
         call coord_timer%start()
         if (next_term <= n_pie_terms) then
            call logger%info("Assembling remaining PIE term Hessians ("// &
                             to_char(n_pie_terms - next_term + 1_int64)//" of "// &
                             to_char(n_pie_terms)//" deferred)...")
            call fold_completed_pie_terms(pie_atom_sets, n_pie_terms, sys_geom, results, &
                                          task_offset, term_natoms, hessian_step, term_results, next_term, scan_pos, &
                                          resources%mpi_comms%world_comm)
         end if
         if (next_term <= n_pie_terms) then
            call logger%error("PIE term "//to_char(next_term)//" never received all its displacements")
            call abort_run(resources%mpi_comms%world_comm, 1)
         end if
         call move_alloc(term_results, results)
         call coord_timer%stop()
         call logger%info("PIE term Hessians finalised in "//to_char(coord_timer%get_elapsed_time())//" s")
      end if

      ! Accumulate results with PIE coefficients
      call logger%info(" ")
      call logger%info("Computing GMBE PIE energy...")
      call coord_timer%start()

      total_energy = 0.0_dp
      do term_idx = 1_int64, n_pie_terms
         total_energy = total_energy + real(pie_coefficients(term_idx), dp)*results(term_idx)%energy%total()
      end do

      ! Handle gradients if computed
      if (calc_type == CALC_TYPE_GRADIENT) then
         allocate (total_gradient(3, sys_geom%total_atoms))
         total_gradient = 0.0_dp

         do term_idx = 1_int64, n_pie_terms
            if (results(term_idx)%has_gradient) then
               ! Map fragment gradient to system coordinates
               block
                  use mqc_error, only: error_t
                  real(dp), allocatable :: term_gradient(:, :)
                  type(physical_fragment_t) :: phys_frag
                  type(error_t) :: error
                  integer :: n_atoms, max_atoms
                  integer, allocatable :: atom_list(:)

                  allocate (term_gradient(3, sys_geom%total_atoms))
                  term_gradient = 0.0_dp

                  ! Extract atom list for this term
                  max_atoms = size(pie_atom_sets, 1)
                  n_atoms = 0
                  do while (n_atoms < max_atoms .and. pie_atom_sets(n_atoms + 1, term_idx) >= 0)
                     n_atoms = n_atoms + 1
                  end do

                  if (n_atoms > 0) then
                     allocate (atom_list(n_atoms))
                     atom_list = pie_atom_sets(1:n_atoms, term_idx)

                     ! Build fragment to get proper mapping
                     call build_fragment_from_atom_list(sys_geom, atom_list, n_atoms, phys_frag, error, sys_geom%bonds)
                     call redistribute_cap_gradients(phys_frag, results(term_idx)%gradient, term_gradient)
                     call phys_frag%destroy()
                     deallocate (atom_list)
                  end if

                  ! Accumulate with PIE coefficient
                  total_gradient = total_gradient + real(pie_coefficients(term_idx), dp)*term_gradient
                  deallocate (term_gradient)
               end block
            end if
         end do

         ! Print gradient information
         call logger%info("GMBE PIE gradient computation completed")
         call logger%info("  Total gradient norm: "//to_char(sqrt(sum(total_gradient**2))))

         ! Print detailed gradient if info level and small system
         block
            use pic_logger, only: info_level
            integer :: iatom, current_log_level
            call logger%configuration(level=current_log_level)
            if (sys_geom%total_atoms < 100) then
               call logger%large_info(" ")
               call logger%large_info("Total GMBE PIE Gradient (Hartree/Bohr):")
               do iatom = 1, sys_geom%total_atoms
                  block
                     character(len=256) :: grad_line
                     write (grad_line, "(a,i5,a,3f20.12)") "  Atom ", iatom, ": ", &
                        total_gradient(1, iatom), total_gradient(2, iatom), total_gradient(3, iatom)
                     call logger%large_info(trim(grad_line))
                  end block
               end do
               call logger%large_info(" ")
            end if
         end block
      end if

      ! Handle Hessians if computed
      if (calc_type == CALC_TYPE_HESSIAN) then
         hess_dim = 3*sys_geom%total_atoms
         allocate (total_hessian(hess_dim, hess_dim))
         total_hessian = 0.0_dp

         ! Also allocate gradient for Hessian calculations
         if (.not. allocated(total_gradient)) then
            allocate (total_gradient(3, sys_geom%total_atoms))
            total_gradient = 0.0_dp
         end if

         ! Allocate dipole derivative arrays for IR intensities
         allocate (total_dipole_derivs(3, hess_dim))
         total_dipole_derivs = 0.0_dp

         do term_idx = 1_int64, n_pie_terms
            if (results(term_idx)%has_hessian .or. results(term_idx)%has_gradient) then
               block
                  use mqc_error, only: error_t
                  real(dp), allocatable :: term_gradient(:, :), term_hessian(:, :), term_dipole_derivs(:, :)
                  type(physical_fragment_t) :: phys_frag
                  type(error_t) :: error
                  integer :: n_atoms, max_atoms
                  integer, allocatable :: atom_list(:)

                  ! Extract atom list for this term
                  max_atoms = size(pie_atom_sets, 1)
                  n_atoms = 0
                  do while (n_atoms < max_atoms .and. pie_atom_sets(n_atoms + 1, term_idx) >= 0)
                     n_atoms = n_atoms + 1
                  end do

                  if (n_atoms > 0) then
                     allocate (atom_list(n_atoms))
                     atom_list = pie_atom_sets(1:n_atoms, term_idx)

                     ! Build fragment to get proper mapping
                     call build_fragment_from_atom_list(sys_geom, atom_list, n_atoms, phys_frag, error, sys_geom%bonds)

                     ! Redistribute gradient if present
                     if (results(term_idx)%has_gradient) then
                        allocate (term_gradient(3, sys_geom%total_atoms))
                        term_gradient = 0.0_dp
                        call redistribute_cap_gradients(phys_frag, results(term_idx)%gradient, term_gradient)
                        total_gradient = total_gradient + real(pie_coefficients(term_idx), dp)*term_gradient
                        deallocate (term_gradient)
                     end if

                     ! Redistribute Hessian if present
                     if (results(term_idx)%has_hessian) then
                        allocate (term_hessian(hess_dim, hess_dim))
                        term_hessian = 0.0_dp
                        call redistribute_cap_hessian(phys_frag, results(term_idx)%hessian, term_hessian)
                        total_hessian = total_hessian + real(pie_coefficients(term_idx), dp)*term_hessian
                        deallocate (term_hessian)

                        ! Accumulate dipole derivatives if present (for IR intensities)
                        if (results(term_idx)%has_dipole_derivatives) then
                           allocate (term_dipole_derivs(3, hess_dim))
                           term_dipole_derivs = 0.0_dp
                           call redistribute_cap_dipole_derivatives(phys_frag, &
                                                                    results(term_idx)%dipole_derivatives, &
                                                                    term_dipole_derivs)
                           total_dipole_derivs = total_dipole_derivs + &
                                                 real(pie_coefficients(term_idx), dp)*term_dipole_derivs
                           deallocate (term_dipole_derivs)
                        end if
                     end if

                     call phys_frag%destroy()
                     deallocate (atom_list)
                  end if
               end block
            end if
         end do

         ! Print gradient information
         call logger%info("GMBE PIE gradient computation completed")
         call logger%info("  Total gradient norm: "//to_char(sqrt(sum(total_gradient**2))))

         ! Print Hessian information
         call logger%info("GMBE PIE Hessian computation completed")
         call logger%info("  Total Hessian Frobenius norm: "//to_char(sqrt(sum(total_hessian**2))))

         ! Compute and print full vibrational analysis with thermochemistry
         block
            real(dp), allocatable :: frequencies(:), reduced_masses(:), force_constants(:)
            real(dp), allocatable :: cart_disp(:, :), fc_mdyne(:)
            type(thermochemistry_result_t) :: thermo_result
            type(mbe_result_t) :: gmbe_result
            integer :: n_at, n_modes

            call logger%info("  Computing vibrational analysis (projecting trans/rot modes)...")
            call compute_vibrational_analysis(total_hessian, sys_geom%element_numbers, frequencies, &
                                              reduced_masses, force_constants, cart_disp, &
                                              coordinates=sys_geom%coordinates, &
                                              project_trans_rot=.true., &
                                              force_constants_mdyne=fc_mdyne, &
                                              dipole_derivatives=total_dipole_derivs, &
                                              ir_intensities=ir_intensities)

            if (allocated(frequencies)) then
               ! Compute thermochemistry
               n_at = size(sys_geom%element_numbers)
               n_modes = size(frequencies)
               call compute_thermochemistry(sys_geom%coordinates, sys_geom%element_numbers, &
                                            frequencies, n_at, n_modes, thermo_result, &
                                            spin_multiplicity=sys_geom%multiplicity)

               ! Print vibrational analysis to log
               call print_vibrational_analysis(frequencies, reduced_masses, force_constants, &
                                               cart_disp, sys_geom%element_numbers, &
                                               force_constants_mdyne=fc_mdyne, &
                                               ir_intensities=ir_intensities, &
                                               coordinates=sys_geom%coordinates, &
                                               electronic_energy=total_energy, &
                                               spin_multiplicity=sys_geom%multiplicity)

               ! Build temporary mbe_result for JSON output
               gmbe_result%total_energy = total_energy
               gmbe_result%has_energy = .true.
               gmbe_result%has_hessian = .true.
               if (allocated(total_gradient)) then
                  gmbe_result%has_gradient = .true.
                  allocate (gmbe_result%gradient, source=total_gradient)
               end if
               allocate (gmbe_result%hessian, source=total_hessian)

               ! Populate json_data for vibrational output if present
               if (present(json_data)) then
                  json_data%output_mode = OUTPUT_MODE_GMBE_PIE
                  json_data%total_energy = total_energy
                  json_data%has_energy = .true.
                  json_data%has_vibrational = .true.

                  allocate (json_data%frequencies(n_modes))
                  allocate (json_data%reduced_masses(n_modes))
                  allocate (json_data%force_constants(n_modes))
                  json_data%frequencies = frequencies
                  json_data%reduced_masses = reduced_masses
                  json_data%force_constants = fc_mdyne
                  json_data%thermo = thermo_result

                  if (allocated(ir_intensities)) then
                     allocate (json_data%ir_intensities(n_modes))
                     json_data%ir_intensities = ir_intensities
                     json_data%has_ir_intensities = .true.
                  end if

                  if (allocated(total_gradient)) then
                     allocate (json_data%gradient, source=total_gradient)
                     json_data%has_gradient = .true.
                  end if

                  allocate (json_data%hessian, source=total_hessian)
                  json_data%has_hessian = .true.
               end if

               if (allocated(ir_intensities)) deallocate (ir_intensities)
               call gmbe_result%destroy()
               deallocate (frequencies, reduced_masses, force_constants, cart_disp, fc_mdyne)
            end if
         end block
         if (allocated(total_dipole_derivs)) deallocate (total_dipole_derivs)
      end if

      call coord_timer%stop()
      call logger%info("Time to compute GMBE PIE "//to_char(coord_timer%get_elapsed_time())//" s")
      call logger%info(" ")
      call logger%info("GMBE PIE calculation completed successfully")
      call logger%info("Final GMBE energy: "//to_char(total_energy)//" Hartree")
      call logger%info(" ")

      ! Populate json_data for non-Hessian case if present
      if (present(json_data) .and. calc_type /= CALC_TYPE_HESSIAN) then
         block
            real(dp), allocatable :: pie_energies(:)
            allocate (pie_energies(n_pie_terms))
            do term_idx = 1_int64, n_pie_terms
               pie_energies(term_idx) = results(term_idx)%energy%total()
            end do

            json_data%output_mode = OUTPUT_MODE_GMBE_PIE
            json_data%total_energy = total_energy
            json_data%has_energy = .true.
            json_data%n_pie_terms = n_pie_terms

            allocate (json_data%pie_atom_sets, source=pie_atom_sets(:, 1:n_pie_terms))
            allocate (json_data%pie_coefficients(n_pie_terms))
            json_data%pie_coefficients = pie_coefficients(1:n_pie_terms)
            allocate (json_data%pie_energies(n_pie_terms))
            json_data%pie_energies = pie_energies

            if (allocated(total_gradient)) then
               allocate (json_data%gradient, source=total_gradient)
               json_data%has_gradient = .true.
            end if
            if (allocated(total_hessian)) then
               allocate (json_data%hessian, source=total_hessian)
               json_data%has_hessian = .true.
            end if

            deallocate (pie_energies)
         end block
      end if

      call publish_pie_shieldings(pie_atom_sets, pie_coefficients, n_pie_terms, sys_geom, &
                                  results, method_config%properties%nmr_shielding, json_data)

      if (allocated(task_atom_sets)) deallocate (task_atom_sets)
      if (allocated(task_offset)) deallocate (task_offset)
      if (allocated(term_natoms)) deallocate (term_natoms)
      deallocate (results)
      if (allocated(group0_term_ids)) deallocate (group0_term_ids)
      if (allocated(group0_atom_sets)) deallocate (group0_atom_sets)
      if (allocated(group_leader_by_group)) deallocate (group_leader_by_group)
      if (allocated(group_node_counts)) deallocate (group_node_counts)
      if (allocated(total_gradient)) deallocate (total_gradient)
      if (allocated(total_hessian)) deallocate (total_hessian)

   end subroutine gmbe_pie_coordinator

   subroutine send_pie_term_payload(comm, tag, term_idx, atom_row, dest_rank)
      !! Send PIE term atom list from a row.
      type(comm_t), intent(in) :: comm
      integer, intent(in) :: tag
      integer(int64), intent(in) :: term_idx
      integer, intent(in) :: atom_row(:)
      integer, intent(in) :: dest_rank

      integer :: n_atoms, max_atoms
      integer, allocatable :: atom_list(:)
      integer(int32) :: fragment_type
      integer(int32) :: disp_code
      type(request_t) :: req(N_TERM_PAYLOAD_MSGS)

      ! PIE terms always use atom lists, and are always evaluated whole
      fragment_type = FRAGMENT_TYPE_ATOMS

      ! Last element carries the displacement code; the atom scan stops before it
      max_atoms = size(atom_row) - 1
      disp_code = int(atom_row(max_atoms + 1), int32)
      n_atoms = 0
      do while (n_atoms < max_atoms .and. atom_row(n_atoms + 1) >= 0)
         n_atoms = n_atoms + 1
      end do

      allocate (atom_list(n_atoms))
      if (n_atoms > 0) then
         atom_list = atom_row(1:n_atoms)
      end if

      call isend(comm, term_idx, dest_rank, tag, req(1))
      call isend(comm, fragment_type, dest_rank, tag, req(2))
      call isend(comm, n_atoms, dest_rank, tag, req(3))
      call isend(comm, atom_list, dest_rank, tag, req(4))
      call isend(comm, disp_code, dest_rank, tag, req(5))

      call wait(req(1))
      call wait(req(2))
      call wait(req(3))
      call wait(req(4))
      call wait(req(5))

      deallocate (atom_list)
   end subroutine send_pie_term_payload

   subroutine handle_local_worker_results(resources, worker_term_map, results, results_received, coord_timer, n_pie_terms)
      use mqc_resources, only: resources_t
      type(resources_t), intent(in) :: resources
      integer(int64), intent(inout) :: worker_term_map(:)
      type(calculation_result_t), intent(inout) :: results(:)
      integer(int64), intent(inout) :: results_received
      type(timer_type), intent(in) :: coord_timer
      integer(int64), intent(in) :: n_pie_terms

      type(MPI_Status) :: local_status
      logical :: has_pending
      integer :: worker_source
      type(request_t) :: req

      if (resources%mpi_comms%node_comm%size() <= 1) return

      do
         call iprobe(resources%mpi_comms%node_comm, MPI_ANY_SOURCE, TAG_WORKER_SCALAR_RESULT, has_pending, local_status)
         if (.not. has_pending) exit

         worker_source = local_status%MPI_SOURCE
         if (worker_term_map(worker_source) == 0) then
            call logger%error("Received result from worker "//to_char(worker_source)// &
                              " but no term was assigned!")
            call abort_run(resources%mpi_comms%world_comm, 1)
         end if

         call result_irecv(results(worker_term_map(worker_source)), resources%mpi_comms%node_comm, worker_source, &
                           TAG_WORKER_SCALAR_RESULT, req)
         call wait(req)

         if (results(worker_term_map(worker_source))%has_error) then
            call logger%error("PIE term "//to_char(worker_term_map(worker_source))// &
                              " calculation failed: "// &
                              results(worker_term_map(worker_source))%error%get_message())
            call abort_run(resources%mpi_comms%world_comm, 1)
         end if

         worker_term_map(worker_source) = 0
         results_received = results_received + 1
         if (mod(results_received, max(1_int64, n_pie_terms/10_int64)) == 0 .or. &
             results_received == n_pie_terms) then
            call logger%info("  Processed "//to_char(results_received)//"/"// &
                             to_char(n_pie_terms)//" PIE terms ["// &
                             to_char(coord_timer%get_elapsed_time())//" s]")
         end if
      end do
   end subroutine handle_local_worker_results

   subroutine handle_node_results(resources, results, results_received, coord_timer, n_pie_terms)
      use mqc_resources, only: resources_t
      type(resources_t), intent(in) :: resources
      type(calculation_result_t), intent(inout) :: results(:)
      integer(int64), intent(inout) :: results_received
      type(timer_type), intent(in) :: coord_timer
      integer(int64), intent(in) :: n_pie_terms

      integer(int64) :: term_idx
      type(MPI_Status) :: status
      logical :: has_pending
      type(request_t) :: req

      do
         call iprobe(resources%mpi_comms%world_comm, MPI_ANY_SOURCE, TAG_NODE_SCALAR_RESULT, has_pending, status)
         if (.not. has_pending) exit

         call irecv(resources%mpi_comms%world_comm, term_idx, status%MPI_SOURCE, TAG_NODE_SCALAR_RESULT, req)
         call wait(req)
      call result_irecv(results(term_idx), resources%mpi_comms%world_comm, status%MPI_SOURCE, TAG_NODE_SCALAR_RESULT, req)
         call wait(req)

         if (results(term_idx)%has_error) then
            call logger%error("PIE term "//to_char(term_idx)//" calculation failed: "// &
                              results(term_idx)%error%get_message())
            call abort_run(resources%mpi_comms%world_comm, 1)
         end if

         results_received = results_received + 1
         if (mod(results_received, max(1_int64, n_pie_terms/10_int64)) == 0 .or. &
             results_received == n_pie_terms) then
            call logger%info("  Processed "//to_char(results_received)//"/"// &
                             to_char(n_pie_terms)//" PIE terms ["// &
                             to_char(coord_timer%get_elapsed_time())//" s]")
         end if
      end do
   end subroutine handle_node_results

   subroutine handle_group_node_requests(resources, term_queue, term_ids, atom_sets, finished_nodes)
      use mqc_resources, only: resources_t
      type(resources_t), intent(in) :: resources
      type(queue_t), intent(inout) :: term_queue
      integer(int64), intent(in) :: term_ids(:)
      integer, intent(in) :: atom_sets(:, :)
      integer, intent(inout) :: finished_nodes

      integer :: request_source, dummy_msg
      integer(int64) :: local_idx, term_idx
      type(MPI_Status) :: status
      logical :: has_pending, has_item
      type(request_t) :: req

      call iprobe(resources%mpi_comms%world_comm, MPI_ANY_SOURCE, TAG_NODE_REQUEST, has_pending, status)
      if (.not. has_pending) return

      call irecv(resources%mpi_comms%world_comm, dummy_msg, status%MPI_SOURCE, TAG_NODE_REQUEST, req)
      call wait(req)
      request_source = status%MPI_SOURCE

      call queue_pop(term_queue, local_idx, has_item)
      if (has_item) then
         term_idx = term_ids(local_idx)
         call send_pie_term_payload(resources%mpi_comms%world_comm, TAG_NODE_FRAGMENT, term_idx, &
                                    atom_sets(:, local_idx), request_source)
      else
         call isend(resources%mpi_comms%world_comm, -1, request_source, TAG_NODE_FINISH, req)
         call wait(req)
         finished_nodes = finished_nodes + 1
      end if
   end subroutine handle_group_node_requests

   subroutine handle_local_worker_requests_group(resources, term_queue, term_ids, atom_sets, &
                                                 worker_term_map, local_finished_workers)
      use mqc_resources, only: resources_t
      type(resources_t), intent(in) :: resources
      type(queue_t), intent(inout) :: term_queue
      integer(int64), intent(in) :: term_ids(:)
      integer, intent(in) :: atom_sets(:, :)
      integer(int64), intent(inout) :: worker_term_map(:)
      integer, intent(inout) :: local_finished_workers

      integer(int64) :: local_idx, term_idx
      integer(int32) :: local_dummy
      type(MPI_Status) :: local_status
      logical :: has_pending, has_item
      type(request_t) :: req

      call iprobe(resources%mpi_comms%node_comm, MPI_ANY_SOURCE, TAG_WORKER_REQUEST, has_pending, local_status)
      if (.not. has_pending) return

      if (worker_term_map(local_status%MPI_SOURCE) /= 0) return

      call irecv(resources%mpi_comms%node_comm, local_dummy, local_status%MPI_SOURCE, TAG_WORKER_REQUEST, req)
      call wait(req)

      call queue_pop(term_queue, local_idx, has_item)
      if (has_item) then
         term_idx = term_ids(local_idx)
         call send_pie_term_payload(resources%mpi_comms%node_comm, TAG_WORKER_FRAGMENT, term_idx, &
                                    atom_sets(:, local_idx), local_status%MPI_SOURCE)
         worker_term_map(local_status%MPI_SOURCE) = term_idx
      else
         call isend(resources%mpi_comms%node_comm, -1, local_status%MPI_SOURCE, TAG_WORKER_FINISH, req)
         call wait(req)
         local_finished_workers = local_finished_workers + 1
      end if
   end subroutine handle_local_worker_requests_group

   subroutine gmbe_group_global_coordinator(resources, node_leader_ranks, group_ids)
      use mqc_resources, only: resources_t
      type(resources_t), intent(in) :: resources
      integer, intent(in) :: node_leader_ranks(:)
      integer, intent(in) :: group_ids(:)

      integer(int64), allocatable :: group_term_ids(:)
      integer, allocatable :: group_atom_sets(:, :)
      type(queue_t) :: group_queue
      integer(int64), allocatable :: temp_ids(:)
      integer(int64) :: idx
      integer(int32) :: batch_count
      integer(int64), allocatable :: batch_ids(:)
      type(calculation_result_t), allocatable :: batch_results(:)
      integer(int64) :: results_received
      integer(int64) :: total_group_terms
      integer(int64) :: worker_term_map(resources%mpi_comms%node_comm%size())
      integer :: finished_nodes
      integer :: local_finished_workers
      integer :: local_node_done
      integer :: group_id
      integer :: group_node_count
      integer :: i
      type(request_t) :: req

      group_id = 1
      do i = 1, size(node_leader_ranks)
         if (node_leader_ranks(i) == resources%mpi_comms%world_comm%rank()) then
            group_id = group_ids(i)
            exit
         end if
      end do
      group_node_count = count(group_ids == group_id)

      call receive_group_assignment_matrix(resources%mpi_comms%world_comm, group_term_ids, group_atom_sets)

      if (size(group_term_ids) > 0) then
         ! Queue stores local indices (1..N) into group_term_ids/group_atom_sets.
         allocate (temp_ids(size(group_term_ids)))
         do idx = 1_int64, size(group_term_ids, kind=int64)
            temp_ids(idx) = idx
         end do
         call queue_init_from_list(group_queue, temp_ids)
         deallocate (temp_ids)
      else
         group_queue%count = 0_int64
         group_queue%head = 1_int64
      end if

      batch_count = 0
      allocate (batch_ids(GROUP_RESULT_BATCH_SIZE))
      allocate (batch_results(GROUP_RESULT_BATCH_SIZE))
      results_received = 0_int64
      total_group_terms = int(size(group_term_ids, kind=int64), int64)
      worker_term_map = 0
      finished_nodes = 0
      local_finished_workers = 0
      local_node_done = 0

      do while (finished_nodes < group_node_count .or. results_received < total_group_terms)

         call handle_local_worker_results_to_batch(resources%mpi_comms%node_comm, &
                                                   resources%mpi_comms%world_comm, &
                                                   worker_term_map, batch_count, batch_ids, batch_results, &
                                                   results_received)
         call handle_node_results_to_batch(resources%mpi_comms%world_comm, batch_count, batch_ids, batch_results, &
                                           results_received)

         call handle_group_node_requests(resources, group_queue, group_term_ids, group_atom_sets, finished_nodes)

         if (resources%mpi_comms%node_comm%size() > 1 .and. &
             local_finished_workers < resources%mpi_comms%node_comm%size() - 1) then
            call handle_local_worker_requests_group(resources, group_queue, group_term_ids, group_atom_sets, &
                                                    worker_term_map, local_finished_workers)
         end if

         if (local_node_done == 0) then
            if (queue_is_empty(group_queue) .and. &
                (resources%mpi_comms%node_comm%size() == 1 .or. &
                 local_finished_workers >= resources%mpi_comms%node_comm%size() - 1)) then
               local_node_done = 1
               finished_nodes = finished_nodes + 1
            end if
         end if

         if (batch_count >= GROUP_RESULT_BATCH_SIZE) then
            call flush_group_results(resources%mpi_comms%world_comm, batch_count, batch_ids, batch_results)
         end if
      end do

      call flush_group_results(resources%mpi_comms%world_comm, batch_count, batch_ids, batch_results)

      call isend(resources%mpi_comms%world_comm, 0, 0, TAG_GROUP_DONE, req)
      call wait(req)

      deallocate (group_term_ids)
      deallocate (group_atom_sets)
      deallocate (batch_ids)
      deallocate (batch_results)
   end subroutine gmbe_group_global_coordinator

end module mqc_gmbe_fragment_distribution_scheme
