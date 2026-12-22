submodule(mqc_mbe_fragment_distribution_scheme) mqc_hessian_distribution_scheme
   implicit none

contains

   module subroutine distributed_unfragmented_hessian(world_comm, sys_geom, config, json_data)
      !! Compute Hessian for unfragmented system using MPI distribution
      !!
      !! Uses a dynamic work queue approach: workers request displacement indices
      !! from rank 0, compute gradients, and send results back. This provides
      !! better load balancing than static work distribution.
      !!
      !! `keywords.hessian.method = "numerical"` queues the `1 + 18 N**2` energy
      !! evaluations of `energy_hessian_task_count` instead, in the same way.
      use mqc_json_output_types, only: json_output_data_t
      use mqc_calculation_defaults, only: HESSIAN_METHOD_NUMERICAL

      type(comm_t), intent(in) :: world_comm
      type(system_geometry_t), intent(in) :: sys_geom
      type(driver_config_t), intent(in) :: config  !! Driver configuration
      type(json_output_data_t), intent(out), optional :: json_data  !! JSON output data

      integer :: my_rank, n_ranks

      my_rank = world_comm%rank()
      n_ranks = world_comm%size()

      if (my_rank == 0) then
         ! Rank 0 is the coordinator
         call hessian_coordinator(world_comm, sys_geom, config, json_data)
      else if (config%method_config%hessian_method == HESSIAN_METHOD_NUMERICAL) then
         ! Other ranks are workers
         call energy_hessian_worker(world_comm, sys_geom, config)
      else
         call hessian_worker(world_comm, sys_geom, config)
      end if

      ! Synchronize all ranks before returning
      call world_comm%barrier()

   end subroutine distributed_unfragmented_hessian

   module subroutine hessian_coordinator(world_comm, sys_geom, config, json_data)
      !! Coordinator for distributed Hessian calculation
      !! Distributes displacement work and collects gradient results
      use mqc_finite_differences, only: finite_diff_hessian_from_gradients, finite_diff_dipole_derivatives, &
                                        energy_hessian_task_count
      use mqc_json_output_types, only: json_output_data_t, OUTPUT_MODE_UNFRAGMENTED
      use mqc_verbosity, only: per_item_requested
      use mqc_method_base, only: qc_method_t
      use mqc_method_factory, only: create_method
      use mqc_calculation_defaults, only: HESSIAN_METHOD_NUMERICAL

      type(comm_t), intent(in) :: world_comm
      type(system_geometry_t), intent(in) :: sys_geom
      type(driver_config_t), intent(in) :: config  !! Driver configuration
      type(json_output_data_t), intent(out), optional :: json_data  !! JSON output data

      type(physical_fragment_t) :: full_system
      type(timer_type) :: coord_timer
      real(dp), allocatable :: forward_gradients(:, :, :)  ! (n_displacements, 3, n_atoms)
      real(dp), allocatable :: backward_gradients(:, :, :)  ! (n_displacements, 3, n_atoms)
      real(dp), allocatable :: forward_dipoles(:, :)  ! (n_displacements, 3) for IR intensities
      real(dp), allocatable :: backward_dipoles(:, :)  ! (n_displacements, 3) for IR intensities
      real(dp), allocatable :: dipole_buffer(:)  ! (3)
      real(dp), allocatable :: hessian(:, :)
      real(dp), allocatable :: grad_buffer(:, :)
      logical :: has_dipole_flag, compute_dipole_derivs
      type(calculation_result_t) :: result
      integer :: n_atoms, n_displacements, n_ranks
      integer :: current_disp, finished_workers, dummy_msg, worker_rank
      integer :: disp_idx, gradient_type  ! gradient_type: 1=forward, 2=backward
      integer :: forward_received, backward_received  ! Diagnostic counters
      type(MPI_Status) :: status
      logical :: has_pending
      type(request_t) :: req
      integer :: current_log_level
      logical :: is_verbose   !! Print something once per displacement
      class(qc_method_t), allocatable :: calculator  !! Polymorphic calculator
      type(method_config_t) :: local_config  !! Local copy for verbose override
      logical :: numerical  !! Energies rather than gradients are being differenced

      n_ranks = world_comm%size()
      n_atoms = sys_geom%total_atoms
      n_displacements = 3*n_atoms
      numerical = config%method_config%hessian_method == HESSIAN_METHOD_NUMERICAL

      call logger%configuration(level=current_log_level)
      ! Split for the same reason as the fragment scheduler: the whole-Hessian
      ! matrix dump below is per-item and stays at `verbose`, while a
      ! displacement's own detail block is per-calculation and belongs at
      ! `large_info`.
      is_verbose = per_item_requested()

      call logger%info("============================================")
      call logger%info("Distributed unfragmented Hessian calculation")
      call logger%info("  Total atoms: "//to_char(n_atoms))
      if (numerical) then
         call logger%info("  Energy calculations needed: "//to_char(energy_hessian_task_count(n_displacements)))
      else
         call logger%info("  Gradient calculations needed: "//to_char(2*n_displacements))
      end if
      call logger%info("  Finite difference step size: "//to_char(config%hessian%displacement)//" Bohr")
      call logger%info("  MPI ranks: "//to_char(n_ranks))
      call logger%info("  Work distribution: Dynamic queue")
      call logger%info("============================================")

      ! Build full system geometry
      full_system%n_atoms = n_atoms
      full_system%n_caps = 0
      allocate (full_system%element_numbers(n_atoms))
      allocate (full_system%coordinates(3, n_atoms))
      full_system%element_numbers = sys_geom%element_numbers
      full_system%coordinates = sys_geom%coordinates
      full_system%charge = sys_geom%charge
      full_system%multiplicity = sys_geom%multiplicity
      call full_system%compute_nelec()

      if (numerical) then
         call collect_energy_hessian(world_comm, full_system, config, result)
         call report_hessian_results(sys_geom, config, is_verbose, result, json_data)
         return
      end if

      ! Allocate storage for all gradients (initialize to zero for diagnostics)
      allocate (forward_gradients(n_displacements, 3, n_atoms))
      allocate (backward_gradients(n_displacements, 3, n_atoms))
      forward_gradients = 0.0_dp
      backward_gradients = 0.0_dp
      allocate (grad_buffer(3, n_atoms))
      forward_received = 0
      backward_received = 0

      ! Allocate storage for dipoles (for IR intensities)
      allocate (forward_dipoles(n_displacements, 3))
      allocate (backward_dipoles(n_displacements, 3))
      allocate (dipole_buffer(3))
      forward_dipoles = 0.0_dp
      backward_dipoles = 0.0_dp
      compute_dipole_derivs = .true.  ! Will be set false if any dipole is missing

      current_disp = 1
      finished_workers = 0

      ! Process work requests and collect results
      call coord_timer%start()
      ! Until every result is in, and not only until every worker is dismissed. A
      ! worker's last result and the request after it carry different tags, so
      ! the request can be seen by a probe while the result was missed by the
      ! one before it; leaving then assembles the Hessian with a zero gradient.
      do while (finished_workers < n_ranks - 1 .or. &
                forward_received < n_displacements .or. backward_received < n_displacements)

         ! Check for incoming gradient results
         call iprobe(world_comm, MPI_ANY_SOURCE, TAG_WORKER_SCALAR_RESULT, has_pending, status)
         if (has_pending) then
            worker_rank = status%MPI_SOURCE

            ! Receive: displacement index, gradient type (1=forward, 2=backward), gradient data, dipole
            call irecv(world_comm, disp_idx, worker_rank, TAG_WORKER_SCALAR_RESULT, req)
            call wait(req)
            call irecv(world_comm, gradient_type, worker_rank, TAG_WORKER_SCALAR_RESULT, req)
            call wait(req)
            call recv(world_comm, grad_buffer, worker_rank, TAG_WORKER_SCALAR_RESULT, status)

            ! Receive dipole flag and data
            call recv(world_comm, has_dipole_flag, worker_rank, TAG_WORKER_SCALAR_RESULT, status)
            if (has_dipole_flag) then
               call recv(world_comm, dipole_buffer, worker_rank, TAG_WORKER_SCALAR_RESULT, status)
            else
               compute_dipole_derivs = .false.
            end if

            ! Store gradient and dipole in appropriate arrays
            if (gradient_type == 1) then
               forward_gradients(disp_idx, :, :) = grad_buffer
               forward_received = forward_received + 1
               if (has_dipole_flag) forward_dipoles(disp_idx, :) = dipole_buffer
            else
               backward_gradients(disp_idx, :, :) = grad_buffer
               backward_received = backward_received + 1
               if (has_dipole_flag) backward_dipoles(disp_idx, :) = dipole_buffer
            end if

            ! Log progress every 10% or at completion (count both forward and backward)
            if (gradient_type == 2) then  ! Only log after backward gradient to count complete displacements
               if (mod(disp_idx, max(1, n_displacements/10)) == 0 .or. disp_idx == n_displacements) then
                  call logger%info("  Completed "//to_char(disp_idx)//"/"//to_char(n_displacements)// &
                                   " displacement pairs in "//to_char(coord_timer%get_elapsed_time())//" s")
               end if
            end if
         end if

         ! Check for work requests from workers
         call iprobe(world_comm, MPI_ANY_SOURCE, TAG_WORKER_REQUEST, has_pending, status)
         if (has_pending) then
            worker_rank = status%MPI_SOURCE
            call irecv(world_comm, dummy_msg, worker_rank, TAG_WORKER_REQUEST, req)
            call wait(req)

            if (current_disp <= n_displacements) then
               ! Send next displacement index to worker
               call isend(world_comm, current_disp, worker_rank, TAG_WORKER_FRAGMENT, req)
               call wait(req)
               current_disp = current_disp + 1
            else
               ! No more work - tell worker to finish
               call isend(world_comm, -1, worker_rank, TAG_WORKER_FINISH, req)
               call wait(req)
               finished_workers = finished_workers + 1
            end if
         end if
      end do

      deallocate (grad_buffer)
      call coord_timer%stop()
      call logger%info("All gradient calculations completed in "//to_char(coord_timer%get_elapsed_time())//" s")

      ! Assemble Hessian from finite differences
      call logger%info("  Assembling Hessian matrix...")
      call coord_timer%start()
      call finite_diff_hessian_from_gradients(full_system, forward_gradients, backward_gradients, &
                                              config%hessian%displacement, hessian)
      call coord_timer%stop()
      call logger%info("Hessian assembly completed in "//to_char(coord_timer%get_elapsed_time())//" s")

      ! Compute energy and gradient at reference geometry
      call logger%info("  Computing reference energy and gradient...")
      local_config = config%method_config
      ! One SCF per displacement, 6N+1 of them, so per-item.
      local_config%verbose = is_verbose
      ! allocate(..., source=) rather than plain assignment: see the note in
      ! mqc_method_factory -- gfortran 13.2.0 segfaults on intrinsic
      ! assignment from a polymorphic allocatable function result.
      allocate (calculator, source=create_method(local_config))
      call calculator%calc_gradient(full_system, result)
      deallocate (calculator)
      ! As the workers do for a displaced geometry: the Hessian would be reported
      ! beside an energy that was never converged.
      if (result%has_error) then
         call logger%error("Gradient calculation error at the reference geometry: "// &
                           result%error%get_message())
         call abort_comm(world_comm, 1)
      end if

      ! Store Hessian in result
      if (allocated(result%hessian)) deallocate (result%hessian)
      allocate (result%hessian(size(hessian, 1), size(hessian, 2)))
      result%hessian = hessian
      result%has_hessian = .true.

      ! Compute dipole derivatives for IR intensities if all dipoles were received
      if (compute_dipole_derivs) then
         call logger%info("  Computing dipole derivatives for IR intensities...")
         call finite_diff_dipole_derivatives(n_atoms, forward_dipoles, backward_dipoles, &
                                             config%hessian%displacement, result%dipole_derivatives)
         result%has_dipole_derivatives = .true.
      end if

      call report_hessian_results(sys_geom, config, is_verbose, result, json_data)

      ! Cleanup
      deallocate (forward_gradients, backward_gradients)
      deallocate (forward_dipoles, backward_dipoles, dipole_buffer)
      if (allocated(hessian)) deallocate (hessian)
   end subroutine hessian_coordinator

   subroutine collect_energy_hessian(world_comm, full_system, config, result)
      !! Queue the energy evaluations of a Hessian from energies and difference them
      !!
      !! The queue is the one `hessian_coordinator` runs for gradients, with the
      !! task numbers of `energy_hessian_task` in place of displacement
      !! indices; `energy_hessian_worker` is the other end. `result` comes back
      !! with the reference energy and dipole, the Hessian, the gradient and
      !! the dipole derivatives.
      use mqc_finite_differences, only: energy_hessian_task_count, energy_hessian_task, &
                                        finite_diff_hessian_from_energies, &
                                        finite_diff_gradient_from_energies, &
                                        finite_diff_dipole_derivatives

      type(comm_t), intent(in) :: world_comm
      type(physical_fragment_t), intent(in) :: full_system
      type(driver_config_t), intent(in) :: config  !! Driver configuration
      type(calculation_result_t), intent(out) :: result

      type(timer_type) :: coord_timer
      type(calculation_result_t) :: point
      type(MPI_Status) :: status
      type(request_t) :: req
      real(dp), allocatable :: energies(:)
      real(dp), allocatable :: forward_dipoles(:, :), backward_dipoles(:, :)  ! (n_coords, 3)
      real(dp), allocatable :: numerical_gradient(:, :)
      logical :: has_pending, have_dipoles
      integer :: n_atoms, n_coords, n_tasks, n_ranks, n_received
      integer :: next_task, finished_workers, dummy_msg, worker_rank, task
      integer :: coord_i, sign_i, coord_j, sign_j

      n_ranks = world_comm%size()
      n_atoms = full_system%n_atoms
      n_coords = 3*n_atoms
      n_tasks = energy_hessian_task_count(n_coords)

      allocate (energies(n_tasks))
      energies = 0.0_dp
      allocate (forward_dipoles(n_coords, 3), backward_dipoles(n_coords, 3))
      forward_dipoles = 0.0_dp
      backward_dipoles = 0.0_dp
      have_dipoles = .true.
      n_received = 0
      next_task = 1
      finished_workers = 0

      call coord_timer%start()
      ! Until every result is in: see the same loop in `hessian_coordinator`.
      do while (finished_workers < n_ranks - 1 .or. n_received < n_tasks)

         ! Check for incoming energies: the task number, then the whole result
         call iprobe(world_comm, MPI_ANY_SOURCE, TAG_WORKER_SCALAR_RESULT, has_pending, status)
         if (has_pending) then
            worker_rank = status%MPI_SOURCE
            call irecv(world_comm, task, worker_rank, TAG_WORKER_SCALAR_RESULT, req)
            call wait(req)
            call result_recv(point, world_comm, worker_rank, TAG_WORKER_SCALAR_RESULT, status)

            energies(task) = point%energy%total()
            n_received = n_received + 1
            call energy_hessian_task(task, n_coords, coord_i, sign_i, coord_j, sign_j)
            if (task == 1) then
               ! The undisplaced point supplies the energy that goes with the Hessian.
               result%energy = point%energy
               result%has_energy = .true.
               if (point%has_dipole) then
                  result%dipole = point%dipole
                  result%has_dipole = .true.
               end if
            else if (coord_j == 0) then
               ! Dipoles of the single displacements give dmu/dR.
               if (.not. point%has_dipole) then
                  have_dipoles = .false.
               else if (sign_i > 0) then
                  forward_dipoles(coord_i, :) = point%dipole
               else
                  backward_dipoles(coord_i, :) = point%dipole
               end if
            end if
            call point%destroy()

            if (mod(n_received, max(1, n_tasks/10)) == 0 .or. n_received == n_tasks) then
               call logger%info("  Completed "//to_char(n_received)//"/"//to_char(n_tasks)// &
                                " energy evaluations in "//to_char(coord_timer%get_elapsed_time())//" s")
            end if
         end if

         ! Check for work requests from workers
         call iprobe(world_comm, MPI_ANY_SOURCE, TAG_WORKER_REQUEST, has_pending, status)
         if (has_pending) then
            worker_rank = status%MPI_SOURCE
            call irecv(world_comm, dummy_msg, worker_rank, TAG_WORKER_REQUEST, req)
            call wait(req)

            if (next_task <= n_tasks) then
               call isend(world_comm, next_task, worker_rank, TAG_WORKER_FRAGMENT, req)
               call wait(req)
               next_task = next_task + 1
            else
               ! No more work - tell worker to finish
               call isend(world_comm, -1, worker_rank, TAG_WORKER_FINISH, req)
               call wait(req)
               finished_workers = finished_workers + 1
            end if
         end if
      end do
      call coord_timer%stop()
      call logger%info("All energy calculations completed in "//to_char(coord_timer%get_elapsed_time())//" s")

      if (n_received /= n_tasks) then
         call logger%error("ERROR: Missing energies! Expected "//to_char(n_tasks)//", received "//to_char(n_received))
         call abort_comm(world_comm, 1)
      end if

      call logger%info("  Assembling Hessian matrix...")
      call finite_diff_hessian_from_energies(n_coords, energies, config%hessian%displacement, result%hessian)
      result%has_hessian = .true.
      call finite_diff_gradient_from_energies(n_atoms, energies, config%hessian%displacement, numerical_gradient)
      call move_alloc(numerical_gradient, result%gradient)
      result%has_gradient = .true.

      if (have_dipoles) then
         call logger%info("  Computing dipole derivatives for IR intensities...")
         call finite_diff_dipole_derivatives(n_atoms, forward_dipoles, backward_dipoles, &
                                             config%hessian%displacement, result%dipole_derivatives)
         result%has_dipole_derivatives = .true.
      end if
      deallocate (energies, forward_dipoles, backward_dipoles)
   end subroutine collect_energy_hessian

   subroutine report_hessian_results(sys_geom, config, is_verbose, result, json_data)
      !! Vibrational analysis, thermochemistry and printout for a finished Hessian
      !!
      !! Shared by the gradient and the energy route of `hessian_coordinator`.
      !! Destroys `result` when it is done.
      use mqc_vibrational_analysis, only: compute_vibrational_frequencies, &
                                          compute_vibrational_analysis, print_vibrational_analysis
      use mqc_thermochemistry, only: thermochemistry_result_t, compute_thermochemistry
      use mqc_json_output_types, only: json_output_data_t
      use mqc_program_limits, only: MAX_PRINTED_HESSIAN_DIM

      type(system_geometry_t), intent(in) :: sys_geom
      type(driver_config_t), intent(in) :: config  !! Driver configuration
      logical, intent(in) :: is_verbose  !! Print the Hessian matrix itself
      type(calculation_result_t), intent(inout) :: result
         !! Energy, Hessian and whatever else the run produced
      type(json_output_data_t), intent(out), optional :: json_data  !! JSON output data

      character(len=2048) :: result_line  ! Large buffer for Hessian matrix rows
      real(dp) :: hess_norm
      integer :: i, j, n_atoms
      real(dp), allocatable :: frequencies(:)
      real(dp), allocatable :: eigenvalues(:)
      real(dp), allocatable :: projected_hessian(:, :)

      n_atoms = sys_geom%total_atoms

      ! Compute vibrational frequencies from the Hessian (with trans/rot projection)
      call logger%info("  Computing vibrational frequencies (projecting trans/rot modes)...")
      call compute_vibrational_frequencies(result%hessian, sys_geom%element_numbers, frequencies, eigenvalues, &
                                           coordinates=sys_geom%coordinates, project_trans_rot=.true., &
                                           projected_hessian_out=projected_hessian)

      ! Print results
      call logger%info("============================================")
      call logger%info("Distributed Hessian calculation completed")
      write (result_line, "(a,f25.15)") "  Final energy: ", result%energy%total()
      call logger%info(trim(result_line))

      if (result%has_gradient) then
         write (result_line, "(a,f25.15)") "  Gradient norm: ", sqrt(sum(result%gradient**2))
         call logger%info(trim(result_line))
      end if

      if (result%has_hessian) then
         hess_norm = sqrt(sum(result%hessian**2))
         write (result_line, "(a,f25.15)") "  Hessian Frobenius norm: ", hess_norm
         call logger%info(trim(result_line))

         if (is_verbose .and. 3*n_atoms > MAX_PRINTED_HESSIAN_DIM) then
            call logger%info("  Hessian is "//to_char(3*n_atoms)//" x "//to_char(3*n_atoms)// &
                             "; not printed beyond "//to_char(MAX_PRINTED_HESSIAN_DIM)// &
                             " x "//to_char(MAX_PRINTED_HESSIAN_DIM)//", see the JSON output")
         end if
         if (is_verbose .and. 3*n_atoms <= MAX_PRINTED_HESSIAN_DIM) then
            call logger%info(" ")
            call logger%info("Hessian matrix (Hartree/Bohr^2):")
            do i = 1, 3*n_atoms
               write (result_line, "(a,i5,a,999f15.8)") "  Row ", i, ": ", (result%hessian(i, j), j=1, 3*n_atoms)
               call logger%info(trim(result_line))
            end do
            call logger%info(" ")

            ! Print projected mass-weighted Hessian
            if (allocated(projected_hessian)) then
               call logger%info("Mass-weighted Hessian after trans/rot projection (a.u.):")
               do i = 1, 3*n_atoms
                  write (result_line, "(a,i5,a,999f15.8)") "  Row ", i, ": ", (projected_hessian(i, j), j=1, 3*n_atoms)
                  call logger%info(trim(result_line))
               end do
               call logger%info(" ")
            end if
         end if
      end if

      ! Compute and print full vibrational analysis with thermochemistry
      if (allocated(frequencies)) then
         block
            real(dp), allocatable :: vib_freqs(:), reduced_masses(:), force_constants(:)
            real(dp), allocatable :: cart_disp(:, :), fc_mdyne(:), ir_intensities(:)
            type(thermochemistry_result_t) :: thermo_result
            integer :: n_at, n_modes

            if (result%has_dipole_derivatives) then
               call compute_vibrational_analysis(result%hessian, sys_geom%element_numbers, vib_freqs, &
                                                 reduced_masses, force_constants, cart_disp, &
                                                 coordinates=sys_geom%coordinates, &
                                                 project_trans_rot=.true., &
                                                 force_constants_mdyne=fc_mdyne, &
                                                 dipole_derivatives=result%dipole_derivatives, &
                                                 ir_intensities=ir_intensities)
            else
               call compute_vibrational_analysis(result%hessian, sys_geom%element_numbers, vib_freqs, &
                                                 reduced_masses, force_constants, cart_disp, &
                                                 coordinates=sys_geom%coordinates, &
                                                 project_trans_rot=.true., &
                                                 force_constants_mdyne=fc_mdyne)
            end if

            if (allocated(vib_freqs)) then
               ! Compute thermochemistry
               n_at = size(sys_geom%element_numbers)
               n_modes = size(vib_freqs)
               call compute_thermochemistry(sys_geom%coordinates, sys_geom%element_numbers, &
                                            vib_freqs, n_at, n_modes, thermo_result, &
                                            temperature=config%hessian%temperature, pressure=config%hessian%pressure, &
                                            spin_multiplicity=sys_geom%multiplicity)

               ! Print vibrational analysis to log
               if (allocated(ir_intensities)) then
                  call print_vibrational_analysis(vib_freqs, reduced_masses, force_constants, &
                                                  cart_disp, sys_geom%element_numbers, &
                                                  force_constants_mdyne=fc_mdyne, &
                                                  ir_intensities=ir_intensities, &
                                                  coordinates=sys_geom%coordinates, &
                                                  electronic_energy=result%energy%total(), &
                                                  temperature=config%hessian%temperature, &
                                                  pressure=config%hessian%pressure, &
                                                  spin_multiplicity=sys_geom%multiplicity)

                  ! Populate json_data
                  if (present(json_data)) then
                     call populate_vibrational_json_data(json_data, result, vib_freqs, reduced_masses, &
                                                         fc_mdyne, thermo_result, ir_intensities)
                  end if
                  deallocate (ir_intensities)
               else
                  call print_vibrational_analysis(vib_freqs, reduced_masses, force_constants, &
                                                  cart_disp, sys_geom%element_numbers, &
                                                  force_constants_mdyne=fc_mdyne, &
                                                  coordinates=sys_geom%coordinates, &
                                                  electronic_energy=result%energy%total(), &
                                                  temperature=config%hessian%temperature, &
                                                  pressure=config%hessian%pressure, &
                                                  spin_multiplicity=sys_geom%multiplicity)

                  ! Populate json_data
                  if (present(json_data)) then
                     call populate_vibrational_json_data(json_data, result, vib_freqs, reduced_masses, &
                                                         fc_mdyne, thermo_result)
                  end if
               end if
               deallocate (vib_freqs, reduced_masses, force_constants, cart_disp, fc_mdyne)
            end if
         end block
      else
         ! No Hessian/frequencies - populate basic unfragmented data
         if (present(json_data)) then
            call populate_unfragmented_json_data(json_data, result)
         end if
      end if

      ! Cleanup
      call result%destroy()
      if (allocated(frequencies)) deallocate (frequencies)
      if (allocated(eigenvalues)) deallocate (eigenvalues)
      if (allocated(projected_hessian)) deallocate (projected_hessian)

   end subroutine report_hessian_results

   module subroutine hessian_worker(world_comm, sys_geom, config)
      !! Worker for distributed Hessian calculation
      !! Requests displacement indices, computes gradients, and sends results back
      use mqc_finite_differences, only: copy_and_displace_geometry
      use mqc_method_base, only: qc_method_t
      use mqc_method_factory, only: create_method

      type(comm_t), intent(in) :: world_comm
      type(system_geometry_t), intent(in) :: sys_geom
      type(driver_config_t), intent(in) :: config  !! Driver configuration

      type(physical_fragment_t) :: full_system, displaced_geom
      type(calculation_result_t) :: grad_result
      integer :: n_atoms, disp_idx, atom_idx, coord, gradient_type, dummy_msg
      type(MPI_Status) :: status
      type(request_t) :: req
      class(qc_method_t), allocatable :: calculator  !! Polymorphic calculator
      type(method_config_t) :: local_config  !! Local copy for verbose override

      n_atoms = sys_geom%total_atoms

      ! Build full system geometry
      full_system%n_atoms = n_atoms
      full_system%n_caps = 0
      allocate (full_system%element_numbers(n_atoms))
      allocate (full_system%coordinates(3, n_atoms))
      full_system%element_numbers = sys_geom%element_numbers
      full_system%coordinates = sys_geom%coordinates
      full_system%charge = sys_geom%charge
      full_system%multiplicity = sys_geom%multiplicity
      call full_system%compute_nelec()

      ! Create calculator using factory
      local_config = config%method_config
      local_config%verbose = .false.
      ! allocate(..., source=) rather than plain assignment: see the note in
      ! mqc_method_factory -- gfortran 13.2.0 segfaults on intrinsic
      ! assignment from a polymorphic allocatable function result.
      allocate (calculator, source=create_method(local_config))

      dummy_msg = 0
      do
         ! Request work from coordinator
         call isend(world_comm, dummy_msg, 0, TAG_WORKER_REQUEST, req)
         call wait(req)
         call irecv(world_comm, disp_idx, 0, MPI_ANY_TAG, req)
         call wait(req, status)

         if (status%MPI_TAG == TAG_WORKER_FINISH) exit

         ! Compute displacement index to atom and coordinate
         atom_idx = (disp_idx - 1)/3 + 1
         coord = mod(disp_idx - 1, 3) + 1

         ! Compute FORWARD gradient
         call copy_and_displace_geometry(full_system, atom_idx, coord, config%hessian%displacement, displaced_geom)
         call calculator%calc_gradient(displaced_geom, grad_result)

         if (grad_result%has_error) then
            call logger%error("Worker gradient calculation error for forward displacement "// &
                              to_char(disp_idx)//": "//grad_result%error%get_message())
            call abort_comm(world_comm, 1)
         end if
         if (.not. grad_result%has_gradient) then
            call logger%error("Worker failed gradient for forward displacement "//to_char(disp_idx))
            call abort_comm(world_comm, 1)
         end if

         ! Send: displacement index, gradient type (1=forward), gradient data, dipole flag, dipole
         gradient_type = 1
         call isend(world_comm, disp_idx, 0, TAG_WORKER_SCALAR_RESULT, req)
         call wait(req)
         call isend(world_comm, gradient_type, 0, TAG_WORKER_SCALAR_RESULT, req)
         call wait(req)
         call send(world_comm, grad_result%gradient, 0, TAG_WORKER_SCALAR_RESULT)
         call send(world_comm, grad_result%has_dipole, 0, TAG_WORKER_SCALAR_RESULT)
         if (grad_result%has_dipole) then
            call send(world_comm, grad_result%dipole, 0, TAG_WORKER_SCALAR_RESULT)
         end if

         call grad_result%destroy()
         call displaced_geom%destroy()

         ! Compute BACKWARD gradient
         call copy_and_displace_geometry(full_system, atom_idx, coord, -config%hessian%displacement, displaced_geom)
         call calculator%calc_gradient(displaced_geom, grad_result)

         if (grad_result%has_error) then
            call logger%error("Worker gradient calculation error for backward displacement "// &
                              to_char(disp_idx)//": "//grad_result%error%get_message())
            call abort_comm(world_comm, 1)
         end if
         if (.not. grad_result%has_gradient) then
            call logger%error("Worker failed gradient for backward displacement "//to_char(disp_idx))
            call abort_comm(world_comm, 1)
         end if

         ! Send: displacement index, gradient type (2=backward), gradient data, dipole flag, dipole
         gradient_type = 2
         call isend(world_comm, disp_idx, 0, TAG_WORKER_SCALAR_RESULT, req)
         call wait(req)
         call isend(world_comm, gradient_type, 0, TAG_WORKER_SCALAR_RESULT, req)
         call wait(req)
         call send(world_comm, grad_result%gradient, 0, TAG_WORKER_SCALAR_RESULT)
         call send(world_comm, grad_result%has_dipole, 0, TAG_WORKER_SCALAR_RESULT)
         if (grad_result%has_dipole) then
            call send(world_comm, grad_result%dipole, 0, TAG_WORKER_SCALAR_RESULT)
         end if

         call grad_result%destroy()
         call displaced_geom%destroy()
      end do

      ! Cleanup
      deallocate (calculator)

   end subroutine hessian_worker

   subroutine energy_hessian_worker(world_comm, sys_geom, config)
      !! Worker for a Hessian from energies
      !!
      !! Requests task numbers, computes the energy at that displacement, and
      !! sends the task number and the whole result back. The counterpart of
      !! `hessian_worker` for `collect_energy_hessian`.
      use mqc_finite_differences, only: energy_hessian_geometry
      use mqc_method_base, only: qc_method_t
      use mqc_method_factory, only: create_method

      type(comm_t), intent(in) :: world_comm
      type(system_geometry_t), intent(in) :: sys_geom
      type(driver_config_t), intent(in) :: config  !! Driver configuration

      type(physical_fragment_t) :: full_system, displaced_geom
      type(calculation_result_t) :: point
      integer :: n_atoms, task, dummy_msg
      type(MPI_Status) :: status
      type(request_t) :: req
      class(qc_method_t), allocatable :: calculator  !! Polymorphic calculator
      type(method_config_t) :: local_config  !! Local copy for verbose override

      n_atoms = sys_geom%total_atoms

      ! Build full system geometry
      full_system%n_atoms = n_atoms
      full_system%n_caps = 0
      allocate (full_system%element_numbers(n_atoms))
      allocate (full_system%coordinates(3, n_atoms))
      full_system%element_numbers = sys_geom%element_numbers
      full_system%coordinates = sys_geom%coordinates
      full_system%charge = sys_geom%charge
      full_system%multiplicity = sys_geom%multiplicity
      call full_system%compute_nelec()

      local_config = config%method_config
      local_config%verbose = .false.
      ! allocate(..., source=) rather than plain assignment: see the note in
      ! mqc_method_factory -- gfortran 13.2.0 segfaults on intrinsic
      ! assignment from a polymorphic allocatable function result.
      allocate (calculator, source=create_method(local_config))

      dummy_msg = 0
      do
         ! Request work from coordinator
         call isend(world_comm, dummy_msg, 0, TAG_WORKER_REQUEST, req)
         call wait(req)
         call irecv(world_comm, task, 0, MPI_ANY_TAG, req)
         call wait(req, status)

         if (status%MPI_TAG == TAG_WORKER_FINISH) exit

         call energy_hessian_geometry(full_system, task, config%hessian%displacement, displaced_geom)
         call calculator%calc_energy(displaced_geom, point)
         call displaced_geom%destroy()

         if (point%has_error) then
            call logger%error("Worker energy calculation error for task "// &
                              to_char(task)//": "//point%error%get_message())
            call abort_comm(world_comm, 1)
         end if

         call isend(world_comm, task, 0, TAG_WORKER_SCALAR_RESULT, req)
         call wait(req)
         call result_send(point, world_comm, 0, TAG_WORKER_SCALAR_RESULT)
         call point%destroy()
      end do

      deallocate (calculator)
   end subroutine energy_hessian_worker

   subroutine populate_vibrational_json_data(json_data, result, frequencies, reduced_masses, &
                                             force_constants, thermo_result, ir_intensities)
      !! Populate json_data with vibrational analysis results
      use mqc_json_output_types, only: json_output_data_t, OUTPUT_MODE_UNFRAGMENTED
      use mqc_thermochemistry, only: thermochemistry_result_t

      type(json_output_data_t), intent(out) :: json_data
      type(calculation_result_t), intent(in) :: result
      real(dp), intent(in) :: frequencies(:)
      real(dp), intent(in) :: reduced_masses(:)
      real(dp), intent(in) :: force_constants(:)
      type(thermochemistry_result_t), intent(in) :: thermo_result
      real(dp), intent(in), optional :: ir_intensities(:)

      integer :: n_modes

      n_modes = size(frequencies)

      json_data%output_mode = OUTPUT_MODE_UNFRAGMENTED
      json_data%total_energy = result%energy%total()
      json_data%has_energy = .true.

      ! Copy gradient if available
      if (result%has_gradient) then
         allocate (json_data%gradient(size(result%gradient, 1), size(result%gradient, 2)))
         json_data%gradient = result%gradient
         json_data%has_gradient = .true.
      end if

      ! Copy dipole if available
      if (result%has_dipole) then
         allocate (json_data%dipole(3))
         json_data%dipole = result%dipole
         json_data%has_dipole = .true.
      end if

      ! Copy Hessian if available
      if (result%has_hessian) then
         allocate (json_data%hessian(size(result%hessian, 1), size(result%hessian, 2)))
         json_data%hessian = result%hessian
         json_data%has_hessian = .true.
      end if

      ! Copy vibrational data
      allocate (json_data%frequencies(n_modes))
      allocate (json_data%reduced_masses(n_modes))
      allocate (json_data%force_constants(n_modes))
      json_data%frequencies = frequencies
      json_data%reduced_masses = reduced_masses
      json_data%force_constants = force_constants
      json_data%has_vibrational = .true.

      ! Copy IR intensities if available
      if (present(ir_intensities)) then
         allocate (json_data%ir_intensities(n_modes))
         json_data%ir_intensities = ir_intensities
         json_data%has_ir_intensities = .true.
      end if

      ! Copy thermochemistry
      json_data%thermo = thermo_result

   end subroutine populate_vibrational_json_data

   subroutine populate_unfragmented_json_data(json_data, result)
      !! Populate json_data with basic unfragmented calculation results
      use mqc_json_output_types, only: json_output_data_t, OUTPUT_MODE_UNFRAGMENTED

      type(json_output_data_t), intent(out) :: json_data
      type(calculation_result_t), intent(in) :: result

      json_data%output_mode = OUTPUT_MODE_UNFRAGMENTED
      json_data%total_energy = result%energy%total()
      json_data%has_energy = .true.

      ! Copy gradient if available
      if (result%has_gradient) then
         allocate (json_data%gradient(size(result%gradient, 1), size(result%gradient, 2)))
         json_data%gradient = result%gradient
         json_data%has_gradient = .true.
      end if

      ! Copy dipole if available
      if (result%has_dipole) then
         allocate (json_data%dipole(3))
         json_data%dipole = result%dipole
         json_data%has_dipole = .true.
      end if

      ! Copy Hessian if available
      if (result%has_hessian) then
         allocate (json_data%hessian(size(result%hessian, 1), size(result%hessian, 2)))
         json_data%hessian = result%hessian
         json_data%has_hessian = .true.
      end if

   end subroutine populate_unfragmented_json_data

end submodule mqc_hessian_distribution_scheme
