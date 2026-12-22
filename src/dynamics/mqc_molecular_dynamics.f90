!! Born-Oppenheimer molecular dynamics over any method this program can gradient
module mqc_molecular_dynamics
   !! A trajectory is a loop *over* calculations, so like a geometry
   !! optimization it sits above `run_calculation` and `main` dispatches it.
   !!
   !! Rank 0 holds the trajectory and moves the atoms; the other ranks compute
   !! what `mqc_step_engine` hands them. The motion itself is
   !! `mqc_md_integrator`.
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use pic_types, only: dp, int32
   use pic_mpi_lib, only: bcast
   use pic_logger, only: logger => global_logger
   use pic_io, only: to_char
   use pic_timer, only: timer_type
   use mqc_calc_types, only: CALC_TYPE_GRADIENT
   use mqc_calculation_keywords, only: aimd_keywords_t, MD_THERMOSTAT_NONE, &
                                       MD_THERMOSTAT_UNKNOWN, md_thermostat_to_string
   use mqc_config_adapter, only: driver_config_t
   use mqc_config_types, only: bond_t
   use mqc_convergence_report, only: convergence_header
   use mqc_elements, only: element_mass
   use mqc_error, only: error_t, ERROR_GENERIC, ERROR_VALIDATION
   use mqc_md_integrator, only: md_state_t, md_propagator_t, md_draw_velocities, &
                                md_first_half, md_second_half, md_temperature, &
                                md_conserved_energy
   use mqc_md_output, only: md_summary_t, open_md_trajectory, write_md_frame, &
                            write_md_json, md_output_path, AU_TIME_TO_FS
   use mqc_md_restart, only: write_md_restart, read_md_restart
   use mqc_physical_constants, only: AMU_TO_AU, HARTREE_TO_KCALMOL
   use mqc_physical_fragment, only: system_geometry_t
   use mqc_resources, only: resources_t
   use mqc_result_types, only: calculation_result_t
   use mqc_scf_common, only: lindep_tally_t, lindep_collect_begin, lindep_collect_end, &
                             report_linear_dependence_tally
   use mqc_step_engine, only: step_engine_t
   implicit none
   private

   public :: run_molecular_dynamics

   real(dp), parameter :: HYDROGEN_TIMESTEP_FS = 1.0_dp
      !! Above this an X-H stretch, with a period near 9 fs, is sampled too
      !! coarsely to conserve energy.
   real(dp), parameter :: RESTART_ENERGY_TOLERANCE = 1.0e-6_dp
      !! Hartree. A restart whose energy is reproduced to this is on the same
      !! potential.
   integer, parameter :: LINE_LEN = 128
   integer, parameter :: TABLE_WIDTH = 79

contains

   subroutine run_molecular_dynamics(resources, config, sys_geom, bonds, error)
      !! Run the trajectory `config%aimd` describes. Every rank calls this.
      !!
      !! On return rank 0 holds the last geometry in `sys_geom`. The other
      !! ranks' copies are as they were.
      type(resources_t), intent(in) :: resources
      type(driver_config_t), intent(in) :: config
      type(system_geometry_t), intent(inout) :: sys_geom
      type(bond_t), intent(in), optional :: bonds(:)
      type(error_t), intent(inout) :: error

      type(step_engine_t) :: engine
      type(md_state_t) :: state
      type(md_summary_t) :: summary
      integer(int32) :: refused
      integer :: rank

      rank = resources%mpi_comms%world_comm%rank()

      ! Everything that can be refused is decided before the workers are told
      ! to expect a geometry, and every rank learns the answer: a rank 0 that
      ! returned on its own would leave them waiting.
      if (rank == 0) then
         call check_settings(config, sys_geom, error)
         if (.not. error%has_error()) call prepare_state(config%aimd, sys_geom, state, summary, error)
      end if
      refused = 0_int32
      if (rank == 0 .and. error%has_error()) refused = 1_int32
      call bcast(resources%mpi_comms%world_comm, refused, 1_int32, 0_int32)
      if (refused /= 0_int32) return

      call engine%begin(resources, config, sys_geom, bonds)
      if (rank == 0) then
         ! From the deck's geometry and not a restart's, so that a trajectory
         ! continued is on the surface it was started on.
         call engine%freeze_terms(config%aimd%freeze_terms)
         call propagate(engine, state, summary, error)
         call engine%stop_workers()
         sys_geom%coordinates = state%coordinates
      else
         call engine%serve()
      end if
      call engine%finish()

   end subroutine run_molecular_dynamics

   subroutine check_settings(config, sys_geom, error)
      !! Refuse a trajectory that could not run, or would not mean anything
      type(driver_config_t), intent(in) :: config
      type(system_geometry_t), intent(in) :: sys_geom
      type(error_t), intent(inout) :: error

      associate (md => config%aimd)
         if (sys_geom%total_atoms < 2) then
            call error%set(ERROR_VALIDATION, &
                           "Nothing to propagate: a single atom feels no force.")
         else if (any(atomic_masses(sys_geom) <= 0.0_dp)) then
            call error%set(ERROR_VALIDATION, "Dynamics needs a mass for every atom, and one "// &
                           "of these elements has none.")
         else if (md%nsteps <= 0) then
            call error%set(ERROR_VALIDATION, "keywords.aimd.steps has to say how many steps "// &
                           "to take, and is "//to_char(md%nsteps)//".")
         else if (md%dt <= 0.0_dp) then
            call error%set(ERROR_VALIDATION, "keywords.aimd.timestep has to be positive.")
         else if (md%initial_temperature < 0.0_dp) then
            call error%set(ERROR_VALIDATION, "keywords.aimd.temperature cannot be negative.")
         else if (md%output_frequency <= 0) then
            call error%set(ERROR_VALIDATION, "keywords.aimd.output_frequency has to be at "// &
                           "least 1.")
         else if (md%restart_frequency <= 0) then
            call error%set(ERROR_VALIDATION, "keywords.aimd.restart_frequency has to be at "// &
                           "least 1.")
         else if (md%thermostat == MD_THERMOSTAT_UNKNOWN) then
            ! A backstop for the callers that convert a config without passing
            ! an error to `config_to_driver`.
            call error%set(ERROR_VALIDATION, "Unknown keywords.aimd.thermostat. Use none, "// &
                           "langevin or bussi.")
         else if (md%thermostat /= MD_THERMOSTAT_NONE .and. md%relaxation_time <= 0.0_dp) then
            call error%set(ERROR_VALIDATION, "keywords.aimd.relaxation_time has to be positive.")
         else if (names_checkpoint(config)) then
            ! It names one geometry, and the second step would abort on it.
            call error%set(ERROR_VALIDATION, "system.checkpoint records the fragments of one "// &
                           "geometry and cannot follow a trajectory. Drop it: dynamics "// &
                           "writes its own restart file, which keywords.aimd.restart reads.")
         end if
      end associate

   end subroutine check_settings

   pure function names_checkpoint(config) result(named)
      type(driver_config_t), intent(in) :: config
      logical :: named

      named = allocated(config%checkpoint_file)
      if (named) named = len_trim(config%checkpoint_file) > 0
   end function names_checkpoint

   pure function atomic_masses(sys_geom) result(masses)
      !! Standard atomic masses, amu; zero for an element with none
      type(system_geometry_t), intent(in) :: sys_geom
      real(dp) :: masses(sys_geom%total_atoms)

      integer :: i

      do i = 1, sys_geom%total_atoms
         masses(i) = element_mass(sys_geom%element_numbers(i))
      end do
   end function atomic_masses

   subroutine prepare_state(md, sys_geom, state, summary, error)
      !! The trajectory at its first step here: drawn, or read back
      type(aimd_keywords_t), intent(in) :: md
      type(system_geometry_t), intent(in) :: sys_geom
      type(md_state_t), intent(inout) :: state
      type(md_summary_t), intent(inout) :: summary
      type(error_t), intent(inout) :: error

      allocate (state%masses, source=atomic_masses(sys_geom)*AMU_TO_AU)
      allocate (state%gradient(3, sys_geom%total_atoms), source=0.0_dp)

      if (allocated(md%restart)) then
         call read_md_restart(md%restart, sys_geom%element_numbers, state, &
                              summary%conserved_start, error)
         if (error%has_error()) return
         if (state%step >= md%nsteps) then
            call error%set(ERROR_VALIDATION, "keywords.aimd.restart is already at step "// &
                           to_char(state%step)//", and keywords.aimd.steps asks for "// &
                           to_char(md%nsteps)//". It counts the whole trajectory, not the "// &
                           "steps still to take.")
            return
         end if
      else
         allocate (state%coordinates, source=sys_geom%coordinates)
         call state%random%seed(md%seed)
         call md_draw_velocities(state, md%initial_temperature)
      end if

      summary%first_step = state%step
      summary%timestep_fs = md%dt
      summary%thermostat = md_thermostat_to_string(md%thermostat)
   end subroutine prepare_state

   subroutine propagate(engine, state, summary, error)
      !! The trajectory itself. Rank 0 only, with the workers in `serve`.
      type(step_engine_t), intent(inout) :: engine
      type(md_state_t), intent(inout) :: state
      type(md_summary_t), intent(inout) :: summary
      type(error_t), intent(inout) :: error

      type(aimd_keywords_t) :: md
      type(md_propagator_t) :: propagator
      type(lindep_tally_t) :: lindep
      character(len=:), allocatable :: restart_path, trajectory_path
      integer :: unit
      logical :: resumed

      md = engine%config%aimd
      resumed = allocated(md%restart)
      restart_path = md_output_path("_dynamics.restart")
      trajectory_path = md_output_path("_trajectory.xyz")

      propagator%timestep = md%dt/AU_TIME_TO_FS
      propagator%thermostat = md%thermostat
      propagator%temperature = md%thermostat_temperature
      propagator%relaxation_time = md%relaxation_time/AU_TIME_TO_FS

      call report_settings(md, state, engine%sys_geom%element_numbers)

      ! One gradient before anything is opened for writing: it is where a
      ! method that has none says so.
      call start_gradient(engine, state, resumed, summary, error)
      if (error%has_error()) return

      ! After everything that could refuse the run, so a refusal leaves an
      ! earlier trajectory of the same name alone.
      if (resumed) then
         call open_md_trajectory(trajectory_path, state%step, unit, error)
      else
         call open_md_trajectory(trajectory_path, -1, unit, error)
      end if
      if (error%has_error()) return

      call convergence_header(.true., "molecular dynamics", &
                              "    step    time/fs     E(potential)   T/K      conserved energy     qc_time", &
                              TABLE_WIDTH)
      if (.not. resumed) then
         call write_md_frame(unit, state, engine%sys_geom%element_numbers, error)
         call report_step(state, 0.0_dp)
      end if

      ! The basis is the same at every step, so its linear dependence is
      ! reported once and not once per SCF.
      call lindep_collect_begin()
      if (.not. error%has_error()) then
         call take_steps(engine, state, propagator, summary, unit, restart_path, error)
      end if
      call lindep_collect_end(lindep)
      call logger%info("  "//repeat("-", TABLE_WIDTH))
      call report_linear_dependence_tally(lindep, "dynamics steps")
      close (unit)

      call report_summary(state, summary)
      call logger%info("Trajectory written to "//trajectory_path)
      if (error%has_error()) return

      call write_md_json(md_output_path("_dynamics.json"), summary, state, &
                         engine%sys_geom%element_numbers, error)
      if (error%has_error()) return
      call logger%info("Dynamics record written to "//md_output_path("_dynamics.json"))
      call logger%info("Restart file written to "//restart_path)

   end subroutine propagate

   subroutine take_steps(engine, state, propagator, summary, unit, restart_path, error)
      !! Step to the end of the trajectory, writing as it goes
      !!
      !! A step whose gradient fails is taken back: `state` is returned as it
      !! was before the step, and is what the restart file then holds. That
      !! takes a gradient that returns: a fragment whose SCF fails ends the
      !! program inside the fragment code instead.
      ! TODO(mqc): so a fragmented run loses the steps since its last restart
      ! file. The expansions would have to return the failure on every rank.
      type(step_engine_t), intent(inout) :: engine
      type(md_state_t), intent(inout) :: state
      type(md_propagator_t), intent(in) :: propagator
      type(md_summary_t), intent(inout) :: summary
      integer, intent(in) :: unit    !! The trajectory, open for writing
      character(len=*), intent(in) :: restart_path
      type(error_t), intent(inout) :: error

      type(md_state_t) :: before
      type(error_t) :: restart_error
      type(timer_type) :: clock
      real(dp) :: qc_time
      logical :: last, warned

      warned = .false.
      qc_time = 0.0_dp
      associate (md => engine%config%aimd, elements => engine%sys_geom%element_numbers)
         do while (state%step < md%nsteps)
            before = state
            call md_first_half(state, propagator)
            call clock%start()
            call evaluate(engine, state, error)
            qc_time = qc_time + clock%get_elapsed_time()
            if (error%has_error()) then
               state = before
               call write_md_restart(restart_path, state, elements, summary%conserved_start, &
                                     restart_error)
               if (.not. restart_error%has_error()) then
                  call logger%error("  The last complete step, "//to_char(state%step)// &
                                    ", was saved to "//restart_path)
               end if
               return
            end if
            call md_second_half(state, propagator)
            call summary%sample(state)

            last = state%step == md%nsteps
            if (last .or. modulo(state%step, md%output_frequency) == 0) then
               call write_md_frame(unit, state, elements, error)
               if (error%has_error()) return
               call report_step(state, qc_time)
               qc_time = 0.0_dp
               if (.not. warned) call warn_of_new_pairs(engine, warned)
            end if
            ! After the frame, so the file never names a step the trajectory
            ! has not reached.
            if (last .or. modulo(state%step, md%restart_frequency) == 0) then
               call write_md_restart(restart_path, state, elements, summary%conserved_start, error)
               if (error%has_error()) return
            end if
         end do
      end associate

   end subroutine take_steps

   subroutine start_gradient(engine, state, resumed, summary, error)
      !! The gradient the first step leaves from
      type(step_engine_t), intent(inout) :: engine
      type(md_state_t), intent(inout) :: state
      logical, intent(in) :: resumed   !! `state` came from a restart file
      type(md_summary_t), intent(inout) :: summary
      type(error_t), intent(inout) :: error

      real(dp) :: saved_potential

      saved_potential = state%potential
      call evaluate(engine, state, error)
      if (error%has_error()) return

      if (.not. resumed) then
         summary%conserved_start = md_conserved_energy(state)
      else if (abs(state%potential - saved_potential) > RESTART_ENERGY_TOLERANCE) then
         ! Legitimate -- equilibrate with one method, sample with another --
         ! but then the energy it began with is no longer a reference.
         call logger%warning("  The restart file's energy is not this deck's at the same "// &
                             "geometry: the")
         call logger%warning("  method, or the list of fragments, has changed. The conserved "// &
                             "energy is")
         call logger%warning("  measured from here.")
         summary%conserved_start = md_conserved_energy(state)
      else
         ! The saved value, so that rounding in the SCF does not make a
         ! continued trajectory differ from an uninterrupted one.
         state%potential = saved_potential
      end if
   end subroutine start_gradient

   subroutine evaluate(engine, state, error)
      !! Energy and gradient at `state%coordinates`
      type(step_engine_t), intent(inout) :: engine
      type(md_state_t), intent(inout) :: state
      type(error_t), intent(inout) :: error

      type(calculation_result_t) :: result

      call engine%compute(CALC_TYPE_GRADIENT, state%coordinates, result, quiet=.true.)

      ! The gradient array can carry whatever had accumulated before the
      ! failure, which reads as a plausible small gradient.
      if (result%has_error) then
         call error%set(ERROR_GENERIC, "the gradient after step "//to_char(state%step)// &
                        " failed: "//result%error%get_message())
         return
      end if
      if (.not. result%has_gradient) then
         call error%set(ERROR_VALIDATION, "the method in this deck returned no gradient, and "// &
                        "dynamics needs one.")
         return
      end if
      if (.not. (all(ieee_is_finite(result%gradient)) .and. &
                 ieee_is_finite(result%energy%total()))) then
         call error%set(ERROR_GENERIC, "the gradient after step "//to_char(state%step)// &
                        " is not a number.")
         return
      end if

      state%potential = result%energy%total()
      state%gradient = result%gradient
   end subroutine evaluate

   subroutine warn_of_new_pairs(engine, warned)
      !! Say so, once, when the frozen term list has gone stale
      type(step_engine_t), intent(in) :: engine
      logical, intent(inout) :: warned

      integer :: n_new

      n_new = engine%count_new_pairs()
      if (n_new == 0) return
      call logger%warning("  "//to_char(n_new)//" fragment pair(s) screened out at the start "// &
                          "are now inside the cutoff,")
      call logger%warning("  and their interaction is not in the energy. Use a longer cutoff, "// &
                          "or none.")
      warned = .true.
   end subroutine warn_of_new_pairs

   subroutine report_settings(md, state, element_numbers)
      !! What is about to run, and a timestep unlikely to work
      type(aimd_keywords_t), intent(in) :: md
      type(md_state_t), intent(in) :: state
      integer, intent(in) :: element_numbers(:)

      character(len=LINE_LEN) :: line

      call logger%info(" ")
      call logger%info("Born-Oppenheimer molecular dynamics")
      write (line, "(a,f8.3,a,i0)") "  Timestep:", md%dt, " fs, to step ", md%nsteps
      call logger%info(trim(line))
      if (allocated(md%restart)) then
         call logger%info("  Continuing from step "//to_char(state%step)//" of "//md%restart)
      else
         write (line, "(a,f8.2,a,i0)") "  Starting temperature:", md%initial_temperature, &
            " K, seed ", md%seed
         call logger%info(trim(line))
      end if
      if (md%thermostat == MD_THERMOSTAT_NONE) then
         call logger%info("  Ensemble: NVE")
      else
         write (line, "(3a,f8.2,a,f9.2,a)") "  Ensemble: NVT, ", &
            md_thermostat_to_string(md%thermostat), " thermostat at", &
            md%thermostat_temperature, " K, relaxation time", md%relaxation_time, " fs"
         call logger%info(trim(line))
      end if

      if (md%dt > HYDROGEN_TIMESTEP_FS .and. any(element_numbers == 1)) then
         call logger%warning("  A timestep above 1 fs is too long for bonds to hydrogen. "// &
                             "Watch the conserved energy.")
      end if
   end subroutine report_settings

   subroutine report_step(state, qc_time)
      !! One row of the table
      type(md_state_t), intent(in) :: state
      real(dp), intent(in) :: qc_time   !! Seconds of gradients since the last row

      character(len=LINE_LEN) :: line

      write (line, "(i8,f11.2,f17.8,f9.2,f20.8,f10.2,a)") state%step, &
         state%time*AU_TIME_TO_FS, state%potential, md_temperature(state), &
         md_conserved_energy(state), qc_time, " s"
      call logger%info(trim(line))
   end subroutine report_step

   subroutine report_summary(state, summary)
      !! How warm it was, and how well the energy held
      type(md_state_t), intent(in) :: state
      type(md_summary_t), intent(in) :: summary

      character(len=LINE_LEN) :: line

      call logger%info(" ")
      call logger%info("  Dynamics stopped at step "//to_char(state%step))
      if (summary%n_sampled == 0) return
      write (line, "(a,f9.2,a,f9.2,a)") "  Mean temperature:", summary%mean_temperature(), &
         " K, standard deviation", summary%temperature_deviation(), " K"
      call logger%info(trim(line))
      write (line, "(a,es10.3,a,es10.3,a)") "  Conserved energy moved by at most ", &
         summary%largest_deviation, " Hartree, ", &
         summary%largest_deviation*HARTREE_TO_KCALMOL/real(size(state%masses), dp), &
         " kcal/mol per atom"
      call logger%info(trim(line))
   end subroutine report_summary

end module mqc_molecular_dynamics
