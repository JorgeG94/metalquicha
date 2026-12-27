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
                                       MD_THERMOSTAT_UNKNOWN, md_thermostat_to_string, &
                                       MD_THERMOSTAT_NOSE_HOOVER, MD_THERMOSTAT_BERENDSEN, &
                                       MD_THERMOSTAT_NAMES, &
                                       MD_BAROSTAT_NONE, MD_BAROSTAT_UNKNOWN, &
                                       MD_BAROSTAT_CRESCALE, MD_BAROSTAT_MTTK, &
                                       MD_BAROSTAT_BERENDSEN, MD_BAROSTAT_NAMES, &
                                       md_barostat_to_string
   use mqc_config_adapter, only: driver_config_t
   use mqc_config_types, only: bond_t
   use mqc_convergence_report, only: convergence_header
   use mqc_elements, only: element_mass
   use mqc_error, only: error_t, ERROR_GENERIC, ERROR_VALIDATION
   use mqc_md_confinement, only: add_confinement
   use mqc_md_integrator, only: md_state_t, md_propagator_t, md_draw_velocities, &
                                md_first_half, md_second_half, md_temperature, &
                                md_conserved_energy, md_pressure, md_prepare, &
                                md_state_freedom, target_temperature
   use mqc_md_output, only: md_summary_t, open_md_trajectory, write_md_frame, &
                            write_md_json, md_output_path, AU_TIME_TO_FS
   use mqc_method_types, only: METHOD_TYPE_EFP2
   use mqc_md_restart, only: write_md_restart, read_md_restart, md_reference_t
   use mqc_periodic_images, only: check_single_copies
   use mqc_physical_constants, only: AMU_TO_AU, HARTREE_TO_KCALMOL, BAR_TO_AU, &
                                     ANGSTROM_TO_BOHR, BOHR_TO_ANGSTROM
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
   real(dp), parameter :: RIGID_TIMESTEP_FS = 2.0_dp
      !! The same for a rigid molecule, whose fastest motion is the rocking of a
      !! hydrogen-bonded water, with a period near 40 fs.
   real(dp), parameter :: RESTART_ENERGY_TOLERANCE = 1.0e-6_dp
      !! Hartree. A restart whose energy is reproduced to this is on the same
      !! potential.
   integer, parameter :: LINE_LEN = 160
   integer, parameter :: TABLE_WIDTH = 79
   real(dp), parameter :: LEAST_STEPS_PER_PERIOD = 10.0_dp
      !! A Nose-Hoover thermostat or an MTTK piston swings with a period of
      !! `2 pi` times its relaxation time. A relaxation time of fewer steps than
      !! this is integrated too coarsely.

   real(dp), parameter :: RAMP_TOLERANCE = 1.0e-6_dp
      !! Kelvin, above the rounding of a target computed twice

   type :: trajectory_t
      !! What a run carries from step to step besides the state
      type(md_summary_t) :: summary
      type(md_reference_t) :: reference
      real(dp) :: saved_conserved = 0.0_dp      !! From the restart file
      real(dp) :: confinement_energy = 0.0_dp   !! In `state%potential`, Hartree
   end type trajectory_t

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
      type(trajectory_t) :: run
      integer(int32) :: refused
      integer :: rank

      rank = resources%mpi_comms%world_comm%rank()

      ! Everything that can be refused is decided before the workers are told
      ! to expect a geometry, and every rank learns the answer: a rank 0 that
      ! returned on its own would leave them waiting.
      if (rank == 0) then
         call check_settings(config, sys_geom, error)
         if (.not. error%has_error()) call prepare_state(config, sys_geom, state, run, error)
      end if
      refused = 0_int32
      if (rank == 0 .and. error%has_error()) refused = 1_int32
      call bcast(resources%mpi_comms%world_comm, refused, 1_int32, 0_int32)
      if (refused /= 0_int32) return

      call engine%begin(resources, config, sys_geom, bonds)
      if (rank == 0) then
         ! Where a restart's own terms were chosen, and not where it stopped, so
         ! that a trajectory continued is on the surface it left.
         engine%sys_geom%coordinates = run%reference%coordinates
         engine%sys_geom%cell = run%reference%cell
         ! Rigid fragments interact all at once, and there is no list of terms.
         if (state%bodies%n == 0) call engine%freeze_terms(config%aimd%freeze_terms, error)
         if (.not. error%has_error()) call propagate(engine, state, run, error)
         call engine%stop_workers()
         sys_geom%coordinates = state%coordinates
         sys_geom%cell = state%cell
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
            call error%set(ERROR_VALIDATION, "Unknown keywords.aimd.thermostat. Use "// &
                           MD_THERMOSTAT_NAMES//".")
         else if (md%thermostat /= MD_THERMOSTAT_NONE .and. md%relaxation_time <= 0.0_dp) then
            call error%set(ERROR_VALIDATION, "keywords.aimd.relaxation_time has to be positive.")
         else if (names_checkpoint(config)) then
            ! It names one geometry, and the second step would abort on it.
            call error%set(ERROR_VALIDATION, "system.checkpoint records the fragments of one "// &
                           "geometry and cannot follow a trajectory. Drop it: dynamics "// &
                           "writes its own restart file, which keywords.aimd.restart reads.")
         else if (md%refresh_terms < 0) then
            call error%set(ERROR_VALIDATION, "keywords.aimd.refresh_terms cannot be negative.")
         else if (md%refresh_terms > 0 .and. (config%nlevel <= 0 .or. .not. md%freeze_terms &
                                              .or. moves_rigidly(config) &
                                              .or. config%allow_overlapping_fragments)) then
            call error%set(ERROR_VALIDATION, "keywords.aimd.refresh_terms chooses a frozen list "// &
                           "of fragments again, and this run has none.")
         else if (sys_geom%cell%active .and. config%nlevel > 0 .and. .not. md%freeze_terms) then
            call error%set(ERROR_VALIDATION, "keywords.aimd.freeze_terms cannot be false with a "// &
                           "periodic cell: the energy would jump whenever another copy of a "// &
                           "fragment became the nearest. Use refresh_terms.")
         else if (md%confinement_radius < 0.0_dp .or. md%confinement_force_constant < 0.0_dp) then
            call error%set(ERROR_VALIDATION, "keywords.aimd.confinement_radius and "// &
                           "confinement_force_constant cannot be negative.")
         else if (md%confinement_radius > 0.0_dp .and. sys_geom%cell%active) then
            call error%set(ERROR_VALIDATION, "keywords.aimd.confinement_radius is for a cluster "// &
                           "in vacuum and this system is periodic. Drop one of the two.")
         else
            call check_ensemble(md, sys_geom, error)
         end if
      end associate

   end subroutine check_settings

   subroutine check_ensemble(md, sys_geom, error)
      !! Refuse a thermostat and barostat that cannot work, or not together
      type(aimd_keywords_t), intent(in) :: md
      type(system_geometry_t), intent(in) :: sys_geom
      type(error_t), intent(inout) :: error

      logical :: needs_heat

      needs_heat = md%thermostat == MD_THERMOSTAT_NOSE_HOOVER .or. &
                   md%barostat == MD_BAROSTAT_CRESCALE .or. md%barostat == MD_BAROSTAT_MTTK
      if (needs_heat .and. .not. (md%thermostat_temperature > 0.0_dp .and. &
                                  md%final_temperature > 0.0_dp)) then
         call error%set(ERROR_VALIDATION, "the nose-hoover thermostat and the crescale and mttk "// &
                        "barostats need a temperature above zero.")
      else if (md%thermostat == MD_THERMOSTAT_NOSE_HOOVER .and. md%chain_length < 1) then
         call error%set(ERROR_VALIDATION, "keywords.aimd.chain_length has to be at least 1.")
      else if (md%barostat == MD_BAROSTAT_UNKNOWN) then
         call error%set(ERROR_VALIDATION, "Unknown keywords.aimd.barostat. Use "// &
                        MD_BAROSTAT_NAMES//".")
      else if (md%barostat /= MD_BAROSTAT_NONE) then
         if (.not. sys_geom%cell%active) then
            call error%set(ERROR_VALIDATION, "keywords.aimd.barostat needs a periodic system: "// &
                           "a cluster in vacuum has no volume to change. Give the box in "// &
                           "molecules[0].cell, or drop the barostat.")
         else if (md%barostat_time <= 0.0_dp .or. md%compressibility <= 0.0_dp) then
            call error%set(ERROR_VALIDATION, "keywords.aimd.barostat_time and compressibility "// &
                           "have to be positive.")
         else if (md%barostat == MD_BAROSTAT_CRESCALE .and. &
                  md%thermostat == MD_THERMOSTAT_NONE) then
            call error%set(ERROR_VALIDATION, "the crescale barostat needs a thermostat. For "// &
                           "constant pressure without one (NPH) use mttk.")
         else if (md%barostat == MD_BAROSTAT_MTTK .and. .not. &
                  (md%thermostat == MD_THERMOSTAT_NONE .or. &
                   md%thermostat == MD_THERMOSTAT_NOSE_HOOVER)) then
            call error%set(ERROR_VALIDATION, "the mttk barostat goes with the nose-hoover "// &
                           "thermostat (NPT) or with none (NPH). With "// &
                           md_thermostat_to_string(md%thermostat)//" use crescale.")
         end if
      end if
   end subroutine check_ensemble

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

   pure function moves_rigidly(config) result(rigid)
      !! Whether the method's fragments have a fixed shape
      type(driver_config_t), intent(in) :: config
      logical :: rigid

      rigid = config%method_config%method_type == METHOD_TYPE_EFP2
   end function moves_rigidly

   subroutine prepare_state(config, sys_geom, state, run, error)
      !! The trajectory at its first step here: drawn, or read back
      type(driver_config_t), intent(in) :: config
      type(system_geometry_t), intent(in) :: sys_geom
      type(md_state_t), intent(inout) :: state
      type(trajectory_t), intent(inout) :: run
      type(error_t), intent(inout) :: error

      type(aimd_keywords_t) :: md

      md = config%aimd
      state%cell = sys_geom%cell
      allocate (state%masses, source=atomic_masses(sys_geom)*AMU_TO_AU)
      allocate (state%gradient(3, sys_geom%total_atoms), source=0.0_dp)

      if (allocated(md%restart)) then
         call read_md_restart(md%restart, sys_geom%element_numbers, state, run%reference, &
                              run%saved_conserved, error)
         if (error%has_error()) return
         ! The shapes of the first step, and not of the last one, so that a run
         ! continued has the same ones to the bit.
         if (moves_rigidly(config)) call take_shapes(sys_geom, state, run%reference%coordinates, error)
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
         run%reference%coordinates = sys_geom%coordinates
         run%reference%cell = sys_geom%cell
         if (moves_rigidly(config)) call take_shapes(sys_geom, state, sys_geom%coordinates, error)
         if (error%has_error()) return
         call state%random%seed(md%seed)
         call md_draw_velocities(state, md%initial_temperature)
      end if

      associate (summary => run%summary)
         summary%conserved_start = run%reference%conserved_start
         summary%first_step = state%step
         summary%timestep_fs = md%dt
         summary%ensemble = ensemble_name(md)
         summary%thermostat = md_thermostat_to_string(md%thermostat)
         summary%barostat = md_barostat_to_string(md%barostat)
      end associate
   end subroutine prepare_state

   subroutine take_shapes(sys_geom, state, coordinates, error)
      !! Make every fragment a rigid body, of the shape it has at `coordinates`
      type(system_geometry_t), intent(in) :: sys_geom
      type(md_state_t), intent(inout) :: state
      real(dp), intent(in) :: coordinates(:, :)   !! (3, n_atoms), Bohr
      type(error_t), intent(inout) :: error

      if (.not. (allocated(sys_geom%fragment_sizes) .and. allocated(sys_geom%fragment_atoms))) then
         call error%set(ERROR_VALIDATION, "dynamics of rigid fragments needs "// &
                        "molecules[0].fragments, which says what they are.")
         return
      end if
      call state%bodies%set(sys_geom%fragment_sizes, sys_geom%fragment_atoms, state%masses, &
                            coordinates, error)
   end subroutine take_shapes

   pure function ensemble_name(md) result(name)
      !! What is held constant. Said of Berendsen's too, which sample neither.
      type(aimd_keywords_t), intent(in) :: md
      character(len=:), allocatable :: name

      if (md%barostat == MD_BAROSTAT_NONE) then
         name = "NVE"
         if (md%thermostat /= MD_THERMOSTAT_NONE) name = "NVT"
      else
         name = "NPH"
         if (md%thermostat /= MD_THERMOSTAT_NONE) name = "NPT"
      end if
   end function ensemble_name

   pure function propagator_from(md) result(propagator)
      !! The deck's settings in atomic units
      type(aimd_keywords_t), intent(in) :: md
      type(md_propagator_t) :: propagator

      propagator%timestep = md%dt/AU_TIME_TO_FS
      propagator%thermostat = md%thermostat
      propagator%temperature = md%thermostat_temperature
      propagator%final_temperature = md%final_temperature
      propagator%ramp_steps = md%nsteps
      propagator%relaxation_time = md%relaxation_time/AU_TIME_TO_FS
      propagator%chain_length = md%chain_length
      propagator%barostat = md%barostat
      propagator%pressure = md%pressure*BAR_TO_AU
      propagator%barostat_time = md%barostat_time/AU_TIME_TO_FS
      propagator%compressibility = md%compressibility/BAR_TO_AU
   end function propagator_from

   subroutine propagate(engine, state, run, error)
      !! The trajectory itself. Rank 0 only, with the workers in `serve`.
      type(step_engine_t), intent(inout) :: engine
      type(md_state_t), intent(inout) :: state
      type(trajectory_t), intent(inout) :: run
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

      propagator = propagator_from(md)

      call report_settings(md, state, engine%sys_geom%element_numbers)

      ! One gradient before anything is opened for writing: it is where a
      ! method that has none says so.
      call start_gradient(engine, state, propagator, resumed, run, error)
      if (error%has_error()) return
      if (resumed) call warn_of_moved_ramp(md, propagator, state%step, run%reference%target_temperature)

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
         call take_steps(engine, state, propagator, run, unit, restart_path, error)
      end if
      call lindep_collect_end(lindep)
      call logger%info("  "//repeat("-", TABLE_WIDTH))
      call report_linear_dependence_tally(lindep, "dynamics steps")
      close (unit)

      call report_summary(state, run%summary)
      call logger%info("Trajectory written to "//trajectory_path)
      if (error%has_error()) return

      call write_md_json(md_output_path("_dynamics.json"), run%summary, state, &
                         engine%sys_geom%element_numbers, run%confinement_energy, error)
      if (error%has_error()) return
      call logger%info("Dynamics record written to "//md_output_path("_dynamics.json"))
      call logger%info("Restart file written to "//restart_path)

   end subroutine propagate

   subroutine take_steps(engine, state, propagator, run, unit, restart_path, error)
      !! Step to the end of the trajectory, writing as it goes
      !!
      !! A step whose gradient fails is taken back: `state` is returned as it
      !! was before the step, and is what the restart file then holds. That
      !! takes a gradient that returns: a fragment whose SCF fails ends the
      !! program inside the fragment code instead. A step after which the terms
      !! cannot be chosen again is taken back too.
      ! TODO(mqc): so a fragmented run loses the steps since its last restart
      ! file. The expansions would have to return the failure on every rank.
      type(step_engine_t), intent(inout) :: engine
      type(md_state_t), intent(inout) :: state
      type(md_propagator_t), intent(in) :: propagator
      type(trajectory_t), intent(inout) :: run
      integer, intent(in) :: unit    !! The trajectory, open for writing
      character(len=*), intent(in) :: restart_path
      type(error_t), intent(inout) :: error

      type(md_state_t) :: before
      type(timer_type) :: clock
      real(dp) :: qc_time
      logical :: last, warned, warned_of_copy

      warned = .false.
      warned_of_copy = .false.
      qc_time = 0.0_dp
      associate (md => engine%config%aimd, elements => engine%sys_geom%element_numbers)
         do while (state%step < md%nsteps)
            before = state
            call md_first_half(state, propagator)
            call clock%start()
            call evaluate(engine, state, run%confinement_energy, error)
            qc_time = qc_time + clock%get_elapsed_time()
            if (error%has_error()) then
               state = before
               call save_last_step(restart_path, state, elements, run%reference)
               return
            end if
            call md_second_half(state, propagator)
            last = state%step == md%nsteps
            ! After the last step too: the run may be continued, and has to go
            ! on from the terms an uninterrupted one would have.
            if (md%refresh_terms > 0) then
               if (modulo(state%step, md%refresh_terms) == 0) then
                  call refresh_terms(engine, state, run, error)
                  if (error%has_error() .and. last) then
                     ! The trajectory is whole, and only its continuation is not.
                     call logger%warning("  The fragments could not be chosen again after the "// &
                                         "last step, and are the")
                     call logger%warning("  earlier ones in the restart file: "//error%get_message())
                     call error%clear()
                  else if (error%has_error()) then
                     state = before
                     call save_last_step(restart_path, state, elements, run%reference)
                     return
                  end if
                  warned = .false.
               end if
            end if
            if (md%thermostat /= MD_THERMOSTAT_NONE) then
               run%reference%target_temperature = target_temperature(propagator, state%step - 1)
            end if
            call run%summary%sample(state)

            if (last .or. modulo(state%step, md%output_frequency) == 0) then
               call write_md_frame(unit, state, elements, error)
               if (error%has_error()) return
               call report_step(state, qc_time)
               qc_time = 0.0_dp
               if (.not. warned) call warn_of_new_pairs(engine, warned)
               if (.not. warned_of_copy) call warn_of_second_copy(engine, warned_of_copy)
            end if
            ! After the frame, so the file never names a step the trajectory
            ! has not reached.
            if (last .or. modulo(state%step, md%restart_frequency) == 0) then
               call write_md_restart(restart_path, state, elements, run%reference, error)
               if (error%has_error()) return
            end if
         end do
      end associate

   end subroutine take_steps

   subroutine save_last_step(path, state, element_numbers, reference)
      !! Write the restart file of a run that is about to stop on an error
      character(len=*), intent(in) :: path
      type(md_state_t), intent(in) :: state   !! As it was after the last good step
      integer, intent(in) :: element_numbers(:)
      type(md_reference_t), intent(in) :: reference

      type(error_t) :: restart_error

      call write_md_restart(path, state, element_numbers, reference, restart_error)
      if (restart_error%has_error()) return
      call logger%error("  The last complete step, "//to_char(state%step)// &
                        ", was saved to "//path)
   end subroutine save_last_step

   subroutine refresh_terms(engine, state, run, error)
      !! Choose the expansion's terms again where the atoms now are
      !!
      !! The energy jumps by the interactions gained and lost. The jump is booked
      !! as work, so the conserved energy still measures the integration alone;
      !! its size says what the cutoff leaves out.
      type(step_engine_t), intent(inout) :: engine
      type(md_state_t), intent(inout) :: state
      type(trajectory_t), intent(inout) :: run
      type(error_t), intent(inout) :: error

      real(dp) :: before, wall

      call engine%freeze_terms(.true., error, quiet=.true.)
      if (error%has_error()) return
      before = state%potential
      call evaluate(engine, state, wall, error)
      if (error%has_error()) return
      run%confinement_energy = wall
      state%surface_work = state%surface_work + state%potential - before
      run%reference%coordinates = state%coordinates
      run%reference%cell = state%cell
   end subroutine refresh_terms

   subroutine start_gradient(engine, state, propagator, resumed, run, error)
      !! The gradient the first step leaves from
      type(step_engine_t), intent(inout) :: engine
      type(md_state_t), intent(inout) :: state
      type(md_propagator_t), intent(in) :: propagator
      logical, intent(in) :: resumed   !! `state` came from a restart file
      type(trajectory_t), intent(inout) :: run
      type(error_t), intent(inout) :: error

      real(dp) :: saved_potential

      saved_potential = state%potential
      call evaluate(engine, state, run%confinement_energy, error)
      if (error%has_error()) return
      if (propagator%barostat /= MD_BAROSTAT_NONE .and. .not. state%has_virial) then
         call error%set(ERROR_VALIDATION, "this calculation returned no virial, and a barostat "// &
                        "needs the pressure.")
         return
      end if
      call md_prepare(state, propagator)

      if (.not. resumed) then
         run%reference%conserved_start = md_conserved_energy(state)
         run%summary%conserved_start = run%reference%conserved_start
      else if (abs(md_conserved_energy(state) - run%saved_conserved) > RESTART_ENERGY_TOLERANCE) then
         ! Legitimate -- equilibrate with one method, sample with another --
         ! but then the energy it began with is no longer a reference.
         call logger%warning("  The restart file's energy is not this deck's at the same "// &
                             "geometry: the")
         call logger%warning("  method, the list of fragments, or the ensemble has changed. "// &
                             "The conserved")
         call logger%warning("  energy is measured from here.")
         run%reference%conserved_start = md_conserved_energy(state)
         run%summary%conserved_start = run%reference%conserved_start
      else
         ! The saved value, so that rounding in the SCF does not make a
         ! continued trajectory differ from an uninterrupted one.
         state%potential = saved_potential
      end if
   end subroutine start_gradient

   subroutine evaluate(engine, state, confinement_energy, error)
      !! Energy and gradient at `state%coordinates`, the wall's included
      type(step_engine_t), intent(inout) :: engine
      type(md_state_t), intent(inout) :: state
      real(dp), intent(out) :: confinement_energy
      type(error_t), intent(inout) :: error

      type(calculation_result_t) :: result

      confinement_energy = 0.0_dp
      call engine%compute(CALC_TYPE_GRADIENT, state%coordinates, result, quiet=.true., &
                          cell=state%cell)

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
      state%has_virial = state%cell%active .and. result%has_sigma
      if (state%has_virial) state%virial = result%sigma

      associate (md => engine%config%aimd)
         if (md%confinement_radius <= 0.0_dp) return
         call add_confinement(state%coordinates, state%masses, &
                              md%confinement_radius*ANGSTROM_TO_BOHR, &
                              md%confinement_force_constant/HARTREE_TO_KCALMOL*BOHR_TO_ANGSTROM**2, &
                              confinement_energy, state%gradient)
         state%potential = state%potential + confinement_energy
      end associate
   end subroutine evaluate

   subroutine warn_of_new_pairs(engine, warned)
      !! Say so, once, when the frozen term list has gone stale
      type(step_engine_t), intent(in) :: engine
      logical, intent(inout) :: warned

      integer :: n_new

      n_new = engine%count_new_pairs()
      if (n_new == 0) return
      if (engine%sys_geom%cell%active) then
         call logger%warning("  "//to_char(n_new)//" fragment pair(s) are inside the cutoff in "// &
                             "a place the list of")
         call logger%warning("  fragments does not have, and their interaction there is not in "// &
                             "the energy.")
         call logger%warning("  Set keywords.aimd.refresh_terms to choose the list again as the "// &
                             "run goes.")
      else
         call logger%warning("  "//to_char(n_new)//" fragment pair(s) screened out at the start "// &
                             "are now inside the cutoff,")
         call logger%warning("  and their interaction is not in the energy. Use a longer cutoff, "// &
                             "or none,")
         call logger%warning("  or set keywords.aimd.refresh_terms.")
      end if
      warned = .true.
   end subroutine warn_of_new_pairs

   subroutine warn_of_second_copy(engine, warned)
      !! Say so, once, when a fragment has come to reach two copies of another
      !!
      !! What was refused at the start can still happen on the way: the fragments
      !! move, and a barostat shrinks the cell.
      type(step_engine_t), intent(in) :: engine
      logical, intent(inout) :: warned

      type(error_t) :: misfit

      if (.not. engine%sys_geom%cell%active .or. engine%config%nlevel < 2) return
      if (.not. allocated(engine%config%fragment_cutoffs)) return
      call check_single_copies(engine%sys_geom, engine%config%fragment_cutoffs(2), misfit)
      if (.not. misfit%has_error()) return
      call logger%warning("  The cell has become too small for the dimer cutoff, and part of "// &
                          "the interaction is")
      call logger%warning("  not in the energy: "//misfit%get_message())
      warned = .true.
   end subroutine warn_of_second_copy

   subroutine warn_of_moved_ramp(md, propagator, step, earlier)
      !! Say so when this deck's ramp does not pass where the last run left it
      !!
      !! A ramp is spread over all the steps, so asking for more of them moves it.
      type(aimd_keywords_t), intent(in) :: md
      type(md_propagator_t), intent(in) :: propagator
      integer, intent(in) :: step          !! The restart file's
      real(dp), intent(in) :: earlier
         !! The target the step before it had, Kelvin. Negative without a thermostat.

      character(len=LINE_LEN) :: line
      real(dp) :: here

      if (md%thermostat == MD_THERMOSTAT_NONE .or. earlier < 0.0_dp) return
      if (md%final_temperature == md%thermostat_temperature) return
      here = target_temperature(propagator, step - 1)
      if (abs(here - earlier) <= RAMP_TOLERANCE) return
      write (line, "(a,f8.2,a,f8.2,a)") "  The thermostat was at", earlier, &
         " K when the restart file was written, and this deck's ramp is at", here, " K there."
      call logger%warning(trim(line))
      call logger%warning("  It runs from step 0 to keywords.aimd.steps. To hold a temperature, "// &
                          "give it as")
      call logger%warning("  thermostat_temperature and leave out thermostat_final_temperature.")
   end subroutine warn_of_moved_ramp

   subroutine report_settings(md, state, element_numbers)
      !! What is about to run, and a timestep unlikely to work
      type(aimd_keywords_t), intent(in) :: md
      type(md_state_t), intent(in) :: state
      integer, intent(in) :: element_numbers(:)

      character(len=LINE_LEN) :: line

      call logger%info(" ")
      if (state%bodies%n > 0) then
         call logger%info("Molecular dynamics of rigid fragments")
         call logger%info("  "//to_char(state%bodies%n)//" fragments, "// &
                          to_char(md_state_freedom(state))//" degrees of freedom")
      else
         call logger%info("Born-Oppenheimer molecular dynamics")
      end if
      write (line, "(a,f8.3,a,i0)") "  Timestep:", md%dt, " fs, to step ", md%nsteps
      call logger%info(trim(line))
      if (allocated(md%restart)) then
         call logger%info("  Continuing from step "//to_char(state%step)//" of "//md%restart)
      else
         write (line, "(a,f8.2,a,i0)") "  Starting temperature:", md%initial_temperature, &
            " K, seed ", md%seed
         call logger%info(trim(line))
      end if
      call logger%info("  Ensemble: "//ensemble_name(md))
      if (md%thermostat /= MD_THERMOSTAT_NONE) then
         write (line, "(3a,f8.2,a,f9.2,a)") "  Thermostat: ", &
            md_thermostat_to_string(md%thermostat), " at", &
            md%thermostat_temperature, " K, relaxation time", md%relaxation_time, " fs"
         call logger%info(trim(line))
         if (md%final_temperature /= md%thermostat_temperature) then
            write (line, "(a,f8.2,a,i0)") "    changing linearly to", md%final_temperature, &
               " K at step ", md%nsteps
            call logger%info(trim(line))
         end if
      end if
      if (state%cell%active) then
         write (line, "(a,f14.3,a)") "  Periodic cell of", &
            state%cell%volume()*BOHR_TO_ANGSTROM**3, " Angstrom^3"
         call logger%info(trim(line))
      end if
      if (md%barostat /= MD_BAROSTAT_NONE) then
         write (line, "(3a,f12.3,a,f9.2,a)") "  Barostat: ", md_barostat_to_string(md%barostat), &
            " at", md%pressure, " bar, relaxation time", md%barostat_time, " fs"
         call logger%info(trim(line))
      end if
      if (md%confinement_radius > 0.0_dp) then
         write (line, "(a,f8.3,a,f8.3,a)") "  Confined to", md%confinement_radius, &
            " Angstrom of the centre of mass,", md%confinement_force_constant, " kcal/mol/Angstrom^2"
         call logger%info(trim(line))
      end if
      if (md%refresh_terms > 0) then
         call logger%info("  Fragments chosen again every "//to_char(md%refresh_terms)//" steps")
      end if
      if (md%thermostat == MD_THERMOSTAT_BERENDSEN .or. md%barostat == MD_BAROSTAT_BERENDSEN) then
         call logger%warning("  Berendsen coupling equilibrates and does not sample: its "// &
                             "fluctuations are")
         call logger%warning("  too small. Average over a run with another thermostat and "// &
                             "barostat.")
      end if
      if ((md%thermostat == MD_THERMOSTAT_NOSE_HOOVER .and. &
           md%relaxation_time < LEAST_STEPS_PER_PERIOD*md%dt) .or. &
          (md%barostat == MD_BAROSTAT_MTTK .and. &
           md%barostat_time < LEAST_STEPS_PER_PERIOD*md%dt)) then
         call logger%warning("  A nose-hoover or mttk relaxation time under 10 steps is too "// &
                             "short to integrate.")
      end if

      if (state%bodies%n > 0) then
         if (md%dt > RIGID_TIMESTEP_FS) then
            call logger%warning("  A timestep above 2 fs is long for rigid molecules. "// &
                                "Watch the conserved energy.")
         end if
      else if (md%dt > HYDROGEN_TIMESTEP_FS .and. any(element_numbers == 1)) then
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
      if (.not. (state%cell%active .and. state%has_virial)) return
      write (line, "(8x,a,f14.2,a,f14.3,a)") "   pressure", md_pressure(state)/BAR_TO_AU, &
         " bar, volume", state%cell%volume()*BOHR_TO_ANGSTROM**3, " Angstrom^3"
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
      if (state%cell%active) then
         write (line, "(a,f14.3,a,f12.3,a)") "  Mean volume:", summary%mean_volume(), &
            " Angstrom^3, standard deviation", summary%volume_deviation(), " Angstrom^3"
         call logger%info(trim(line))
      end if
      if (state%has_virial) then
         write (line, "(a,f14.2,a)") "  Mean pressure:", summary%mean_pressure(), " bar"
         call logger%info(trim(line))
      end if
      write (line, "(a,es10.3,a,es10.3,a)") "  Conserved energy moved by at most ", &
         summary%largest_deviation, " Hartree, ", &
         summary%largest_deviation*HARTREE_TO_KCALMOL/real(size(state%masses), dp), &
         " kcal/mol per atom"
      call logger%info(trim(line))
   end subroutine report_summary

end module mqc_molecular_dynamics
