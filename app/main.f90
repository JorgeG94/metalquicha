!! Main program for metalquicha quantum chemistry calculations
!!
!! Input format: JSON
!!
!! Usage: metalquicha input_file.json
program main
   !! Orchestrates MPI initialization, input parsing, geometry loading,
   !! and dispatches to appropriate calculation routines (fragmented or unfragmented).
   use pic_logger, only: logger => global_logger, info_level
   use pic_io, only: to_char
   use pic_mpi_lib, only: pic_mpi_init, comm_world, pic_mpi_finalize
   use mqc_abort, only: abort_run
   use mqc_resources, only: resources_t
   use mqc_driver, only: run_calculation, run_multi_molecule_calculations
   use mqc_geometry_optimizer, only: run_geometry_optimization
   use mqc_calc_types, only: CALC_TYPE_OPTIMIZE, CALC_TYPE_CONFORMERS, CALC_TYPE_DYNAMICS, &
                             CALC_TYPE_COMPOSITE
   use mqc_composite_driver, only: run_composite
   use mqc_molecular_dynamics, only: run_molecular_dynamics
   use mqc_crest_driver, only: run_conformer_search
   use mqc_physical_fragment, only: system_geometry_t
   use mqc_config_types, only: mqc_config_t
   use mqc_json_config_reader, only: read_json_config_file
   use mqc_config_adapter, only: check_periodic_support, driver_config_t, config_to_driver, &
                                 config_to_system_geometry, get_logger_level, &
                                 functional_ignored_warning
   use mqc_io_helpers, only: set_output_json_filename, ends_with
   use mqc_logo, only: print_logo
   use mqc_acknowledgements, only: print_acknowledgement
   use mqc_version, only: print_version
   use pic_timer, only: timer_type
   use mqc_error, only: error_t
   use mqc_memory, only: set_memory_budget, set_memory_sharers
   use pic_types, only: dp
   use pic_knowledge, only: get_knowledge
   implicit none

   type(timer_type) :: my_timer      !! Execution timing
   type(resources_t) :: resources    !! Resources container (MPI comms, etc.)
   type(driver_config_t) :: config   !! Driver configuration
   type(mqc_config_t) :: mqc_config  !! Parsed input deck
   type(system_geometry_t) :: sys_geom  !! Loaded molecular system
   type(error_t) :: error            !! Error handling
   integer :: stat                   !! Status code for file I/O
   character(len=:), allocatable :: errmsg  !! Error messages for file I/O
   character(len=256) :: input_file  !! Input file name
   character(len=64) :: memory_text  !! The deck's memory budget, for the log
   character(len=:), allocatable :: ignored_text  !! A setting the deck names and the method drops

   ! Initialize MPI
   ! pic-mpi will call mpi_init_thread when needed
   call pic_mpi_init()

   ! Create communicators
   resources%mpi_comms%world_comm = comm_world()
   resources%mpi_comms%node_comm = resources%mpi_comms%world_comm%split()
   ! Every rank on a node plans its memory against the same free figure.
   call set_memory_sharers(resources%mpi_comms%node_comm%size())

   if (resources%mpi_comms%world_comm%rank() == 0) then
      call print_logo()
      call my_timer%start()
   end if

   ! Parse command line arguments
   if (command_argument_count() == 0) then
      if (resources%mpi_comms%world_comm%rank() == 0) then
         call logger%error("No input file specified. Usage: mqc input_file.json")
      end if
      call abort_run(resources%mpi_comms%world_comm, 1)
   else if (command_argument_count() == 1) then
      call get_command_argument(1, input_file, status=stat)
      if (stat /= 0) then
         if (resources%mpi_comms%world_comm%rank() == 0) then
            call logger%error("Error reading command line argument")
         end if
         call abort_run(resources%mpi_comms%world_comm, 1)
      end if
      input_file = trim(input_file)

      if (input_file == "--version") then
         if (resources%mpi_comms%world_comm%rank() == 0) then
            call print_version()
         end if
         call resources%mpi_comms%world_comm%finalize()
         call resources%mpi_comms%node_comm%finalize()
         call pic_mpi_finalize()
         stop
      end if

      call set_output_json_filename(input_file)
      ! Validate file extension
      if (.not. ends_with(input_file, ".json")) then
         if (resources%mpi_comms%world_comm%rank() == 0) then
            call logger%error("Invalid input file extension. Expected .json")
         end if
         call abort_run(resources%mpi_comms%world_comm, 1)
      end if
   else
      if (resources%mpi_comms%world_comm%rank() == 0) then
         call logger%error("Too many arguments. Usage: metalquicha [input_file.json]")
      end if
      call abort_run(resources%mpi_comms%world_comm, 1)
   end if

   ! Parse the input file
   if (resources%mpi_comms%world_comm%rank() == 0) then
      call logger%info("Reading input file: "//trim(input_file))
   end if

   call read_json_config_file(input_file, mqc_config, error)
   if (error%has_error()) then
      if (resources%mpi_comms%world_comm%rank() == 0) then
         call logger%error("Error reading input file: "//error%get_message())
      end if
      call abort_run(resources%mpi_comms%world_comm, 1)
   end if

   ! Configure logger
   if (allocated(mqc_config%log_level)) then
      call logger%configure(get_logger_level(mqc_config%log_level))
      if (resources%mpi_comms%world_comm%rank() == 0) then
         call logger%info("Logger verbosity set to: "//trim(mqc_config%log_level))
      end if
   end if

   ! The memory this run may plan on. Set once, here, and read by whichever
   ! decision trades memory for time; absent, each of those asks the machine.
   if (mqc_config%memory_gb > 0.0_dp) then
      call set_memory_budget(mqc_config%memory_gb)
      if (resources%mpi_comms%world_comm%rank() == 0) then
         write (memory_text, "(A,F0.1,A)") "Memory budget set to ", mqc_config%memory_gb, " GB"
         call logger%info(trim(memory_text))
      end if
   end if

   ! Said once, here, because the logger is not rank-aware and `config_to_driver`
   ! runs on every rank (and once per molecule).
   if (resources%mpi_comms%world_comm%rank() == 0) then
      ignored_text = functional_ignored_warning(mqc_config)
      if (len(ignored_text) > 0) call logger%warning(ignored_text)
   end if

   ! Name the library that is about to do the work, before it does any of it.
   ! Here rather than beside the calculation because a fragmented run makes
   ! thousands of them and the credit is owed once, to one rank's output.
   if (resources%mpi_comms%world_comm%rank() == 0) then
      call print_acknowledgement(mqc_config%method, mqc_config%backend)
   end if

   ! Handle single vs multiple molecules
   if (mqc_config%nmol == 0) then
      ! Single molecule mode (backward compatible)
      call config_to_driver(mqc_config, config, &
                            node_rank=resources%mpi_comms%node_comm%rank(), &
                            error=error)
      if (error%has_error()) then
         if (resources%mpi_comms%world_comm%rank() == 0) then
            call logger%error("Error reading settings: "//error%get_message())
         end if
         call abort_run(resources%mpi_comms%world_comm, 1)
      end if
      call config_to_system_geometry(mqc_config, sys_geom, error)
      if (error%has_error()) then
         if (resources%mpi_comms%world_comm%rank() == 0) then
            call logger%error("Error converting geometry: "//error%get_message())
         end if
         call abort_run(resources%mpi_comms%world_comm, 1)
      end if
      ! Here as well as in `run_calculation`, which an optimization or a
      ! conformer search calls under another driver's name.
      call check_periodic_support(config, sys_geom, mqc_config%bonds, error)
      if (error%has_error()) then
         if (resources%mpi_comms%world_comm%rank() == 0) call logger%error(error%get_message())
         call abort_run(resources%mpi_comms%world_comm, 1)
      end if

      ! An optimization is a loop over calculations rather than one of them, so
      ! it dispatches here rather than inside `run_calculation` -- which it
      ! calls, and which therefore cannot call it.
      if (config%calc_type == CALC_TYPE_OPTIMIZE) then
         call run_geometry_optimization(resources, config, sys_geom, mqc_config%bonds, error)
         if (error%has_error()) then
            if (resources%mpi_comms%world_comm%rank() == 0) then
               call logger%error("Geometry optimization failed: "//error%get_message())
            end if
            call abort_run(resources%mpi_comms%world_comm, 1)
         end if
      else if (config%calc_type == CALC_TYPE_DYNAMICS) then
         call run_molecular_dynamics(resources, config, sys_geom, mqc_config%bonds, error)
         if (error%has_error()) then
            if (resources%mpi_comms%world_comm%rank() == 0) then
               call logger%error("Molecular dynamics failed: "//error%get_message())
            end if
            call abort_run(resources%mpi_comms%world_comm, 1)
         end if
      else if (config%calc_type == CALC_TYPE_COMPOSITE) then
         call run_composite(resources, config, sys_geom, mqc_config%bonds, error)
         if (error%has_error()) then
            if (resources%mpi_comms%world_comm%rank() == 0) then
               call logger%error("Composite calculation failed: "//error%get_message())
            end if
            call abort_run(resources%mpi_comms%world_comm, 1)
         end if
      else if (config%calc_type == CALC_TYPE_CONFORMERS) then
         ! A conformer search is a sampling run wrapped around tens of
         ! thousands of calculations, so like an optimization it dispatches
         ! here rather than inside `run_calculation`.
         call run_conformer_search(resources, config, sys_geom, error)
         if (error%has_error()) then
            if (resources%mpi_comms%world_comm%rank() == 0) then
               call logger%error("Conformer sampling failed: "//error%get_message())
            end if
            call abort_run(resources%mpi_comms%world_comm, 1)
         end if
      else
         ! One molecule taken whole runs on rank 0. For the method chosen
         ! because the molecule is large, idle ranks are said and not hidden.
         if (config%method_config%corr%local%enabled .and. &
             resources%mpi_comms%world_comm%size() > 1) then
            if (resources%mpi_comms%world_comm%rank() == 0) then
               call logger%error("DLPNO-MP2 (keywords.correlation.local) does not share its "// &
                                 "pairs between MPI ranks. Run one rank, with threads.")
            end if
            call abort_run(resources%mpi_comms%world_comm, 1)
         end if
         ! TODO(mqc): `run_calculation` hands back no status, so a refusal
         ! inside it -- an unsupported method, a partition the backend will not
         ! answer for -- is logged and then exits 0. A script driving mqc
         ! cannot tell a refusal from a converged run by exit code alone; the
         ! optimizer and conformer branches above do abort non-zero.
         call run_calculation(resources, config, sys_geom, mqc_config%bonds)
      end if
      call sys_geom%destroy()
   else
      ! Multi-molecule mode: loop over all molecules
      call run_multi_molecule_calculations(resources, mqc_config)
   end if

   if (resources%mpi_comms%world_comm%rank() == 0) then
      call get_knowledge()
      call my_timer%stop()
      call logger%info("Total processing time: "//to_char(my_timer%get_elapsed_time())//" s")
   end if

   call mqc_config%destroy()
   call resources%mpi_comms%world_comm%finalize()
   call resources%mpi_comms%node_comm%finalize()
   call pic_mpi_finalize()

end program main
