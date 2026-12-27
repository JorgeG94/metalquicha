!! One calculation after another on a moving geometry, across every rank
module mqc_step_engine
   !! What a geometry optimization and a molecular dynamics run have in common:
   !! rank 0 decides where the atoms go, and every rank computes there.
   !!
   !! **MPI shape.** Rank 0 calls `compute`; the other ranks sit in `serve`
   !! until `stop_workers`. Steps are never recomputed per rank -- two ranks
   !! that disagreed in the last bits of a coordinate would build different
   !! fragments and the job would hang rather than fail.
   !!
   !! The command broadcast ahead of each geometry is the calculation type
   !! itself, so the two sides cannot disagree about what is being computed.
   use pic_types, only: dp, int32, int64
   use pic_mpi_lib, only: comm_t, bcast
   use pic_logger, only: logger => global_logger, warning_level, large_info_level
   use pic_io, only: to_char
   use mqc_calc_types, only: CALC_TYPE_UNKNOWN
   use mqc_config_adapter, only: driver_config_t
   use mqc_config_types, only: bond_t
   use mqc_frag_utils, only: generate_mbe_term_list
   use mqc_error, only: error_t
   use mqc_periodic_cell, only: periodic_cell_t
   use mqc_periodic_images, only: freeze_images, check_periodic_terms, check_whole_monomers
   use mqc_physical_fragment, only: system_geometry_t, nearest_monomer_image
   use mqc_resources, only: resources_t
   use mqc_result_types, only: calculation_result_t
   use mqc_terco_bridge, only: release_terco_efp
   implicit none
   private

   public :: step_engine_t

   integer(int32), parameter :: COMMAND_STOP = CALC_TYPE_UNKNOWN
      !! No calculation has this type, so it is free to mean "leave `serve`"

   type :: step_engine_t
      !! The system being moved, and what every step of it is computed with
      type(resources_t) :: resources
      type(driver_config_t) :: config
      type(system_geometry_t) :: sys_geom
         !! The geometry last computed. `compute` overwrites its coordinates.
      type(bond_t), allocatable :: bonds(:)
      integer, allocatable :: terms(:, :)
         !! (n_terms, nlevel) MBE term list, 1-based monomers, zero-padded.
         !! Rank 0 only, and only once `freeze_terms` has chosen one.
      integer(int64) :: n_terms = 0
      logical :: terms_frozen = .false.
      logical, private :: images_sent = .true.
         !! False on rank 0 while the workers lack its frozen periodic images
   contains
      procedure :: begin => engine_begin
      procedure :: finish => engine_finish
      procedure :: freeze_terms => engine_freeze_terms
      procedure :: count_new_pairs => engine_count_new_pairs
      procedure :: compute => engine_compute
      procedure :: serve => engine_serve
      procedure :: stop_workers => engine_stop_workers
      procedure, private :: run_step => engine_run_step
   end type step_engine_t

contains

   subroutine engine_begin(this, resources, config, sys_geom, bonds)
      !! Take a copy of everything a step needs. Every rank calls this.
      class(step_engine_t), intent(inout) :: this
      type(resources_t), intent(in) :: resources
      type(driver_config_t), intent(in) :: config
      type(system_geometry_t), intent(in) :: sys_geom
      type(bond_t), intent(in), optional :: bonds(:)

      call this%finish()
      this%resources = resources
      this%config = config
      this%sys_geom = sys_geom
      if (present(bonds)) allocate (this%bonds, source=bonds)

   end subroutine engine_begin

   subroutine engine_finish(this)
      !! Let go of the system, so the next run starts clean
      class(step_engine_t), intent(inout) :: this

      if (allocated(this%bonds)) deallocate (this%bonds)
      if (allocated(this%terms)) deallocate (this%terms)
      this%n_terms = 0_int64
      this%terms_frozen = .false.
      this%images_sent = .true.
      call this%sys_geom%destroy()
      ! What terco kept from one step to the next
      call release_terco_efp()

   end subroutine engine_finish

   subroutine engine_freeze_terms(this, wanted, error, quiet)
      !! Choose the MBE term list once, here, and keep it for the whole run
      !!
      !! Screening a fragmented run's term list at every geometry lets a dimer
      !! cross the cutoff between two steps, and the energy then jumps by that
      !! dimer's whole interaction. An optimizer reads the jump as real and
      !! stalls or converges to a point that is not a stationary point of
      !! anything; dynamics gains or loses energy at every crossing.
      !!
      !! Generating the list once and passing it to every step through
      !! `supplied_terms`, which `run_calculation` does not re-screen, makes
      !! the energy a smooth function of the coordinates again. The cost is
      !! that a term screened out at the start stays out even if the molecules
      !! later approach; `count_new_pairs` is how a caller finds out.
      !!
      !! Rank 0 only. Plain MBE only: GMBE derives its PIE terms from
      !! overlapping primaries rather than from a supplied list, so there is
      !! nothing to freeze and a warning is logged instead.
      !!
      !! In a periodic system the copy of each monomer that stands beside another
      !! is frozen with the list. `error` is set only there, for a cell the terms
      !! do not fit in; without it such a cell is left to `run_calculation`.
      class(step_engine_t), intent(inout) :: this
      logical, intent(in) :: wanted   !! The deck's `freeze_terms`
      type(error_t), intent(inout), optional :: error
      logical, intent(in), optional :: quiet
         !! Leave the screening's account out of the log. Default false.

      integer, allocatable :: polymers(:, :)
      integer(int64) :: n_generated
      integer :: saved_level
      logical :: screened

      this%terms_frozen = .false.
      this%n_terms = 0_int64
      if (allocated(this%terms)) deallocate (this%terms)
      if (allocated(this%sys_geom%monomer_images)) deallocate (this%sys_geom%monomer_images)

      if (this%config%nlevel <= 0) return
      screened = allocated(this%config%fragment_cutoffs)

      if (this%config%allow_overlapping_fragments) then
         if (screened) then
            call logger%warning(" ")
            call logger%warning("GMBE term lists cannot be frozen, and screening is active.")
            call logger%warning("  The intersection terms are rederived at every step, so a")
            call logger%warning("  fragment crossing a cutoff changes the energy expression")
            call logger%warning("  mid-run. Remove the cutoffs if this misbehaves.")
            call logger%warning(" ")
         end if
         return
      end if

      if (.not. wanted) then
         if (screened) then
            call logger%warning(" ")
            call logger%warning("freeze_terms is off and distance screening is active.")
            call logger%warning("  The term list will be rebuilt at every geometry, which puts")
            call logger%warning("  steps in the energy that are not on the surface.")
            call logger%warning(" ")
         end if
         return
      end if

      ! The same call the driver makes, so the frozen list is the list this run
      ! would have used anyway.
      saved_level = logger%log_level
      if (present(quiet)) then
         if (quiet) call logger%configure(level=min(saved_level, int(warning_level)))
      end if
      call generate_mbe_term_list(this%sys_geom, this%config, this%config%nlevel, &
                                  polymers, n_generated)
      call logger%configure(level=saved_level)

      if (n_generated <= 0) return

      if (this%sys_geom%cell%active) then
         if (present(error)) then
            if (this%config%nlevel >= 2) then
               call check_periodic_terms(polymers, n_generated, this%sys_geom, &
                                         this%config%fragment_cutoffs(2), error)
            else
               call check_whole_monomers(this%sys_geom, error)
            end if
            if (error%has_error()) return
         end if
         call freeze_images(this%sys_geom)
         this%images_sent = .false.
      end if

      ! `nlevel` columns hold every row of a list without counterpoise. A
      ! counterpoise row can be wider -- a full-cluster-basis row ghosts the
      ! whole system -- and would be cut here, then rejected by
      ! `validate_terms`. None arrives: every caller needs derivatives, which
      ! `check_counterpoise_support` refuses under counterpoise.
      allocate (this%terms(n_generated, this%config%nlevel))
      this%terms = polymers(1:n_generated, 1:this%config%nlevel)
      this%n_terms = n_generated
      this%terms_frozen = .true.

      call logger%large_info("  Term list frozen at this geometry: "// &
                             to_char(this%n_terms)//" terms")
      if (screened) then
         call logger%large_info("    (distance screening applied once, not per step)")
      end if

   end subroutine engine_freeze_terms

   function engine_count_new_pairs(this) result(n_new)
      !! Dimers inside the cutoffs now that the frozen list left out
      !!
      !! Dimers only: a trimer that has since come inside its own cutoff, with
      !! its three dimers already in the list, is not counted. Zero when
      !! nothing is frozen or nothing is screened. Rank 0 only.
      class(step_engine_t), intent(in) :: this
      integer :: n_new

      integer, allocatable :: polymers(:, :)
      logical, allocatable :: kept(:, :)
      integer(int64) :: n_generated, i
      integer :: saved_level, a, b
      integer :: image(3)
      real(dp) :: distance

      n_new = 0
      if (.not. this%terms_frozen) return
      if (this%config%nlevel < 2) return
      if (.not. allocated(this%config%fragment_cutoffs)) return

      allocate (kept(this%sys_geom%n_monomers, this%sys_geom%n_monomers), source=.false.)
      do i = 1_int64, this%n_terms
         if (count(this%terms(i, :) /= 0) /= 2) cycle
         a = minval(this%terms(i, 1:2))
         b = maxval(this%terms(i, 1:2))
         kept(a, b) = .true.
      end do

      saved_level = logger%log_level
      call logger%configure(level=min(saved_level, int(warning_level)))
      call generate_mbe_term_list(this%sys_geom, this%config, 2, polymers, n_generated)
      call logger%configure(level=saved_level)

      do i = 1_int64, n_generated
         if (count(polymers(i, :) /= 0) /= 2) cycle
         a = minval(polymers(i, 1:2))
         b = maxval(polymers(i, 1:2))
         if (.not. kept(a, b)) then
            n_new = n_new + 1
         else if (allocated(this%sys_geom%monomer_images)) then
            ! The pair is there, but with a copy that is no longer the nearest.
            call nearest_monomer_image(this%sys_geom, a, b, image, distance)
            if (any(image /= this%sys_geom%monomer_images(:, b, a))) n_new = n_new + 1
         end if
      end do

   end function engine_count_new_pairs

   subroutine engine_compute(this, calc_type, coords, result, quiet, write_output, cell)
      !! Bring every rank to a geometry and compute there. Rank 0 only.
      !!
      !! Collective with the workers' `serve`, which must be running.
      class(step_engine_t), intent(inout) :: this
      integer(int32), intent(in) :: calc_type   !! One of `CALC_TYPE_*`
      real(dp), intent(in) :: coords(:, :)      !! (3, n_atoms), Bohr
      type(calculation_result_t), intent(out) :: result
      logical, intent(in) :: quiet
         !! Drop the single-point report the calculation ends with, keeping its
         !! warnings. A deck at `large_info` or above sees it regardless.
      logical, intent(in), optional :: write_output
         !! Write `output_<name>.json`. Default false.
      type(periodic_cell_t), intent(in), optional :: cell
         !! The cell, where it changes size. Default: as it was.

      integer(int32) :: command

      command = calc_type
      call bcast(this%resources%mpi_comms%world_comm, command, 1_int32, 0_int32)

      this%sys_geom%coordinates = coords
      if (present(cell)) this%sys_geom%cell = cell
      call broadcast_coordinates(this%resources%mpi_comms%world_comm, this%sys_geom, this%images_sent)
      this%images_sent = .true.

      call this%run_step(calc_type, result, quiet, write_output)

   end subroutine engine_compute

   subroutine engine_serve(this)
      !! A worker's half of `compute`, repeated until `stop_workers`
      class(step_engine_t), intent(inout) :: this

      type(calculation_result_t) :: result
      integer(int32) :: command

      do
         command = COMMAND_STOP
         call bcast(this%resources%mpi_comms%world_comm, command, 1_int32, 0_int32)
         if (command == COMMAND_STOP) exit

         call broadcast_coordinates(this%resources%mpi_comms%world_comm, this%sys_geom, &
                                    this%images_sent)
         call this%run_step(command, result, .true.)
      end do

   end subroutine engine_serve

   subroutine engine_stop_workers(this)
      !! Release the workers from `serve`. Rank 0 only.
      !!
      !! Owed on every path out of a run once the workers are in `serve`, an
      !! error included: a rank 0 that returns without it leaves the others
      !! blocked in a broadcast.
      class(step_engine_t), intent(in) :: this

      integer(int32) :: command

      command = COMMAND_STOP
      call bcast(this%resources%mpi_comms%world_comm, command, 1_int32, 0_int32)

   end subroutine engine_stop_workers

   subroutine broadcast_coordinates(comm, sys_geom, images_sent)
      !! Rank 0's coordinates on every rank, and its cell if there is one
      type(comm_t), intent(in) :: comm
      type(system_geometry_t), intent(inout) :: sys_geom
      logical, intent(in) :: images_sent
         !! The workers have the periodic images already. Read on rank 0 only.

      real(dp), allocatable :: buffer(:)
      integer(int32) :: n, fresh

      ! Flat, because pic-mpi broadcasts rank-1 arrays and the coordinates are
      ! rank-2.
      n = int(3*sys_geom%total_atoms, int32)
      allocate (buffer(n))
      buffer = reshape(sys_geom%coordinates, [3*sys_geom%total_atoms])
      call bcast(comm, buffer, n, 0_int32)
      sys_geom%coordinates = reshape(buffer, [3, sys_geom%total_atoms])
      if (.not. sys_geom%cell%active) return

      deallocate (buffer)
      allocate (buffer(18))
      buffer = [reshape(sys_geom%cell%vectors, [9]), reshape(sys_geom%cell%inverse, [9])]
      call bcast(comm, buffer, 18_int32, 0_int32)
      sys_geom%cell%vectors = reshape(buffer(1:9), [3, 3])
      sys_geom%cell%inverse = reshape(buffer(10:18), [3, 3])

      ! A table of every pair, so it travels only when it has changed.
      fresh = merge(0_int32, 1_int32, images_sent)
      call bcast(comm, fresh, 1_int32, 0_int32)
      if (fresh == 0_int32) return
      ! As reals: pic-mpi has no broadcast of an integer array.
      n = int(3*sys_geom%n_monomers**2, int32)
      deallocate (buffer)
      allocate (buffer(n), source=0.0_dp)
      if (comm%rank() == 0) buffer = reshape(real(sys_geom%monomer_images, dp), [n])
      call bcast(comm, buffer, n, 0_int32)
      sys_geom%monomer_images = reshape(nint(buffer), [3, sys_geom%n_monomers, sys_geom%n_monomers])

   end subroutine broadcast_coordinates

   subroutine engine_run_step(this, calc_type, result, quiet, write_output)
      !! One calculation at the current geometry, on the frozen term list
      !!
      !! Every rank reaches this with the same calculation type.
      use mqc_driver, only: run_calculation
      class(step_engine_t), intent(in) :: this
      integer(int32), intent(in) :: calc_type
      type(calculation_result_t), intent(out) :: result
      logical, intent(in) :: quiet
      logical, intent(in), optional :: write_output

      type(driver_config_t) :: step_config
      logical :: wants_output
      integer :: saved_level

      wants_output = .false.
      if (present(write_output)) wants_output = write_output

      ! The deck named the driver above this one. Copied rather than mutated,
      ! so the engine's config still says what the user asked for.
      step_config = this%config
      step_config%calc_type = calc_type

      ! `run_calculation` ends by logging its energy, dipole, HOMO-LUMO gap and
      ! gradient norm, which is the wrong thing to say a hundred times over.
      ! Lowered to warnings so an unconverged fragment still speaks up.
      !
      ! The threshold is `large_info` and not `verbose`: a level was inserted
      ! between the default and `verbose`, and comparing against the higher one
      ! would silence every child calculation for a user sitting on exactly the
      ! level that exists to show them.
      saved_level = logger%log_level
      if (quiet .and. saved_level < large_info_level) then
         call logger%configure(level=min(saved_level, int(warning_level)))
         ! tblite writes its own iteration table, past the logger.
         step_config%method_config%verbose = .false.
      end if

      ! An unallocated allocatable is absent at an optional dummy, which is
      ! what lets one call per term list serve a run with bonds and without.
      if (this%terms_frozen) then
         call run_calculation(this%resources, step_config, this%sys_geom, this%bonds, &
                              result, write_output=wants_output, &
                              supplied_terms=this%terms, n_supplied_terms=this%n_terms)
      else
         call run_calculation(this%resources, step_config, this%sys_geom, this%bonds, &
                              result, write_output=wants_output)
      end if

      call logger%configure(level=saved_level)

   end subroutine engine_run_step

end module mqc_step_engine
