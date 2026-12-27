!! What a restricted CI needs to be held, before any of it is allocated
module mqc_ormas_memory
   !! A CI vector is one number per determinant, and a solve holds some forty of
   !! them. `plan_ormas_memory` counts them for a run, gives the Davidson solver
   !! fewer where the memory there is does not hold its usual number, and
   !! refuses by name what does not fit with the fewest.
   !!
   !! One plan is made for a run, before its first vector, and `keep_ormas_plan`
   !! puts it in force: a CI solve or a coupled step of the same space then goes
   !! by it (`plan_in_force`).
   ! A second plan would be made of what the run itself has left free by then,
   ! and could refuse it after hours.
   use pic_types, only: dp, int64
   use pic_io, only: to_char
   use pic_logger, only: logger => global_logger
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_memory, only: memory_budget, memory_budget_source
   use mqc_ormas_space, only: ormas_space_t
   use mqc_ormas_product, only: ormas_workspace_bytes
   implicit none
   private

   public :: ormas_memory_t
   public :: plan_ormas_memory
   public :: keep_ormas_plan
   public :: drop_ormas_plan
   public :: plan_in_force
   public :: coupled_room
   public :: SUBSPACE_FULL, SUBSPACE_LEAST
   public :: LEAST_ROOM
   public :: gigabytes
   public :: WATCHED

   integer, parameter :: SUBSPACE_FULL = 16
      !! Vectors the Davidson keeps for one root, `davidson_flat`'s default
   integer, parameter :: SUBSPACE_LEAST = 6
      !! The fewest it is given
   integer, parameter :: BESIDE_SUBSPACE = 5
      !! Vectors in a solve for one root beside the subspace and its images: the
      !! Ritz vector, its image, the correction, the diagonal, and the starting
      !! vector, which is the caller's
   integer, parameter :: HELD_BY_OPTIMISER = 4
      !! What a coupled orbital optimisation holds across a solve besides: the
      !! last accepted vector, the response's own copy and its diagonal, and
      !! the change that goes with the step
   integer, parameter :: BESIDE_ROOM = 20
      !! Vectors a coupled step holds beside `mqc_ormas_coupled`'s `X` and its
      !! images, where it looks for states degenerate with its own: the accepted
      !! vector twice, the starting vector, the response's two, three residuals
      !! waiting, one in work, the suspect, four partners
      !! (`mqc_ormas_response`), and six of the search. A step that looks for
      !! none holds eleven.
   integer, parameter :: LEAST_ROOM = 12, MOST_ROOM = 64
      !! Vectors `X` may hold, by the memory there is
   real(dp), parameter :: ROOM_SHARE = 0.5_dp
      !! Of what the machine has free, or the deck gives, for a coupled step.
      !! `LEAST_ROOM` may take more, and then all of it is there to be taken.
   real(dp), parameter :: ROOM_BLIND = 4.0e9_dp
      !! Bytes, where the machine does not say
   real(dp), parameter :: SHARE = 0.95_dp
      !! Of what the machine has free, for the whole of a run
   real(dp), parameter :: GIGA = 1.0e9_dp
   integer(int64), parameter :: WATCHED = 10000000_int64
      !! Determinants from which a solve says what it does while it runs

   type :: ormas_memory_t
      !! What one run holds at its peak
      integer(int64) :: determinants = 0_int64   !! Of the space it was made for
      real(dp) :: vector = 0.0_dp      !! Bytes of one CI vector
      real(dp) :: workspace = 0.0_dp   !! Bytes of the threads' buffers and the tables
      real(dp) :: solve = 0.0_dp       !! Bytes at the peak of a CI solve
      real(dp) :: step = 0.0_dp        !! Bytes at the peak of a coupled step, zero without
      real(dp) :: least = 0.0_dp
         !! Bytes without which it is refused: the peak with the fewest vectors
      real(dp) :: budget = 0.0_dp      !! Bytes the run may plan on
      character(len=:), allocatable :: source   !! Where `budget` is from
      integer :: subspace = SUBSPACE_FULL   !! Vectors the Davidson may keep
      integer :: room = 0
         !! Vectors a coupled step may keep `X` to, zero without one
   contains
      procedure :: peak => memory_peak
      procedure :: report => memory_report
      procedure :: destroy => ormas_memory_destroy
   end type ormas_memory_t

   type(ormas_memory_t), save :: kept
      !! The plan in force; one of no determinants is none

contains

   subroutine ormas_memory_destroy(this)
      !! Leave a plan of no determinants, which is none
      class(ormas_memory_t), intent(inout) :: this

      if (allocated(this%source)) deallocate (this%source)
      this%determinants = 0_int64
      this%room = 0
   end subroutine ormas_memory_destroy

   subroutine plan_ormas_memory(space, coupled, plan, error, loud, beside)
      !! Count the vectors of a run for one root, and refuse it if they do not fit
      type(ormas_space_t), intent(in) :: space
      logical, intent(in) :: coupled
         !! The orbitals are optimised by coupled steps (`mqc_ormas_coupled`),
         !! which hold more than a solve does
      type(ormas_memory_t), intent(out) :: plan
      type(error_t), intent(inout) :: error
      logical, intent(in), optional :: loud   !! Say what was found, at `info` level
      integer, intent(in), optional :: beside
         !! Vectors of the space the caller holds across a solve, and across a
         !! coupled step, none if absent. Those that every coupled optimisation
         !! holds are counted already.

      real(dp) :: needed
      integer :: held, more

      if (error%has_error()) return
      more = 0
      if (present(beside)) more = beside
      plan%determinants = space%n_determinants
      plan%vector = 8.0_dp*real(space%n_determinants, dp)
      plan%workspace = ormas_workspace_bytes(space)
      plan%budget = memory_budget(huge(1.0_dp), SHARE)
      plan%source = memory_budget_source()
      held = BESIDE_SUBSPACE + more
      if (coupled) held = held + HELD_BY_OPTIMISER

      do
         plan%solve = plan%workspace + real(2*plan%subspace + held, dp)*plan%vector
         if (plan%solve <= plan%budget .or. plan%subspace == SUBSPACE_LEAST) exit
         plan%subspace = plan%subspace - 1
      end do
      if (coupled) then
         plan%room = room_to_plan(space, more)
         plan%step = plan%workspace + real(2*plan%room + BESIDE_ROOM + more, dp)*plan%vector
      end if
      needed = plan%solve
      if (plan%solve <= plan%budget) then
         needed = plan%workspace + real(2*SUBSPACE_LEAST + held, dp)*plan%vector
      end if
      if (coupled) then
         needed = max(needed, plan%workspace + &
                      real(2*LEAST_ROOM + BESIDE_ROOM + more, dp)*plan%vector)
      end if
      plan%least = needed

      if (present(loud)) then
         if (loud) call plan%report(space)
      end if
      if (needed <= plan%budget) return
      call error%set(ERROR_VALIDATION, "the occupation-restricted CI has "// &
                     to_char(space%n_determinants)//" determinants, "// &
                     gigabytes(plan%vector)//" a vector, and needs at least "// &
                     gigabytes(needed)//" of memory"// &
                     trim(merge(" to optimise the orbitals with. ", &
                                ".                               ", coupled))// &
                     " There are "//gigabytes(plan%budget)//" to plan on, by "//plan%source// &
                     ". Allow fewer holes, or run where there is more; "// &
                     "system.memory_gb says how much there is.")
   end subroutine plan_ormas_memory

   subroutine keep_ormas_plan(plan)
      !! Put a plan in force, for every later solve of its space that does not
      !! come with its own
      type(ormas_memory_t), intent(in) :: plan

      kept = plan
   end subroutine keep_ormas_plan

   subroutine drop_ormas_plan()
      !! The run whose plan was in force is over
      call kept%destroy()
   end subroutine drop_ormas_plan

   subroutine plan_in_force(space, plan, found)
      !! The plan of the run a space is solved in, where one is in force
      type(ormas_space_t), intent(in) :: space
      type(ormas_memory_t), intent(out) :: plan   !! Untouched defaults if not `found`
      logical, intent(out) :: found

      found = kept%determinants > 0_int64 .and. kept%determinants == space%n_determinants
      if (found) plan = kept
   end subroutine plan_in_force

   subroutine memory_report(plan, space)
      !! What a run will hold, before it holds it
      class(ormas_memory_t), intent(in) :: plan
      type(ormas_space_t), intent(in) :: space

      call logger%info("    determinants                "//to_char(space%n_determinants)// &
                       ", "//gigabytes(plan%vector)//" a vector")
      if (plan%budget < huge(1.0_dp)) then
         call logger%info("    memory at the peak          "//gigabytes(plan%peak())// &
                          ", of "//gigabytes(plan%budget)//" to plan on, by "//plan%source)
      else
         call logger%info("    memory at the peak          "//gigabytes(plan%peak()))
      end if
      if (plan%subspace < SUBSPACE_FULL) then
         call logger%info("    Davidson subspace           "//to_char(plan%subspace)// &
                          " vectors in place of "//to_char(SUBSPACE_FULL)//", to fit; "// &
                          "it takes more iterations")
      end if
   end subroutine memory_report

   pure function memory_peak(this) result(bytes)
      !! The larger of what a solve and a step hold
      class(ormas_memory_t), intent(in) :: this
      real(dp) :: bytes

      bytes = max(this%solve, this%step)
   end function memory_peak

   function coupled_room(space) result(room)
      !! Vectors a coupled step keeps `X` to: what the plan in force says
      type(ormas_space_t), intent(in) :: space
      integer :: room

      type(ormas_memory_t) :: plan
      logical :: found

      call plan_in_force(space, plan, found)
      room = plan%room
      if (room == 0) room = room_to_plan(space, 0)
   end function coupled_room

   function room_to_plan(space, beside) result(room)
      !! The same by what is free now, at least `LEAST_ROOM`
      type(ormas_space_t), intent(in) :: space
      integer, intent(in) :: beside   !! As `plan_ormas_memory`
      integer :: room

      real(dp) :: vector, free

      vector = 8.0_dp*real(max(1_int64, space%n_determinants), dp)
      ! The share is taken here and not by `memory_budget`, which takes a deck's
      ! figure whole. That is a limit: a step filled it, and what a run holds
      ! beside its CI vectors then passed it.
      free = ROOM_SHARE*memory_budget(ROOM_BLIND/ROOM_SHARE, 1.0_dp) &
             - ormas_workspace_bytes(space) &
             - real(BESIDE_ROOM + beside, dp)*vector
      room = int(max(real(LEAST_ROOM, dp), min(real(MOST_ROOM, dp), free/(2.0_dp*vector))))
   end function room_to_plan

   pure function gigabytes(bytes) result(text)
      !! Bytes as a number of gigabytes, 1e9 of them, or of megabytes
      real(dp), intent(in) :: bytes
      character(len=:), allocatable :: text

      character(len=16) :: number

      if (bytes >= 0.1_dp*GIGA) then
         write (number, "(f12.2)") bytes/GIGA
         text = trim(adjustl(number))//" GB"
      else
         write (number, "(f12.2)") 1.0e3_dp*bytes/GIGA
         text = trim(adjustl(number))//" MB"
      end if
   end function gigabytes

end module mqc_ormas_memory
