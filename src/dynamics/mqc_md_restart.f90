!! Stopping a trajectory and carrying on from where it stopped
module mqc_md_restart
   !! A text file, with every real written to the 17 significant digits that
   !! give the same double back.
   !!
   !! The gradient is not in it. The run that reads one computes it again,
   !! which is also how it finds out that the deck now describes a different
   !! potential.
   use, intrinsic :: iso_c_binding, only: c_char, c_int, c_null_char
   use pic_types, only: dp
   use pic_io, only: to_char
   use mqc_error, only: error_t, ERROR_IO, ERROR_VALIDATION
   use mqc_md_integrator, only: md_state_t
   implicit none
   private

   public :: write_md_restart, read_md_restart

   character(len=*), parameter :: MAGIC = "metalquicha molecular dynamics restart, version 1"
   character(len=*), parameter :: REAL_FORMAT = "(a,1x,es25.16e3)"
   character(len=*), parameter :: ATOM_FORMAT = "(i4,6(1x,es25.16e3))"

   interface
      function posix_rename(from, to) bind(c, name="rename") result(status)
         import :: c_char, c_int
         implicit none
         ! allow(assumed-size)
         character(kind=c_char), intent(in) :: from(*)
         ! allow(assumed-size)
         character(kind=c_char), intent(in) :: to(*)
         integer(c_int) :: status
      end function posix_rename
   end interface

contains

   subroutine write_md_restart(path, state, element_numbers, conserved_start, error)
      !! Write the state, replacing the file whole or not at all
      character(len=*), intent(in) :: path
      type(md_state_t), intent(in) :: state
      integer, intent(in) :: element_numbers(:)
      real(dp), intent(in) :: conserved_start
         !! The conserved energy the trajectory began with, Hartree
      type(error_t), intent(inout) :: error

      integer :: unit, stat, i

      ! Written beside the old one and renamed over it: a job killed in the
      ! middle of a write is exactly the job that needs the previous file.
      open (newunit=unit, file=path//".tmp", status="replace", action="write", iostat=stat)
      if (stat /= 0) then
         call error%set(ERROR_IO, "Could not write the restart file "//path)
         return
      end if

      write (unit, "(a)", iostat=stat) MAGIC
      if (stat == 0) write (unit, "(a,1x,i0)", iostat=stat) "atoms", size(element_numbers)
      if (stat == 0) write (unit, "(a,1x,i0)", iostat=stat) "step", state%step
      if (stat == 0) write (unit, REAL_FORMAT, iostat=stat) "time", state%time
      if (stat == 0) write (unit, REAL_FORMAT, iostat=stat) "potential", state%potential
      if (stat == 0) write (unit, REAL_FORMAT, iostat=stat) "thermostat_work", state%thermostat_work
      if (stat == 0) write (unit, REAL_FORMAT, iostat=stat) "conserved_start", conserved_start
      if (stat == 0) write (unit, "(a,6(1x,i0))", iostat=stat) "random", state%random%state
      if (stat == 0) write (unit, "(a)", iostat=stat) &
         "atomic number, coordinates and velocities, all in atomic units"
      do i = 1, size(element_numbers)
         if (stat /= 0) exit
         write (unit, ATOM_FORMAT, iostat=stat) element_numbers(i), &
            state%coordinates(:, i), state%velocities(:, i)
      end do
      if (stat == 0) then
         close (unit, iostat=stat)
      else
         close (unit)
      end if

      if (stat == 0) then
         stat = int(posix_rename(path//".tmp"//c_null_char, path//c_null_char))
      end if
      if (stat /= 0) call error%set(ERROR_IO, "Could not write the restart file "//path)

   end subroutine write_md_restart

   subroutine read_md_restart(path, element_numbers, state, conserved_start, error)
      !! Put a trajectory back where a restart file left it
      !!
      !! `state%masses` and `state%gradient` are not touched. The atoms must be
      !! the deck's, in the deck's order.
      character(len=*), intent(in) :: path
      integer, intent(in) :: element_numbers(:)
      type(md_state_t), intent(inout) :: state
      real(dp), intent(out) :: conserved_start
      type(error_t), intent(inout) :: error

      character(len=len(MAGIC) + 8) :: line
      integer :: unit, stat, i, n_atoms, z

      conserved_start = 0.0_dp

      open (newunit=unit, file=path, status="old", action="read", iostat=stat)
      if (stat /= 0) then
         call error%set(ERROR_IO, "keywords.aimd.restart could not be opened: "//path)
         return
      end if

      read (unit, "(a)", iostat=stat) line
      if (stat /= 0 .or. trim(line) /= MAGIC) then
         close (unit)
         call error%set(ERROR_VALIDATION, "keywords.aimd.restart is not a dynamics restart "// &
                        "file this version can read: "//path)
         return
      end if

      n_atoms = 0
      call read_integer(unit, "atoms", n_atoms, stat)
      if (stat == 0 .and. n_atoms /= size(element_numbers)) then
         close (unit)
         call error%set(ERROR_VALIDATION, "keywords.aimd.restart holds "//to_char(n_atoms)// &
                        " atoms and the deck has "//to_char(size(element_numbers))//".")
         return
      end if

      if (stat == 0) call read_integer(unit, "step", state%step, stat)
      if (stat == 0) call read_real(unit, "time", state%time, stat)
      if (stat == 0) call read_real(unit, "potential", state%potential, stat)
      if (stat == 0) call read_real(unit, "thermostat_work", state%thermostat_work, stat)
      if (stat == 0) call read_real(unit, "conserved_start", conserved_start, stat)
      if (stat == 0) call read_random(unit, state, stat)
      if (stat == 0) read (unit, "(a)", iostat=stat) line

      if (allocated(state%coordinates)) deallocate (state%coordinates)
      if (allocated(state%velocities)) deallocate (state%velocities)
      allocate (state%coordinates(3, size(element_numbers)), source=0.0_dp)
      allocate (state%velocities(3, size(element_numbers)), source=0.0_dp)
      do i = 1, size(element_numbers)
         if (stat /= 0) exit
         read (unit, *, iostat=stat) z, state%coordinates(:, i), state%velocities(:, i)
         if (stat == 0 .and. z /= element_numbers(i)) then
            close (unit)
            call error%set(ERROR_VALIDATION, "keywords.aimd.restart disagrees with the deck "// &
                           "at atom "//to_char(i)//": the two have to list the same atoms "// &
                           "in the same order.")
            return
         end if
      end do
      close (unit)

      if (stat /= 0) then
         call error%set(ERROR_IO, "keywords.aimd.restart is damaged or cut short: "//path)
      end if

   end subroutine read_md_restart

   subroutine read_integer(unit, label, value, stat)
      !! One labelled integer; `stat` is non-zero for a different label too
      integer, intent(in) :: unit
      character(len=*), intent(in) :: label
      integer, intent(inout) :: value
      integer, intent(out) :: stat

      character(len=32) :: found

      read (unit, *, iostat=stat) found, value
      if (stat == 0 .and. trim(found) /= label) stat = 1
   end subroutine read_integer

   subroutine read_real(unit, label, value, stat)
      !! One labelled real; `stat` is non-zero for a different label too
      integer, intent(in) :: unit
      character(len=*), intent(in) :: label
      real(dp), intent(inout) :: value
      integer, intent(out) :: stat

      character(len=32) :: found

      read (unit, *, iostat=stat) found, value
      if (stat == 0 .and. trim(found) /= label) stat = 1
   end subroutine read_real

   subroutine read_random(unit, state, stat)
      !! The generator's six words, refused if it could never have written them
      integer, intent(in) :: unit
      type(md_state_t), intent(inout) :: state
      integer, intent(out) :: stat

      character(len=32) :: found

      read (unit, *, iostat=stat) found, state%random%state
      if (stat /= 0) return
      if (trim(found) /= "random" .or. .not. state%random%is_valid()) stat = 1
   end subroutine read_random

end module mqc_md_restart
