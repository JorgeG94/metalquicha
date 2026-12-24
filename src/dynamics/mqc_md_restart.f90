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
   use mqc_md_integrator, only: md_state_t, md_conserved_energy
   use mqc_periodic_cell, only: periodic_cell_t
   implicit none
   private

   public :: write_md_restart, read_md_restart
   public :: md_reference_t

   character(len=*), parameter :: MAGIC = "metalquicha molecular dynamics restart, version 3"
   character(len=*), parameter :: REAL_FORMAT = "(a,1x,es25.16e3)"
   integer, parameter :: MOST_REALS = 10000
      !! No list in the file is longer; a count past it is a damaged file.
   character(len=*), parameter :: ATOM_FORMAT = "(i4,6(1x,es25.16e3))"

   type :: md_reference_t
      !! What a trajectory is measured against, which a restart must not lose
      real(dp) :: conserved_start = 0.0_dp         !! Conserved energy at step 0, Hartree
      real(dp), allocatable :: coordinates(:, :)
         !! (3, n_atoms) where the expansion's terms were chosen, Bohr
      type(periodic_cell_t) :: cell                !! and the cell there
      real(dp) :: target_temperature = -1.0_dp
         !! The thermostat's during the last step, Kelvin. Negative without one.
   end type md_reference_t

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

   subroutine write_md_restart(path, state, element_numbers, reference, error)
      !! Write the state, replacing the file whole or not at all
      character(len=*), intent(in) :: path
      type(md_state_t), intent(in) :: state
      integer, intent(in) :: element_numbers(:)
      type(md_reference_t), intent(in) :: reference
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
      if (stat == 0) write (unit, REAL_FORMAT, iostat=stat) "conserved_start", reference%conserved_start
      if (stat == 0) write (unit, REAL_FORMAT, iostat=stat) "conserved", md_conserved_energy(state)
      if (stat == 0) write (unit, REAL_FORMAT, iostat=stat) "barostat_work", state%barostat_work
      if (stat == 0) write (unit, REAL_FORMAT, iostat=stat) "surface_work", state%surface_work
      if (stat == 0) write (unit, REAL_FORMAT, iostat=stat) "strain_rate", state%strain_rate
      if (stat == 0) write (unit, REAL_FORMAT, iostat=stat) "target_temperature", &
         reference%target_temperature
      if (stat == 0) call write_reals(unit, "chain", state%chain, stat)
      if (stat == 0) call write_reals(unit, "piston_chain", state%piston_chain, stat)
      if (stat == 0) call write_cell(unit, "cell", state%cell, stat)
      if (stat == 0) call write_cell(unit, "reference_cell", reference%cell, stat)
      if (stat == 0) write (unit, "(a,6(1x,i0))", iostat=stat) "random", state%random%state
      if (stat == 0) write (unit, "(a)", iostat=stat) &
         "atomic number, coordinates and velocities, all in atomic units"
      do i = 1, size(element_numbers)
         if (stat /= 0) exit
         write (unit, ATOM_FORMAT, iostat=stat) element_numbers(i), &
            state%coordinates(:, i), state%velocities(:, i)
      end do
      if (stat == 0) write (unit, "(a)", iostat=stat) "coordinates the terms were chosen at"
      do i = 1, size(element_numbers)
         if (stat /= 0) exit
         write (unit, "(3(1x,es25.16e3))", iostat=stat) reference%coordinates(:, i)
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

   subroutine read_md_restart(path, element_numbers, state, reference, conserved, error)
      !! Put a trajectory back where a restart file left it
      !!
      !! `state%masses` and `state%gradient` are not touched. The atoms must be
      !! the deck's, in the deck's order, and so must there being a cell.
      character(len=*), intent(in) :: path
      integer, intent(in) :: element_numbers(:)
      type(md_state_t), intent(inout) :: state
      type(md_reference_t), intent(inout) :: reference
      real(dp), intent(out) :: conserved
         !! `md_conserved_energy` as it was when the file was written
      type(error_t), intent(inout) :: error

      character(len=len(MAGIC) + 24) :: line
      integer :: unit, stat, i, n_atoms, z
      logical :: periodic

      conserved = 0.0_dp
      periodic = state%cell%active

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
      if (stat == 0) call read_real(unit, "conserved_start", reference%conserved_start, stat)
      if (stat == 0) call read_real(unit, "conserved", conserved, stat)
      if (stat == 0) call read_real(unit, "barostat_work", state%barostat_work, stat)
      if (stat == 0) call read_real(unit, "surface_work", state%surface_work, stat)
      if (stat == 0) call read_real(unit, "strain_rate", state%strain_rate, stat)
      if (stat == 0) then
         call read_real(unit, "target_temperature", reference%target_temperature, stat)
      end if
      if (stat == 0) call read_reals(unit, "chain", state%chain, stat)
      if (stat == 0) call read_reals(unit, "piston_chain", state%piston_chain, stat)
      if (stat == 0) call read_cell(unit, "cell", state%cell, stat)
      if (stat == 0) call read_cell(unit, "reference_cell", reference%cell, stat)
      if (stat == 0 .and. (state%cell%active .neqv. periodic)) then
         close (unit)
         call error%set(ERROR_VALIDATION, "keywords.aimd.restart and the deck disagree on "// &
                        "whether the system is periodic.")
         return
      end if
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
      if (allocated(reference%coordinates)) deallocate (reference%coordinates)
      allocate (reference%coordinates(3, size(element_numbers)), source=0.0_dp)
      if (stat == 0) read (unit, "(a)", iostat=stat) line
      do i = 1, size(element_numbers)
         if (stat /= 0) exit
         read (unit, *, iostat=stat) reference%coordinates(:, i)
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

   subroutine write_reals(unit, label, values, stat)
      !! A labelled list on one line, its length first; unallocated is none
      integer, intent(in) :: unit
      character(len=*), intent(in) :: label
      real(dp), allocatable, intent(in) :: values(:)
      integer, intent(out) :: stat

      if (allocated(values)) then
         write (unit, "(a,1x,i0,*(1x,es25.16e3))", iostat=stat) label, size(values), values
      else
         write (unit, "(a,1x,i0)", iostat=stat) label, 0
      end if
   end subroutine write_reals

   subroutine read_reals(unit, label, values, stat)
      !! What `write_reals` wrote
      integer, intent(in) :: unit
      character(len=*), intent(in) :: label
      real(dp), allocatable, intent(inout) :: values(:)
      integer, intent(out) :: stat

      integer :: n

      n = 0
      if (allocated(values)) deallocate (values)
      call read_integer(unit, label, n, stat)
      if (stat /= 0) return
      if (n < 0 .or. n > MOST_REALS) stat = 1
      if (stat /= 0 .or. n == 0) return
      allocate (values(n), source=0.0_dp)
      backspace (unit)
      block
         character(len=32) :: found
         integer :: again

         read (unit, *, iostat=stat) found, again, values
      end block
   end subroutine read_reals

   subroutine write_cell(unit, label, cell, stat)
      !! The nine numbers of a cell and of its inverse, or none
      !!
      !! The inverse too, because a run scales the pair together, and inverting
      !! again would not give the same last digit.
      integer, intent(in) :: unit
      character(len=*), intent(in) :: label
      type(periodic_cell_t), intent(in) :: cell
      integer, intent(out) :: stat

      real(dp), allocatable :: values(:)

      if (cell%active) values = [reshape(cell%vectors, [9]), reshape(cell%inverse, [9])]
      call write_reals(unit, label, values, stat)
   end subroutine write_cell

   subroutine read_cell(unit, label, cell, stat)
      !! What `write_cell` wrote
      integer, intent(in) :: unit
      character(len=*), intent(in) :: label
      type(periodic_cell_t), intent(inout) :: cell
      integer, intent(out) :: stat

      real(dp), allocatable :: values(:)

      cell = periodic_cell_t()
      call read_reals(unit, label, values, stat)
      if (stat /= 0 .or. .not. allocated(values)) return
      if (size(values) /= 18) then
         stat = 1
         return
      end if
      cell%active = .true.
      cell%vectors = reshape(values(1:9), [3, 3])
      cell%inverse = reshape(values(10:18), [3, 3])
   end subroutine read_cell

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
