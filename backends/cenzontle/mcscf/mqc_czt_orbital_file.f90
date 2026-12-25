!! Orbitals of an active space optimisation, kept where a killed run leaves them
module mqc_czt_orbital_file
   !! A text file, with every real written to the 17 significant digits that
   !! give the same double back, replaced at every macro-iteration.
   !!
   !! It holds orbitals and nothing of the CI vector, which is found again. What
   !! says that a file belongs to a run is the run's own overlap matrix: the
   !! orbitals of another geometry or basis are not orthonormal under it.
   use, intrinsic :: iso_c_binding, only: c_char, c_int, c_null_char
   use pic_types, only: dp
   use pic_io, only: to_char
   use pic_logger, only: logger => global_logger
   use pic_blas_interfaces, only: pic_gemm
   use mqc_error, only: error_t, ERROR_IO, ERROR_VALIDATION
   implicit none
   private

   public :: write_orbital_file
   public :: read_orbital_file

   character(len=*), parameter :: MAGIC = "metalquicha active space orbitals, version 1"
   character(len=*), parameter :: KEY = "keywords.mcscf.checkpoint"
   real(dp), parameter :: SAME_BASIS = 1.0e-8_dp
      !! Largest element of `C^T S C - 1` of orbitals that are this run's
   real(dp), parameter :: SAME_CORE = 1.0e-6_dp
      !! Electron pairs of a frozen core the file's core may lack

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

   subroutine write_orbital_file(path, orbitals, space, iteration, energy)
      !! Write the orbitals, replacing the file whole or not at all
      !!
      !! A file that cannot be written is a warning: the run it was to protect
      !! is worth more than the file.
      character(len=*), intent(in) :: path
      real(dp), intent(in) :: orbitals(:, :)   !! (n_ao, n_mo)
      integer, intent(in) :: space(4)
         !! Inactive and active orbitals, active alpha and beta electrons
      integer, intent(in) :: iteration         !! Macro-iteration that starts from them
      real(dp), intent(in) :: energy           !! Hartree, at them

      integer :: unit, stat, i

      open (newunit=unit, file=path//".tmp", status="replace", action="write", iostat=stat)
      if (stat == 0) then
         write (unit, "(a)", iostat=stat) MAGIC
         if (stat == 0) write (unit, "(a,4(1x,i0))", iostat=stat) "space", space
         if (stat == 0) write (unit, "(a,1x,i0)", iostat=stat) "iteration", iteration
         if (stat == 0) write (unit, "(a,1x,es25.16e3)", iostat=stat) "energy", energy
         if (stat == 0) write (unit, "(a,2(1x,i0))", iostat=stat) "orbitals", shape(orbitals)
         do i = 1, size(orbitals, 2)
            if (stat /= 0) exit
            write (unit, "(4(1x,es25.16e3))", iostat=stat) orbitals(:, i)
         end do
         if (stat == 0) then
            close (unit, iostat=stat)
         else
            close (unit)
         end if
      end if
      if (stat == 0) then
         stat = int(posix_rename(path//".tmp"//c_null_char, path//c_null_char))
      end if
      if (stat /= 0) then
         call logger%warning("    "//KEY//" could not be written: "//path//". A run that "// &
                             "is stopped starts again from the reference orbitals")
      end if
   end subroutine write_orbital_file

   subroutine read_orbital_file(path, overlap, space, n_frozen, orbitals, found, error)
      !! Put the orbitals of a file in place of the reference's
      !!
      !! A file that is not there is not an error: it is the first run. One that
      !! is and does not belong to this run is.
      character(len=*), intent(in) :: path
      real(dp), intent(in) :: overlap(:, :)       !! (n_ao, n_ao)
      integer, intent(in) :: space(4)             !! As `write_orbital_file`
      integer, intent(in) :: n_frozen
         !! Lowest orbitals held as the reference SCF made them
      real(dp), intent(inout) :: orbitals(:, :)   !! (n_ao, n_mo), the reference's
      logical, intent(out) :: found
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: read_in(:, :), half(:, :), across(:, :)
      character(len=len(MAGIC) + 24) :: line
      character(len=12) :: name
      real(dp) :: energy, miss
      integer :: unit, stat, i, iteration
      integer :: kept_space(4), sizes(2)

      found = .false.
      if (error%has_error()) return
      inquire (file=path, exist=found)
      if (.not. found) return
      open (newunit=unit, file=path, status="old", action="read", iostat=stat)
      if (stat /= 0) then
         call error%set(ERROR_IO, KEY//" could not be opened: "//path)
         return
      end if
      read (unit, "(a)", iostat=stat) line
      if (stat /= 0 .or. trim(line) /= MAGIC) then
         close (unit)
         call error%set(ERROR_VALIDATION, KEY//" is not a file of active space orbitals "// &
                        "this version can read: "//path//". Name another, or move it away.")
         return
      end if

      read (unit, *, iostat=stat) name, kept_space
      if (stat == 0 .and. any(kept_space /= space)) then
         close (unit)
         call error%set(ERROR_VALIDATION, KEY//" holds the orbitals of another active "// &
                        "space: "//space_text(kept_space)//" and not "//space_text(space)//".")
         return
      end if
      if (stat == 0) read (unit, *, iostat=stat) name, iteration
      if (stat == 0) read (unit, *, iostat=stat) name, energy
      if (stat == 0) read (unit, *, iostat=stat) name, sizes
      if (stat == 0 .and. any(sizes /= shape(orbitals))) then
         close (unit)
         call error%set(ERROR_VALIDATION, KEY//" holds "//to_char(sizes(2))// &
                        " orbitals over "//to_char(sizes(1))//" functions and this run has "// &
                        to_char(size(orbitals, 2))//" over "//to_char(size(orbitals, 1))//".")
         return
      end if
      allocate (read_in, mold=orbitals)
      do i = 1, size(orbitals, 2)
         if (stat /= 0) exit
         read (unit, *, iostat=stat) read_in(:, i)
      end do
      close (unit)
      if (stat /= 0) then
         call error%set(ERROR_IO, KEY//" is damaged or cut short: "//path)
         return
      end if

      allocate (half, mold=orbitals)
      allocate (across(size(orbitals, 2), size(orbitals, 2)))
      call pic_gemm(overlap, read_in, half)
      call pic_gemm(read_in, half, across, transa="T")
      do i = 1, size(across, 1)
         across(i, i) = across(i, i) - 1.0_dp
      end do
      miss = maxval(abs(across))
      if (.not. miss <= SAME_BASIS) then
         call error%set(ERROR_VALIDATION, KEY//" holds orbitals of another geometry or "// &
                        "another basis: under this run's overlap they are not orthonormal. "// &
                        "Name another file, or move it away.")
         return
      end if
      if (n_frozen > 0) then
         call pic_gemm(orbitals, half, across, transa="T")
         miss = abs(real(n_frozen, dp) - sum(across(:n_frozen, :n_frozen)**2))
         if (.not. miss <= SAME_CORE) then
            call error%set(ERROR_VALIDATION, KEY//" holds orbitals whose core is not the "// &
                           "one keywords.mcscf.freeze_core holds, the reference SCF's.")
            return
         end if
      end if
      orbitals = read_in
      write (line, "(f22.12)") energy
      call logger%info("  starting from the orbitals of "//path//", macro-iteration "// &
                       to_char(iteration)//", energy "//trim(adjustl(line)))
   end subroutine read_orbital_file

   function space_text(space) result(text)
      !! An active space in words
      integer, intent(in) :: space(4)
      character(len=:), allocatable :: text

      text = to_char(space(3) + space(4))//" electrons in "//to_char(space(2))// &
             " orbitals above "//to_char(space(1))//" inactive"
   end function space_text

end module mqc_czt_orbital_file
