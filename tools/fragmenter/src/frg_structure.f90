!! The molecular structure the fragmenter works on, and its reader.
module frg_structure
   !! Atoms and coordinates as read from an xyz file.
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
   use pic_types, only: dp, default_int
   use pic_error, only: error_t, ERROR_IO, ERROR_PARSE
   use pic_strings, only: to_string
   use frg_elements, only: atomic_number, MAX_Z
   implicit none
   private

   public :: structure_t, read_xyz

   type :: structure_t
      !! One geometry.
      integer(default_int) :: n_atoms = 0
         !! Number of atoms
      integer(default_int), allocatable :: z(:)
         !! Atomic number of each atom
      real(dp), allocatable :: xyz(:, :)
         !! Cartesian coordinates in Angstrom, shape `(3, n_atoms)`
   end type structure_t

contains

   subroutine read_xyz(path, structure, err)
      !! Read an xyz file: an atom count, a comment, then one atom per line.
      !!
      !! An atom is named by its symbol in any letter case. Coordinates are
      !! taken as Angstrom.
      character(len=*), intent(in) :: path
      type(structure_t), intent(out) :: structure
      type(error_t), intent(inout) :: err

      integer :: unit, ios
      integer(default_int) :: n, i, z
      character(len=512) :: line
      character(len=16) :: label

      open (newunit=unit, file=path, status="old", action="read", iostat=ios)
      if (ios /= 0) then
         call err%set(ERROR_IO, "cannot open '"//path//"'")
         return
      end if

      ! The count is on the first line itself: a list-directed read would skip
      ! blank lines to find it, and metalquicha does not.
      n = 0
      read (unit, "(a)", iostat=ios) line
      if (ios == 0) read (line, *, iostat=ios) n
      if (ios /= 0 .or. n < 1) then
         call err%set(ERROR_PARSE, path//": the first line is not an atom count")
         close (unit)
         return
      end if
      read (unit, "(a)", iostat=ios) line

      structure%n_atoms = n
      allocate (structure%z(n), structure%xyz(3, n))
      do i = 1, n
         read (unit, "(a)", iostat=ios) line
         if (ios /= 0) then
            call err%set(ERROR_PARSE, path//": expected "//to_string(n)//" atoms, found "//to_string(i - 1))
            exit
         end if
         ! A slash ends a list-directed read early and leaves what follows
         ! untouched, so the coordinates start as not-a-number.
         structure%xyz(:, i) = ieee_value(1.0_dp, ieee_quiet_nan)
         read (line, *, iostat=ios) label, structure%xyz(:, i)
         if (ios /= 0) then
            call err%set(ERROR_PARSE, path//": cannot read atom "//to_string(i)//": '"//trim(line)//"'")
            exit
         end if
         if (.not. all(ieee_is_finite(structure%xyz(:, i)))) then
            call err%set(ERROR_PARSE, path//": atom "//to_string(i)//" has a coordinate that is not a number")
            exit
         end if
         ! A symbol only: metalquicha does not read an xyz that names atoms by
         ! number, and the deck points it at this same file.
         z = atomic_number(label)
         if (z < 1 .or. z > MAX_Z) then
            call err%set(ERROR_PARSE, path//": atom "//to_string(i)//" has unknown element '"//trim(label)//"'")
            exit
         end if
         structure%z(i) = z
      end do
      close (unit)
   end subroutine read_xyz

end module frg_structure
