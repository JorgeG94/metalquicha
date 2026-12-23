!! File paths: comparing two, and naming one from the directory of another.
module frg_paths
   !! What the tool needs to know about the two paths it is given: whether
   !! they are one file, and how a deck must name its geometry.
   use pic_types, only: default_int
   use pic_error, only: error_t, ERROR_PARSE
   implicit none
   private

   public :: normalised, from_root, same_file, path_from_deck

contains

   pure function normalised(path) result(clean)
      !! `path` with repeated slashes, `.` parts and `name/..` pairs taken out.
      !!
      !! Purely textual: a symbolic link is not followed.
      character(len=*), intent(in) :: path
      character(len=:), allocatable :: clean
      character(len=:), allocatable :: part
      integer(default_int) :: first, last, cut
      logical :: absolute

      absolute = .false.
      if (len(path) > 0) absolute = path(1:1) == "/"
      clean = ""
      first = 1
      do while (first <= len(path))
         last = int(index(path(first:), "/"), default_int)
         if (last == 0) then
            last = len(path) + 1
         else
            last = first + last - 1
         end if
         part = path(first:last - 1)
         first = last + 1
         if (len(part) == 0 .or. part == ".") cycle
         cut = int(index(clean, "/", back=.true.), default_int)
         if (part == ".." .and. len(clean) > 0 .and. clean(cut + 1:) /= "..") then
            ! Step back over the last part kept.
            clean = clean(1:max(cut - 1, 0_default_int))
            cycle
         end if
         ! Nothing lies above the root.
         if (part == ".." .and. absolute .and. len(clean) == 0) cycle
         if (len(clean) == 0) then
            clean = part
         else
            clean = clean//"/"//part
         end if
      end do
      if (absolute) clean = "/"//clean
      if (len(clean) == 0) clean = "."
   end function normalised

   function from_root(path) result(full)
      !! `path` as an absolute path, by the working directory the shell reports; unchanged if that is unknown.
      character(len=*), intent(in) :: path
      character(len=:), allocatable :: full
      character(len=4096) :: here
      integer :: length, status

      full = normalised(path)
      if (full(1:1) == "/") return
      call get_environment_variable("PWD", here, length, status)
      if (status /= 0 .or. length == 0) return
      full = normalised(here(1:length)//"/"//path)
   end function from_root

   function same_file(first, second) result(same)
      !! Whether two paths name one file, by their text and by what the system says.
      character(len=*), intent(in) :: first, second
      logical :: same
      integer :: unit, ios
      logical :: is_open

      same = from_root(first) == from_root(second)
      if (same) return
      ! However the second path is spelt, through a link included, the run
      ! time knows whether it is the file just opened.
      open (newunit=unit, file=first, status="old", action="read", iostat=ios)
      if (ios /= 0) return
      inquire (file=second, opened=is_open, iostat=ios)
      if (ios == 0) same = is_open
      close (unit)
   end function same_file

   function path_from_deck(xyz, deck, error) result(path)
      !! How the deck must name the geometry, which it resolves relative to itself.
      !!
      !! By file name when the two sit in one directory, and otherwise in
      !! full: a relative path would have to be counted out of the deck's
      !! directory, which goes wrong as soon as that directory is a link.
      character(len=*), intent(in) :: xyz, deck
         !! Both already normalised
      type(error_t), intent(inout) :: error
      character(len=:), allocatable :: path
      integer(default_int) :: xyz_slash, deck_slash

      path = xyz
      if (xyz(1:1) == "/") return
      xyz_slash = int(index(xyz, "/", back=.true.), default_int)
      deck_slash = int(index(deck, "/", back=.true.), default_int)
      if (xyz(1:xyz_slash) == deck(1:deck_slash)) then
         path = xyz(xyz_slash + 1:)
         return
      end if
      path = from_root(xyz)
      if (path(1:1) /= "/") then
         call error%set(ERROR_PARSE, "the deck goes to another directory than the geometry and the working "// &
                        "directory is not known; give the geometry as an absolute path")
      end if
   end function path_from_deck

end module frg_paths
