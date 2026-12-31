!! Orbitals of an active space optimisation, kept where a killed run leaves them
module mqc_czt_orbital_file
   !! A text file, with every real written to the 17 significant digits that
   !! give the same double back, replaced at every macro-iteration.
   !!
   !! It holds orbitals and nothing of the CI vector, which is found again. What
   !! says that a file belongs to a run is the run's own overlap matrix: the
   !! orbitals of another geometry or basis are not orthonormal under it. Their
   !! order says which subspace each is in, so the file says how they were
   !! divided, and a run that divides them otherwise does not take it. It also
   !! says whether the lone pairs were held to single atoms, and a run of the
   !! other kind takes it with a note.
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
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

   character(len=*), parameter :: KIND_OF_FILE = "metalquicha active space orbitals, version "
   character(len=*), parameter :: VERSION = "3"
   character(len=*), parameter :: MAGIC = KIND_OF_FILE//VERSION
   character(len=*), parameter :: KEY = "keywords.mcscf.checkpoint"
   character(len=*), parameter :: LONE_PAIRS(2) = ["energy", "atomic"]
      !! What the lone pairs were told by, as `keywords.mcscf.ormas.lone_pair_partition`
      !! has it. A space without any has the first.
   real(dp), parameter :: SAME_BASIS = 1.0e-8_dp
      !! Largest element of `C^T S C - 1` of orbitals that are this run's
   real(dp), parameter :: SAME_CORE = 1.0e-6_dp
      !! Electron pairs of a frozen core the file's core may lack

   interface
      function posix_rename(from, to) bind(c, name="rename") result(status)
         !! The C library's `rename`: zero if `from` now has the name `to`, in
         !! place of any file that had it. Both are null-terminated.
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

   subroutine write_orbital_file(path, orbitals, space, iteration, energy, written, division, &
                                 atomic)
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
      logical, intent(out) :: written          !! The file is there, whole
      integer, intent(in), optional :: division(:, :)
         !! (3, n_subspaces) the active orbital each subspace of a restricted
         !! space starts at and the fewest and most electrons it holds. Absent
         !! is a complete space, one subspace with all of them.
      logical, intent(in), optional :: atomic
         !! The first subspace was held to lone pairs of single atoms; false if
         !! absent

      integer, allocatable :: subspaces(:, :)
      integer :: unit, stat, i

      call division_of(space, subspaces, division)
      open (newunit=unit, file=path//".tmp", status="replace", action="write", iostat=stat)
      if (stat == 0) then
         write (unit, "(a)", iostat=stat) MAGIC
         if (stat == 0) write (unit, "(a,4(1x,i0))", iostat=stat) "space", space
         if (stat == 0) write (unit, "(a,1x,i0)", iostat=stat) "subspaces", size(subspaces, 2)
         do i = 1, size(subspaces, 2)
            if (stat == 0) write (unit, "(a,3(1x,i0))", iostat=stat) "subspace", subspaces(:, i)
         end do
         if (stat == 0) write (unit, "(a,1x,a)", iostat=stat) "lone_pairs", told_by(atomic)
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
      written = stat == 0
      if (.not. written) then
         call logger%warning("    "//KEY//" could not be written: "//path//". A run that "// &
                             "is stopped starts again from the reference orbitals")
      end if
   end subroutine write_orbital_file

   subroutine read_orbital_file(path, overlap, space, n_frozen, orbitals, found, error, &
                                division, atomic)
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
      integer, intent(in), optional :: division(:, :)   !! As `write_orbital_file`
      logical, intent(in), optional :: atomic           !! As `write_orbital_file`

      real(dp), allocatable :: read_in(:, :), half(:, :), across(:, :)
      integer, allocatable :: subspaces(:, :), kept_subspaces(:, :)
      character(len=len(MAGIC) + 24) :: line
      character(len=12) :: name
      character(len=len(LONE_PAIRS)) :: kept_by
      real(dp) :: energy, miss
      integer :: unit, stat, i, iteration, n_subspaces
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
         if (stat == 0 .and. index(line, KIND_OF_FILE) == 1) then
            call error%set(ERROR_VALIDATION, KEY//" is of version "// &
                           trim(line(len(KIND_OF_FILE) + 1:))//" of its kind, and this "// &
                           "program reads version "//VERSION//" alone: "//path//". Name "// &
                           "another, or move it away.")
            return
         end if
         call error%set(ERROR_VALIDATION, KEY//" is not a file of active space orbitals: "// &
                        path//". Name another, or move it away.")
         return
      end if

      read (unit, *, iostat=stat) name, kept_space
      if (stat == 0 .and. any(kept_space /= space)) then
         close (unit)
         call error%set(ERROR_VALIDATION, KEY//" holds the orbitals of another active "// &
                        "space: "//space_text(kept_space)//" and not "//space_text(space)//".")
         return
      end if
      if (stat == 0) read (unit, *, iostat=stat) name, n_subspaces
      if (stat == 0 .and. (n_subspaces < 1 .or. n_subspaces > max(1, space(2)))) stat = 1
      if (stat /= 0) n_subspaces = 0
      allocate (kept_subspaces(3, n_subspaces))
      do i = 1, n_subspaces
         if (stat == 0) read (unit, *, iostat=stat) name, kept_subspaces(:, i)
      end do
      call division_of(space, subspaces, division)
      if (stat == 0) then
         call compare_divisions(path, space(2), kept_subspaces, subspaces, error)
         if (error%has_error()) then
            close (unit)
            return
         end if
      end if
      if (stat == 0) read (unit, *, iostat=stat) name, kept_by
      if (stat == 0 .and. .not. any(LONE_PAIRS == kept_by)) stat = 1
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
      ! Before anything is compared: a NaN is neither above a threshold nor
      ! under it, and `maxval` passes it over.
      if (.not. all(ieee_is_finite(read_in))) then
         call error%set(ERROR_VALIDATION, KEY//" is damaged: "//to_char(count( &
                                                  .not. ieee_is_finite(read_in)))//" of its orbital coefficients are "// &
                        "not finite numbers: "//path)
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
      if (kept_by /= told_by(atomic)) then
         call logger%info("  its lone pairs were told by lone_pair_partition '"//kept_by// &
                          "' and this run's are by '"//told_by(atomic)//"': a start like "// &
                          "another, and the energies of the two are not of one kind")
      end if
   end subroutine read_orbital_file

   pure function told_by(atomic) result(word)
      !! Which of `LONE_PAIRS` a run is
      logical, intent(in), optional :: atomic
      character(len=len(LONE_PAIRS)) :: word

      word = LONE_PAIRS(1)
      if (.not. present(atomic)) return
      if (atomic) word = LONE_PAIRS(2)
   end function told_by

   subroutine division_of(space, subspaces, division)
      !! The subspaces of a run, a complete space's one with all its electrons
      integer, intent(in) :: space(4)   !! As `write_orbital_file`
      integer, allocatable, intent(out) :: subspaces(:, :)
      integer, intent(in), optional :: division(:, :)

      if (present(division)) then
         subspaces = division
      else
         subspaces = reshape([1, space(3) + space(4), space(3) + space(4)], [3, 1])
      end if
   end subroutine division_of

   subroutine compare_divisions(path, n_active, kept, wanted, error)
      !! Refuse orbitals that were divided otherwise, and note other windows
      !!
      !! More holes in the same lone pairs is taken with a note.
      ! Which orbitals are the lone pairs is a matter of their order alone. Of
      ! orbitals divided in another way the first few would be called the lone
      ! pairs whatever they are, and the run would settle at another minimum or
      ! none without a word. With more holes they are the same lone pairs, and a
      ! good start.
      character(len=*), intent(in) :: path
      integer, intent(in) :: n_active
      integer, intent(in) :: kept(:, :), wanted(:, :)   !! As `division`
      type(error_t), intent(inout) :: error

      logical :: same

      same = size(kept, 2) == size(wanted, 2)
      if (same) same = all(kept(1, :) == wanted(1, :))
      if (.not. same) then
         call error%set(ERROR_VALIDATION, KEY//" holds orbitals divided otherwise: "// &
                        division_text(n_active, kept)//" in the file and "// &
                        division_text(n_active, wanted)//" in this run, whose first orbitals "// &
                        "would be the wrong ones. Name another file, or move it away: "//path)
         return
      end if
      if (all(kept == wanted)) return
      call logger%info("  the orbitals of "//path//" were optimised with other limits on the "// &
                       "electrons of their subspaces: "//window_text(kept)//" there and "// &
                       window_text(wanted)//" here. The minimum found from them need not be "// &
                       "the one found from the reference orbitals")
   end subroutine compare_divisions

   function division_text(n_active, subspaces) result(text)
      !! How the active orbitals are divided, in words
      integer, intent(in) :: n_active
      integer, intent(in) :: subspaces(:, :)
      character(len=:), allocatable :: text

      integer :: i, last

      if (size(subspaces, 2) == 1) then
         text = "one complete space of "//to_char(n_active)
         return
      end if
      text = ""
      do i = 1, size(subspaces, 2)
         last = n_active
         if (i < size(subspaces, 2)) last = subspaces(1, i + 1) - 1
         if (i > 1) text = text//" and "
         text = text//to_char(last - subspaces(1, i) + 1)
      end do
      text = "subspaces of "//text
   end function division_text

   function window_text(subspaces) result(text)
      !! The electrons each subspace may hold, in words
      integer, intent(in) :: subspaces(:, :)
      character(len=:), allocatable :: text

      integer :: i

      text = ""
      do i = 1, size(subspaces, 2)
         if (i > 1) text = text//", "
         text = text//to_char(subspaces(2, i))//" to "//to_char(subspaces(3, i))
      end do
   end function window_text

   function space_text(space) result(text)
      !! An active space in words
      integer, intent(in) :: space(4)
      character(len=:), allocatable :: text

      text = to_char(space(3) + space(4))//" electrons in "//to_char(space(2))// &
             " orbitals above "//to_char(space(1))//" inactive"
   end function space_text

end module mqc_czt_orbital_file
