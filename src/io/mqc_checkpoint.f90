!! Append-as-you-go record of computed fragment energies
module mqc_checkpoint
   !! Writes each fragment energy as it is produced, and reads them back so a
   !! rerun computes only what is missing.
   !!
   !! **The file is appended, not written at the end.** Every line is flushed
   !! as it is recorded, so what survives a kill is every fragment that
   !! finished before it -- where the fragment table, written once after the
   !! expansion, leaves nothing.
   !!
   !! **Terms are keyed by their monomers, not by their index.** A screened run
   !! and a full run number the same dimer differently, so an index-keyed
   !! checkpoint would pair energies with the wrong fragments the first time
   !! anyone resumed a screened list against a full one.
   !!
   !! **The header carries a fingerprint and a mismatch is fatal.** Reusing an
   !! energy computed for a different geometry, basis or functional finishes
   !! early and reports a converged total with nothing wrong on the face of it,
   !! so it is refused rather than warned about.
   !!
   !! A truncated final line -- the job died mid-write -- is dropped rather
   !! than being an error. That is the expected state of a checkpoint from a
   !! killed run, which is exactly the case this is for.
   use pic_types, only: dp, int64, default_int
   use mqc_error, only: error_t, ERROR_IO, ERROR_VALIDATION
   use mqc_result_types, only: SCF_UNKNOWN, SCF_NOT_CONVERGED
   use pic_logger, only: logger => global_logger
   use pic_io, only: to_char
   use mqc_io_helpers, only: ends_with
   use mqc_hdf5_checkpoint, only: hdf5_checkpoint_t, hdf5_checkpoint_available
   implicit none
   private

   public :: checkpoint_t

   character(len=*), parameter :: MAGIC = "# mqc-checkpoint v1 fingerprint="
   character(len=*), parameter :: CUT_SHORT_MARK = " cut-short"
      !! Ends a record a kill left unfinished

   integer, parameter :: ENTRIES_BESIDE_TERM = 6
      !! Of a record: the level, the energy, the SCF status and the frontier pair
   integer, parameter :: ENTRIES_WITHOUT_PAIR = 3
      !! The same in a file from before the pair was recorded

   type :: checkpoint_t
      !! One checkpoint file, open for appending and holding what it loaded
      character(len=:), allocatable :: path
      logical :: active = .false.
      integer :: unit = 0
         !! Meaningful only while `active`; `newunit=` values are negative,
         !! so the sign of this says nothing about whether it is open.

      integer(int64) :: n_loaded = 0
      integer :: term_width = 0
         !! Entries in every term this file holds: the term list's row width and
         !! the displacement code after it. A term of any other length is
         !! refused rather than cut or padded.
      integer, allocatable :: terms(:, :)      !! (n_loaded, term_width), sorted
      real(dp), allocatable :: energies(:)
      integer, allocatable :: scf_status(:)
      real(dp), allocatable :: homo(:), lumo(:)
      logical, allocatable :: has_orbitals(:)

      logical :: keep_unconverged = .false.
         !! Whether a stored energy whose SCF did not converge may be reused
      logical :: told_unconverged = .false.
         !! Whether the log has said that one was not

      logical :: use_hdf5 = .false.
         !! Which backend is in use. Text holds one energy per record and
         !! needs no dependency, which is right for the screening passes that
         !! are the common case; HDF5 holds derivatives as well and is chosen
         !! when the driver needs them, or when the path asks for it by name.
      type(hdf5_checkpoint_t) :: h5
   contains
      procedure :: open => checkpoint_open
      procedure :: record => checkpoint_record
      procedure :: lookup => checkpoint_lookup
      procedure :: close => checkpoint_close
   end type checkpoint_t

contains

   subroutine checkpoint_open(this, path, fingerprint, term_width, energy_only, error, &
                              keep_unconverged)
      !! Load an existing checkpoint if there is one, then open for appending
      !!
      !! Refuses rather than starting fresh when the fingerprint disagrees.
      !! Overwriting would throw away hours of a run whose file was merely
      !! misnamed; ignoring it would splice its energies into a different
      !! calculation.
      class(checkpoint_t), intent(inout) :: this
      character(len=*), intent(in) :: path
      character(len=*), intent(in) :: fingerprint
      integer, intent(in) :: term_width
         !! Entries in each term that will be recorded and looked up. Its
         !! callers pass the width of the whole term list plus the displacement
         !! code, which is wider than `max_level + 1` only for a
         !! full-cluster-basis list.
      logical, intent(in) :: energy_only
         !! Whether this run computes energies alone
      type(error_t), intent(inout) :: error
      logical, intent(in), optional :: keep_unconverged
         !! `keywords.scf.allow_crap_scf`. Without it a stored term whose SCF did
         !! not converge is looked up as absent, so that it is computed again
         !! and stops the run if it fails again.

      logical :: exists, cut_short
      integer :: ios
      integer(int64) :: n_lines

      ! TODO(mqc): the width a file was written at is recorded nowhere, and it
      ! is not in the fingerprint of an ordinary run, so resuming a file at a
      ! different MBE level reads every line at the wrong width and finds no
      ! term. Counterpoise runs are safe: their fingerprint carries the level.
      this%path = trim(path)
      this%term_width = term_width
      this%keep_unconverged = .false.
      if (present(keep_unconverged)) this%keep_unconverged = keep_unconverged
      this%told_unconverged = .false.
      if (len_trim(path) == 0) return

      ! The backend is chosen, not configured. A run needing derivatives has to
      ! have HDF5, because a text line holds one energy and nothing else; an
      ! energy-only run gets text, which is crash-proof line by line and costs
      ! no dependency. A caller can still ask for HDF5 by naming the file .h5.
      this%use_hdf5 = (.not. energy_only) .or. ends_with(this%path, ".h5") &
                      .or. ends_with(this%path, ".hdf5")

      if (this%use_hdf5 .and. .not. hdf5_checkpoint_available()) then
         call error%set(ERROR_VALIDATION, "this run needs an HDF5 checkpoint -- a "// &
                        "derivative run, or a .h5 path -- and this build has none. "// &
                        "Configure with -DMQC_ENABLE_HDF5=ON, or run the energy "// &
                        "first and checkpoint that.")
         return
      end if

      if (this%use_hdf5) then
         call this%h5%open(this%path, fingerprint, term_width, error)
         if (error%has_error()) return
         this%active = .true.
         call logger%info("Checkpoint: HDF5 at "//this%path//" ("// &
                          to_char(this%h5%n_loaded)//" fragment(s) already done)")
         return
      end if

      inquire (file=this%path, exist=exists)
      if (exists) then
         call load_existing(this, fingerprint, n_lines, cut_short, error)
         if (error%has_error()) return
         call logger%info("Checkpoint: resuming from "//this%path//" with "// &
                          to_char(this%n_loaded)//" fragment(s) already done")
         open (newunit=this%unit, file=this%path, status="old", position="append", &
               action="write", iostat=ios)
         if (ios == 0 .and. cut_short) then
            ! Or the next record would go on where the last one was cut, and
            ! the two would be read as one. The word keeps what is there from
            ! being a record of its own; a header is whole or was refused.
            if (n_lines > 1) then
               write (this%unit, "(a)") CUT_SHORT_MARK
               call logger%warning("Checkpoint: the last record of "//this%path// &
                                   " was cut short and is computed again")
            else
               write (this%unit, "(a)") ""
            end if
            flush (this%unit)
         end if
      else
         open (newunit=this%unit, file=this%path, status="new", action="write", iostat=ios)
         if (ios == 0) then
            write (this%unit, "(a)") MAGIC//trim(fingerprint)
            flush (this%unit)
         end if
         call logger%info("Checkpoint: recording to "//this%path)
      end if

      if (ios /= 0) then
         call error%set(ERROR_IO, "could not open checkpoint "//this%path)
         return
      end if
      this%active = .true.
   end subroutine checkpoint_open

   subroutine load_existing(this, fingerprint, n_lines, cut_short, error)
      !! Read the header and every complete line
      class(checkpoint_t), intent(inout) :: this
      character(len=*), intent(in) :: fingerprint
      integer(int64), intent(out) :: n_lines   !! The header among them
      logical, intent(out) :: cut_short
         !! Whether the last line has no end. It is not read.
      type(error_t), intent(inout) :: error

      integer :: unit, ios, level, islot, capacity, n_entries
      logical :: last_was_taken
      integer(int64) :: n
      character(len=:), allocatable :: line
      character(len=:), allocatable :: stored
      integer :: row(this%term_width)
      real(dp) :: energy
      integer :: status_code
      real(dp) :: homo_in, lumo_in
      integer :: orbitals_in

      n_lines = 0
      cut_short = ends_without_newline(this%path)
      open (newunit=unit, file=this%path, status="old", action="read", iostat=ios)
      if (ios /= 0) then
         call error%set(ERROR_IO, "could not read checkpoint "//this%path)
         return
      end if

      call read_record(unit, line, ios)
      if (ios /= 0 .or. index(line, MAGIC) /= 1) then
         close (unit)
         call error%set(ERROR_VALIDATION, this%path//" is not a checkpoint file")
         return
      end if
      stored = trim(adjustl(line(len(MAGIC) + 1:)))
      if (stored /= trim(fingerprint)) then
         close (unit)
         call error%set(ERROR_VALIDATION, "checkpoint "//this%path//" was written by a "// &
                        "different calculation, or by an older version of this program "// &
                        "(fingerprint "//stored//", this run is "//trim(fingerprint)//"). "// &
                        "Its energies may belong to another geometry, basis or setting; "// &
                        "reusing them could give a converged total for neither. Point "// &
                        "system.checkpoint at another file, or delete this one.")
         return
      end if

      capacity = 1024
      allocate (this%terms(capacity, this%term_width))
      allocate (this%energies(capacity))
      allocate (this%scf_status(capacity))
      allocate (this%homo(capacity), this%lumo(capacity), this%has_orbitals(capacity))
      n = 0
      n_lines = 1
      last_was_taken = .false.

      do
         call read_record(unit, line, ios)
         if (ios /= 0) exit
         n_lines = n_lines + 1
         last_was_taken = .false.
         ! A record has as many entries as were written, no fewer and no more:
         ! an older version went on writing where a killed job had stopped, and
         ! the first entries of such a line read as a record with a cut energy.
         n_entries = count_entries(line)
         if (n_entries /= this%term_width + ENTRIES_BESIDE_TERM .and. &
             n_entries /= this%term_width + ENTRIES_WITHOUT_PAIR) cycle
         ! Orbitals are read separately so a checkpoint written before this
         ! column existed still loads -- it simply has no frontier pair.
         orbitals_in = 0
         homo_in = 0.0_dp
         lumo_in = 0.0_dp
         read (line, *, iostat=ios) level, (row(islot), islot=1, this%term_width), &
            energy, status_code, orbitals_in, homo_in, lumo_in
         if (n_entries == this%term_width + ENTRIES_WITHOUT_PAIR) then
            orbitals_in = 0
            read (line, *, iostat=ios) level, (row(islot), islot=1, this%term_width), &
               energy, status_code
         end if
         if (ios /= 0) cycle
         if (level < 1 .or. level /= count(row > 0)) cycle

         n = n + 1
         if (n > capacity) call grow(this, capacity)
         this%terms(n, :) = row
         this%energies(n) = energy
         this%scf_status(n) = status_code
         this%homo(n) = homo_in
         this%lumo(n) = lumo_in
         this%has_orbitals(n) = (orbitals_in /= 0)
         last_was_taken = .true.
      end do
      close (unit)
      ! Without its end nothing says that a line's last number has all its
      ! digits, whether or not it reads as a record.
      if (cut_short .and. last_was_taken) n = n - 1

      this%n_loaded = n
      call sort_terms(this)
   end subroutine load_existing

   function ends_without_newline(path) result(cut)
      !! Whether a file stops in the middle of a line
      character(len=*), intent(in) :: path
      logical :: cut

      character(len=1) :: last
      integer(int64) :: n_bytes
      integer :: unit, ios

      cut = .false.
      open (newunit=unit, file=path, status="old", action="read", access="stream", &
            form="unformatted", iostat=ios)
      if (ios /= 0) return
      inquire (unit=unit, size=n_bytes)
      if (n_bytes > 0) then
         read (unit, pos=n_bytes, iostat=ios) last
         cut = ios == 0 .and. last /= new_line(last)
      end if
      close (unit)
   end function ends_without_newline

   pure function count_entries(line) result(n)
      !! How many blank-separated entries a line has
      character(len=*), intent(in) :: line
      integer :: n

      integer :: i
      logical :: inside

      n = 0
      inside = .false.
      do i = 1, len(line)
         if (line(i:i) == " ") then
            inside = .false.
         else if (.not. inside) then
            inside = .true.
            n = n + 1
         end if
      end do
   end function count_entries

   subroutine read_record(unit, line, ios)
      !! The next line of a text file, of whatever length
      !!
      !! A record holds the whole term, so its length grows with the width of
      !! the term list and no fixed buffer is long enough for every list.
      !! `ios` is zero for a line read, including a last line with no newline,
      !! and the end-of-file code when there is nothing left.
      integer, intent(in) :: unit
      character(len=:), allocatable, intent(out) :: line
      integer, intent(out) :: ios

      integer, parameter :: CHUNK = 256
      character(len=CHUNK) :: piece
      integer :: n_read

      line = ""
      do
         read (unit, "(a)", advance="no", size=n_read, iostat=ios) piece
         line = line//piece(1:n_read)
         if (ios /= 0) exit
      end do
      if (is_iostat_eor(ios)) then
         ios = 0
      else if (is_iostat_end(ios) .and. len(line) > 0) then
         ios = 0
      end if
   end subroutine read_record

   subroutine grow(this, capacity)
      !! Double the loaded arrays
      class(checkpoint_t), intent(inout) :: this
      integer, intent(inout) :: capacity

      integer, allocatable :: t(:, :), s(:)
      real(dp), allocatable :: e(:)

      allocate (t(2*capacity, this%term_width))
      allocate (e(2*capacity))
      allocate (s(2*capacity))
      t(1:capacity, :) = this%terms
      e(1:capacity) = this%energies
      s(1:capacity) = this%scf_status
      call move_alloc(t, this%terms)
      call move_alloc(e, this%energies)
      call move_alloc(s, this%scf_status)
      block
         real(dp), allocatable :: h(:), l(:)
         logical, allocatable :: o(:)
         allocate (h(2*capacity), l(2*capacity), o(2*capacity))
         h(1:capacity) = this%homo
         l(1:capacity) = this%lumo
         o(1:capacity) = this%has_orbitals
         call move_alloc(h, this%homo)
         call move_alloc(l, this%lumo)
         call move_alloc(o, this%has_orbitals)
      end block
      capacity = 2*capacity
   end subroutine grow

   subroutine checkpoint_record(this, term, energy, scf_status, n_atoms, gradient, hessian, &
                                homo, lumo, has_orbitals)
      !! Append one finished fragment, and make it survive a kill
      !!
      !! Flushed every time. A buffered checkpoint is a checkpoint that loses
      !! whatever was in the buffer, which is precisely the work a resume most
      !! wants back.
      class(checkpoint_t), intent(inout) :: this
      integer, intent(in) :: term(:)
      real(dp), intent(in) :: energy
      integer, intent(in) :: scf_status
      integer, intent(in), optional :: n_atoms
         !! Atoms in the fragment, caps included. Needed to give a stored
         !! gradient its shape back; ignored by the text backend.
      real(dp), intent(in), optional :: gradient(:, :)
      real(dp), intent(in), optional :: hessian(:, :)
      real(dp), intent(in), optional :: homo, lumo
      logical, intent(in), optional :: has_orbitals
         !! Whether the method reported a frontier pair. A flag rather than
         !! omitted values, so a resumed fragment does not come back claiming a
         !! gap of zero.

      integer :: level, islot, natoms_local
      logical :: orbitals_out

      if (.not. this%active) return
      call require_term_width(this, term)

      if (this%use_hdf5) then
         natoms_local = 0
         if (present(n_atoms)) natoms_local = n_atoms
         if (present(gradient) .and. present(hessian)) then
            call this%h5%record(term, energy, scf_status, natoms_local, gradient, hessian)
         else if (present(gradient)) then
            call this%h5%record(term, energy, scf_status, natoms_local, gradient=gradient)
         else if (present(hessian)) then
            call this%h5%record(term, energy, scf_status, natoms_local, hessian=hessian)
         else
            call this%h5%record(term, energy, scf_status, natoms_local)
         end if
         return
      end if
      level = count(term > 0)
      write (this%unit, "(i0,*(1x,i0))", advance="no") level, &
         (term(islot), islot=1, this%term_width)
      write (this%unit, "(1x,es24.16,1x,i0)", advance="no") energy, scf_status
      orbitals_out = .false.
      if (present(has_orbitals)) orbitals_out = has_orbitals
      if (orbitals_out .and. present(homo) .and. present(lumo)) then
         write (this%unit, "(1x,i0,2(1x,es24.16))") 1, homo, lumo
      else
         write (this%unit, "(1x,i0,2(1x,es24.16))") 0, 0.0_dp, 0.0_dp
      end if
      flush (this%unit)
   end subroutine checkpoint_record

   subroutine checkpoint_lookup(this, term, found, energy, scf_status, n_atoms, gradient, &
                                hessian, homo, lumo, has_orbitals)
      !! Is this term already done, and with what energy
      !!
      !! Bisection over the sorted load rather than a scan: a resume asks this
      !! once per term, so a linear search would be quadratic in the term list.
      class(checkpoint_t), intent(inout) :: this
      integer, intent(in) :: term(:)
      logical, intent(out) :: found
      real(dp), intent(out) :: energy
      integer, intent(out) :: scf_status
      integer, intent(out), optional :: n_atoms
      real(dp), allocatable, intent(out), optional :: gradient(:, :)
      real(dp), allocatable, intent(out), optional :: hessian(:, :)
      real(dp), intent(out), optional :: homo, lumo
      logical, intent(out), optional :: has_orbitals

      integer(int64) :: lo, hi, mid
      integer :: order, natoms_local

      found = .false.
      energy = 0.0_dp
      scf_status = SCF_UNKNOWN
      if (present(n_atoms)) n_atoms = 0
      if (present(homo)) homo = 0.0_dp
      if (present(lumo)) lumo = 0.0_dp
      if (present(has_orbitals)) has_orbitals = .false.

      if (this%use_hdf5) then
         call require_term_width(this, term)
         if (present(gradient) .and. present(hessian)) then
            call this%h5%lookup(term, found, energy, scf_status, natoms_local, &
                                gradient=gradient, hessian=hessian)
         else if (present(gradient)) then
            call this%h5%lookup(term, found, energy, scf_status, natoms_local, gradient=gradient)
         else if (present(hessian)) then
            call this%h5%lookup(term, found, energy, scf_status, natoms_local, hessian=hessian)
         else
            call this%h5%lookup(term, found, energy, scf_status, natoms_local)
         end if
         if (present(n_atoms)) n_atoms = natoms_local
         if (refused_unconverged(this, found, scf_status)) found = .false.
         return
      end if

      if (this%n_loaded <= 0) return
      call require_term_width(this, term)

      lo = 1
      hi = this%n_loaded
      do while (lo <= hi)
         mid = (lo + hi)/2
         order = compare(this%terms(mid, :), term, this%term_width)
         if (order == 0) then
            ! A term computed again was appended again, and the sort is stable:
            ! the last of equal terms is the newest.
            do while (mid < this%n_loaded)
               if (compare(this%terms(mid + 1, :), term, this%term_width) /= 0) exit
               mid = mid + 1
            end do
            found = .true.
            energy = this%energies(mid)
            scf_status = this%scf_status(mid)
            if (present(homo)) homo = this%homo(mid)
            if (present(lumo)) lumo = this%lumo(mid)
            if (present(has_orbitals)) has_orbitals = this%has_orbitals(mid)
            if (refused_unconverged(this, found, scf_status)) found = .false.
            return
         end if
         if (order < 0) then
            lo = mid + 1
         else
            hi = mid - 1
         end if
      end do
   end subroutine checkpoint_lookup

   function refused_unconverged(this, found, scf_status) result(refused)
      !! Whether a stored term is one this run would have stopped on
      class(checkpoint_t), intent(inout) :: this
      logical, intent(in) :: found
      integer, intent(in) :: scf_status
      logical :: refused

      refused = found .and. scf_status == SCF_NOT_CONVERGED .and. .not. this%keep_unconverged
      if (.not. refused .or. this%told_unconverged) return
      this%told_unconverged = .true.
      call logger%warning("Checkpoint: "//this%path//" holds fragments whose SCF did not "// &
                          "converge, and keywords.scf.allow_crap_scf is off. They are "// &
                          "computed again.")
   end function refused_unconverged

   subroutine require_term_width(this, term)
      !! Stop on a term that is not as long as the file's terms
      !!
      !! A longer term would match on its first `term_width` entries and so
      !! find the wrong row; a shorter one would be read past its end.
      class(checkpoint_t), intent(in) :: this
      integer, intent(in) :: term(:)

      if (size(term) == this%term_width) return
      call logger%error("checkpoint: a term of "//to_char(size(term))//" entries was offered to a "// &
                        "file whose terms have "//to_char(this%term_width))
      error stop "checkpoint term width mismatch"
   end subroutine require_term_width

   pure function compare(a, b, n) result(order)
      !! Lexicographic order on two zero-padded monomer rows
      integer, intent(in) :: a(:), b(:)
      integer, intent(in) :: n
      integer :: order

      integer :: i

      order = 0
      do i = 1, n
         if (a(i) < b(i)) then
            order = -1
            return
         end if
         if (a(i) > b(i)) then
            order = 1
            return
         end if
      end do
   end function compare

   subroutine sort_terms(this)
      !! Insertion sort by monomer tuple
      ! TODO(mqc): quadratic in the number of loaded entries, which is however
      ! many fragments a previous run finished. A resume of a large screening
      ! pass pays it once, before any work starts, with nothing in the log to
      ! say what it is doing.
      class(checkpoint_t), intent(inout) :: this

      integer(int64) :: i, j
      integer :: key_term(this%term_width)
      integer :: key_status
      real(dp) :: key_energy
      real(dp) :: key_homo, key_lumo
      logical :: key_orbitals

      do i = 2, this%n_loaded
         key_term = this%terms(i, :)
         key_energy = this%energies(i)
         key_status = this%scf_status(i)
         key_homo = this%homo(i)
         key_lumo = this%lumo(i)
         key_orbitals = this%has_orbitals(i)
         j = i - 1
         do while (j >= 1)
            if (compare(this%terms(j, :), key_term, this%term_width) <= 0) exit
            this%terms(j + 1, :) = this%terms(j, :)
            this%energies(j + 1) = this%energies(j)
            this%scf_status(j + 1) = this%scf_status(j)
            this%homo(j + 1) = this%homo(j)
            this%lumo(j + 1) = this%lumo(j)
            this%has_orbitals(j + 1) = this%has_orbitals(j)
            j = j - 1
         end do
         this%terms(j + 1, :) = key_term
         this%energies(j + 1) = key_energy
         this%scf_status(j + 1) = key_status
         this%homo(j + 1) = key_homo
         this%lumo(j + 1) = key_lumo
         this%has_orbitals(j + 1) = key_orbitals
      end do
   end subroutine sort_terms

   subroutine checkpoint_close(this)
      !! Close the file. Loaded entries stay readable.
      class(checkpoint_t), intent(inout) :: this

      if (this%use_hdf5) then
         call this%h5%close()
      else if (this%active) then
         ! Guarded on `active`, not on `this%unit >= 0`: `newunit=` hands back
         ! *negative* unit numbers, so that test is never true and the file is
         ! never closed. One run does not notice, since the process closes it;
         ! a session runs many calculations in one process, and the second one
         ! asking for the same checkpoint gets "already opened on another unit"
         ! instead of a resume.
         close (this%unit)
      end if
      this%active = .false.
      this%unit = 0
   end subroutine checkpoint_close

end module mqc_checkpoint
