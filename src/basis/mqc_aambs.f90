!! The accurate atomic minimal basis, and the orbital-space dimensions it fixes
module mqc_aambs
   !! The quasi-atomic orbital analysis projects molecular orbitals onto free-atom
   !! minimal-basis orbitals. This module owns that basis and the counting that
   !! comes with it: how many minimal-basis orbitals a molecule has, how many of
   !! them are chemical core, and therefore how many valence-virtual orbitals have
   !! to be recovered from the virtual space.
   use pic_types, only: dp
   use mqc_error, only: error_t, ERROR_IO, ERROR_VALIDATION
   use mqc_basis_utils, only: basis_search_path
   use json_module, only: json_file
   use pic_io, only: to_char
   use pic_ascii, only: to_lower
   implicit none
   private

   public :: aambs_file            !! Locate aambs.json
   public :: aambs_element_counts  !! Chemical core and valence orbital counts for one Z
   public :: aambs_dimensions      !! The minimal-basis dimensions of a whole molecule
   public :: aambs_dimensions_t
   public :: aambs_shell_labels  !! Principal and angular numbers, per minimal-basis function
   public :: aambs_set_name      !! The set a deck asked for, or the default
   public :: aambs_set_hamiltonian  !! Which one-electron Hamiltonian a set was made with
   public :: aambs_correlating_set  !! The companion set of atomic correlating shells
   public :: aambs_holds_element    !! Whether a set has shells for one Z
   public :: aambs_free_atom        !! The free atom a set was generated from
   public :: aambs_free_atom_t
   public :: AAMBS_DEFAULT_SET, AAMBS_MAX_SET_NAME
   public :: AAMBS_HAMILTONIAN_NONRELATIVISTIC, AAMBS_HAMILTONIAN_SFX2C1E

   character(len=*), parameter :: AAMBS_DEFAULT_SET = "aambs"
      !! The table transcribed from GAMESS, `basis_sets/aambs/aambs.json`.
      !! Every other set is a file beside it, named `<set>.json`, written by
      !! `tools/aambs/generate_aambs.py`.

   character(len=*), parameter :: AAMBS_HAMILTONIAN_NONRELATIVISTIC = "none"
   character(len=*), parameter :: AAMBS_HAMILTONIAN_SFX2C1E = "sfx2c1e"
      !! The two values of a set's top-level `relativistic` field, spelled as
      !! `model.relativistic` spells them. A file without the field is
      !! non-relativistic.

   integer, parameter :: MAX_Z = 54
      !! The transcribed non-relativistic table covers hydrogen to xenon. A
      !! generated set covers whatever elements its file holds.

   integer, parameter :: AAMBS_MAX_SET_NAME = 64
      !! Longest set name accepted, which is a file stem.

   type :: aambs_free_atom_t
      !! The free atom a generated set's shells are the orbitals of
      !!
      !! The lowest term of the element in those orbitals: the reference an
      !! energy of formation is balanced against when the molecule is
      !! multiconfigurational, in place of an unrestricted Hartree-Fock atom.
      !! The orbitals are the set's own shells and are not repeated here.
      logical :: available = .false.
         !! False for a set that records no free atoms, as the transcribed
         !! table does not; nothing else is then set.
      character(len=:), allocatable :: term
         !! Russell-Saunders label of the state, `3P` for carbon
      real(dp) :: energy = 0.0_dp
         !! Total energy of that term in the set's orbitals, hartree. For an
         !! element whose shells were optimised for an average over several
         !! terms this is above the energy the term has in its own orbitals.
      logical :: has_kinetic = .false.
         !! Whether `kinetic` and `potential` were recorded. Not for a
         !! scalar-relativistic set, where the generator does not split them.
      real(dp) :: kinetic = 0.0_dp     !! `<T>`, hartree
      real(dp) :: potential = 0.0_dp   !! `<V> = energy - kinetic`, hartree
   end type aambs_free_atom_t

   type :: aambs_dimensions_t
      !! Every orbital-space dimension the QUAO construction needs
      integer :: n_mbs = 0        !! Minimal-basis orbitals, summed over atoms
      integer :: n_core = 0       !! Chemical-core orbitals, summed over atoms
      integer :: n_valence = 0    !! `n_mbs - n_core`
      integer :: n_occupied = 0
         !! Occupied molecular orbitals, singly occupied ones included
      integer :: n_valocc = 0     !! Occupied that are not core, `n_occupied - n_core`
      integer :: n_vvo = 0        !! Valence-virtual orbitals to recover, `n_mbs - n_occupied`
   end type aambs_dimensions_t

contains

   subroutine aambs_shell_labels(atomic_numbers, atom_of, principal, angular, error, set)
      !! Which atom, shell and angular momentum each minimal-basis function is
      !!
      !! In the order `build_aambs_molecule` lays them out -- atoms outermost,
      !! then the element's shells in the order `aambs.json` lists them, then
      !! `2l+1` functions per shell. That ordering is an invariant of the basis
      !! file, not of this routine.
      !!
      !! The principal quantum number is in the file and in nothing else:
      !! libcint has no notion of a `2p` as opposed to a `3p`.
      integer, intent(in) :: atomic_numbers(:)
      integer, allocatable, intent(out) :: atom_of(:)     !! 1-based atom index
      integer, allocatable, intent(out) :: principal(:)   !! n
      integer, allocatable, intent(out) :: angular(:)     !! l
      type(error_t), intent(inout) :: error
      character(len=*), intent(in), optional :: set
         !! Which minimal basis; absent is the default set

      type(json_file) :: json
      character(len=:), allocatable :: path, key
      integer, allocatable :: shell_n(:), shell_l(:)
      integer :: iatom, ishell, icomp, total, cursor, n_shells
      logical :: found
      ! TODO(mqc): `key`, `n_shells` and `found` are declared here and never
      ! used.

      if (error%has_error()) return
      call aambs_file(path, error, set)
      if (error%has_error()) return
      call json%initialize()
      call json%load_file(filename=path)
      if (json%failed()) then
         call error%set(ERROR_IO, "could not read the atomic minimal basis at "//path)
         call json%destroy()
         return
      end if

      ! Two passes: the first counts so the arrays can be sized exactly, the
      ! second fills them.
      total = 0
      do iatom = 1, size(atomic_numbers)
         call element_shells(json, atomic_numbers(iatom), shell_n, shell_l, error)
         if (error%has_error()) then
            call json%destroy()
            return
         end if
         do ishell = 1, size(shell_l)
            total = total + 2*shell_l(ishell) + 1
         end do
      end do

      allocate (atom_of(total), principal(total), angular(total))
      cursor = 0
      do iatom = 1, size(atomic_numbers)
         call element_shells(json, atomic_numbers(iatom), shell_n, shell_l, error)
         if (error%has_error()) then
            call json%destroy()
            return
         end if
         do ishell = 1, size(shell_l)
            do icomp = 1, 2*shell_l(ishell) + 1
               cursor = cursor + 1
               atom_of(cursor) = iatom
               principal(cursor) = shell_n(ishell)
               angular(cursor) = shell_l(ishell)
            end do
         end do
      end do

      call json%destroy()
   end subroutine aambs_shell_labels

   subroutine element_shells(json, atomic_number, shell_n, shell_l, error)
      !! The principal and angular numbers of one element's shells, in file order
      type(json_file), intent(inout) :: json
      integer, intent(in) :: atomic_number
      integer, allocatable, intent(out) :: shell_n(:), shell_l(:)
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: key
      integer, allocatable :: momenta(:)
      integer :: ishell, value
      logical :: found

      if (error%has_error()) return
      if (allocated(shell_n)) deallocate (shell_n)
      if (allocated(shell_l)) deallocate (shell_l)
      allocate (shell_n(0), shell_l(0))

      ishell = 0
      do
         ishell = ishell + 1
         key = "elements."//to_char(atomic_number)//".electron_shells("// &
               to_char(ishell)//")"
         call json%get(key//".n", value, found)
         if (.not. found) exit
         shell_n = [shell_n, value]
         call json%get(key//".angular_momentum", momenta, found)
         if (.not. found .or. size(momenta) /= 1) then
            call error%set(ERROR_VALIDATION, "shell "//to_char(ishell)//" of Z = "// &
                           to_char(atomic_number)//" in the atomic minimal basis "// &
                           "does not carry exactly one angular momentum. Every "// &
                           "free-atom shell should.")
            return
         end if
         shell_l = [shell_l, momenta(1)]
      end do

      if (size(shell_l) == 0) then
         call error%set(ERROR_VALIDATION, "Z = "//to_char(atomic_number)// &
                        " has no shells in the atomic minimal basis.")
      end if
   end subroutine element_shells

   pure function aambs_set_name(set) result(name)
      !! The set to read: the one asked for, lower-cased, or the default
      character(len=*), intent(in), optional :: set
      character(len=:), allocatable :: name

      name = AAMBS_DEFAULT_SET
      if (.not. present(set)) return
      if (len_trim(set) == 0) return
      name = to_lower(trim(adjustl(set)))
   end function aambs_set_name

   pure function is_set_name(name) result(valid)
      !! Whether a set name can be a file stem: letters, digits, `-`, `_`, `.`
      character(len=*), intent(in) :: name
      logical :: valid

      valid = len(name) >= 1 .and. len(name) <= AAMBS_MAX_SET_NAME
      if (.not. valid) return
      valid = verify(name, "abcdefghijklmnopqrstuvwxyz0123456789-_.") == 0
      if (.not. valid) return
      ! No leading dot and no "..", so the name cannot leave the directory.
      valid = name(1:1) /= "." .and. index(name, "..") == 0
   end function is_set_name

   subroutine aambs_file(filename, error, set)
      !! Locate `aambs/<set>.json` on the basis search path
      ! In a subdirectory rather than beside the other basis sets:
      ! `mqc_extract_basis_sets` deletes any `*.json` under `basis_sets/` that
      ! `MQC_BASIS_SETS` does not name, and these files are tracked rather than
      ! extracted. Written `*.json` under `basis_sets/` rather than the other
      ! way round because CMake's Ninja generator preprocesses every Fortran
      ! source to scan module dependencies, and `cpp` reads a literal
      ! slash-star as the start of a C comment that never closes.
      character(len=:), allocatable, intent(out) :: filename
      type(error_t), intent(out) :: error
      character(len=*), intent(in), optional :: set
         !! Which minimal basis; absent is the default set

      character(len=:), allocatable :: directories(:)
      character(len=:), allocatable :: candidate, tried, name
      logical :: exists
      integer :: idir

      name = aambs_set_name(set)
      if (.not. is_set_name(name)) then
         call error%set(ERROR_VALIDATION, "'"//name//"' cannot name an atomic minimal "// &
                        "basis: a set is a file basis_sets/aambs/<name>.json, and the "// &
                        "name may hold letters, digits, '-', '_' and '.' only.")
         return
      end if

      directories = basis_search_path()
      tried = ""
      do idir = 1, size(directories)
         candidate = trim(directories(idir))//"/aambs/"//name//".json"
         inquire (file=candidate, exist=exists)
         if (exists) then
            filename = candidate
            return
         end if
         if (len(tried) > 0) tried = tried//", "
         tried = tried//candidate
      end do

      if (name == AAMBS_DEFAULT_SET) then
         call error%set(ERROR_IO, "the accurate atomic minimal basis was not found. "// &
                        "Tried "//tried//". It ships as basis_sets/aambs/aambs.json and "// &
                        "is tracked rather than extracted, so a missing file means the "// &
                        "checkout is incomplete rather than that a basis was not requested.")
      else
         call error%set(ERROR_IO, "there is no atomic minimal basis '"//name//"'. Tried "// &
                        tried//". The sets that ship are the files under "// &
                        "basis_sets/aambs/; properties.bonding_analysis.minimal_basis "// &
                        "names one by its file stem, and tools/aambs/generate_aambs.py "// &
                        "writes new ones.")
      end if
   end subroutine aambs_file

   subroutine open_set(json, path, error, set)
      !! Load a set's file, or say which file could not be read
      type(json_file), intent(inout) :: json
      character(len=:), allocatable, intent(out) :: path
      type(error_t), intent(inout) :: error
      character(len=*), intent(in), optional :: set

      type(error_t) :: file_error

      if (error%has_error()) return
      call aambs_file(path, file_error, set)
      if (file_error%has_error()) then
         error = file_error
         return
      end if
      call json%initialize()
      call json%load_file(filename=path)
      if (json%failed()) then
         call error%set(ERROR_IO, "could not read the atomic minimal basis at "//path)
         call json%destroy()
      end if
   end subroutine open_set

   subroutine aambs_set_hamiltonian(hamiltonian, error, set)
      !! The one-electron Hamiltonian a set's free atoms were solved with
      !!
      !! `AAMBS_HAMILTONIAN_NONRELATIVISTIC` or `AAMBS_HAMILTONIAN_SFX2C1E`,
      !! from the file's top-level `relativistic` field. Free-atom orbitals
      !! from one Hamiltonian do not describe the core of a molecule solved
      !! with the other, so the analysis compares this with the molecule's.
      character(len=:), allocatable, intent(out) :: hamiltonian
      type(error_t), intent(inout) :: error
      character(len=*), intent(in), optional :: set

      type(json_file) :: json
      character(len=:), allocatable :: path, text
      logical :: found

      hamiltonian = AAMBS_HAMILTONIAN_NONRELATIVISTIC
      if (error%has_error()) return
      call open_set(json, path, error, set)
      if (error%has_error()) return
      call json%get("relativistic", text, found)
      call json%destroy()
      if (.not. found) return

      select case (trim(adjustl(text)))
      case (AAMBS_HAMILTONIAN_NONRELATIVISTIC)
         hamiltonian = AAMBS_HAMILTONIAN_NONRELATIVISTIC
      case (AAMBS_HAMILTONIAN_SFX2C1E)
         hamiltonian = AAMBS_HAMILTONIAN_SFX2C1E
      case default
         call error%set(ERROR_VALIDATION, "the atomic minimal basis at "//path// &
                        " says it was made with the Hamiltonian '"//trim(text)// &
                        "'; '"//AAMBS_HAMILTONIAN_NONRELATIVISTIC//"' and '"// &
                        AAMBS_HAMILTONIAN_SFX2C1E//"' are the ones understood.")
      end select
   end subroutine aambs_set_hamiltonian

   subroutine aambs_holds_element(atomic_number, holds, error, set)
      !! Whether a set's file has at least one shell for an element
      !!
      !! A correlating basis does not hold every element its minimal basis
      !! does: an atom with one valence electron has no valence correlation,
      !! and so no correlating shell of its own.
      integer, intent(in) :: atomic_number
      logical, intent(out) :: holds
      type(error_t), intent(inout) :: error
      character(len=*), intent(in), optional :: set

      type(json_file) :: json
      character(len=:), allocatable :: path
      integer, allocatable :: momenta(:)

      holds = .false.
      if (error%has_error()) return
      call open_set(json, path, error, set)
      if (error%has_error()) return
      call json%get("elements."//to_char(atomic_number)// &
                    ".electron_shells(1).angular_momentum", momenta, holds)
      call json%destroy()
   end subroutine aambs_holds_element

   subroutine aambs_free_atom(atomic_number, atom, error, set)
      !! The free atom one element of a set was generated from
      !!
      !! From the element's `free_atom` block, which the generator writes and
      !! the transcribed table does not have. `atom%available` says which.
      integer, intent(in) :: atomic_number
      type(aambs_free_atom_t), intent(out) :: atom
      type(error_t), intent(inout) :: error
      character(len=*), intent(in), optional :: set

      type(json_file) :: json
      character(len=:), allocatable :: path, key, text
      logical :: found, found_kinetic, found_potential

      if (error%has_error()) return
      call open_set(json, path, error, set)
      if (error%has_error()) return

      key = "elements."//to_char(atomic_number)//".free_atom"
      call json%get(key//".energy", atom%energy, found)
      if (found) then
         atom%available = .true.
         call json%get(key//".term", text, found)
         if (found) atom%term = text
         call json%get(key//".kinetic", atom%kinetic, found_kinetic)
         call json%get(key//".potential", atom%potential, found_potential)
         atom%has_kinetic = found_kinetic .and. found_potential
      end if
      ! A key that is not there leaves json-fortran in a failed state, which
      ! is the expected outcome here and not an error of the file.
      call json%destroy()
   end subroutine aambs_free_atom

   subroutine aambs_correlating_set(companion, error, set)
      !! The set holding a minimal basis's atomic correlating shells, if any
      !!
      !! A correlated minimal basis comes with a second file, in the same
      !! directory and the same schema, whose shells are the atomic natural
      !! orbitals that follow the minimal ones: the functions a molecule's
      !! correlating orbitals are assigned to atoms with. The minimal file
      !! names it in its top-level `correlating_basis`. Returned as a set name,
      !! for `aambs_file`; zero length when the set has none, which every
      !! uncorrelated set is.
      character(len=:), allocatable, intent(out) :: companion
      type(error_t), intent(inout) :: error
      character(len=*), intent(in), optional :: set

      type(json_file) :: json
      character(len=:), allocatable :: path, text
      logical :: found

      companion = ""
      if (error%has_error()) return
      call open_set(json, path, error, set)
      if (error%has_error()) return
      call json%get("correlating_basis", text, found)
      call json%destroy()
      if (.not. found) return
      companion = aambs_set_name(text)
      if (.not. is_set_name(companion)) then
         call error%set(ERROR_VALIDATION, "the atomic minimal basis at "//path// &
                        " names '"//companion//"' as its correlating basis, which "// &
                        "cannot be a file stem under basis_sets/aambs/.")
         companion = ""
      end if
   end subroutine aambs_correlating_set

   subroutine aambs_element_counts(atomic_number, n_core, n_valence, error, set)
      !! Chemical-core and valence orbital counts for one element
      integer, intent(in) :: atomic_number
      integer, intent(out) :: n_core
      integer, intent(out) :: n_valence
      type(error_t), intent(inout) :: error
      character(len=*), intent(in), optional :: set
         !! Which minimal basis; absent is the default set

      type(json_file) :: json
      character(len=:), allocatable :: path, key, name
      logical :: found_core, found_valence

      n_core = 0
      n_valence = 0
      if (error%has_error()) return

      name = aambs_set_name(set)
      if (name == AAMBS_DEFAULT_SET .and. (atomic_number < 1 .or. atomic_number > MAX_Z)) then
         call error%set(ERROR_VALIDATION, "the accurate atomic minimal basis covers "// &
                        "hydrogen to xenon (Z = 1 to "//to_char(MAX_Z)//"); Z = "// &
                        to_char(atomic_number)//" is outside it. GAMESS switches to a "// &
                        "relativistic table here, which is not shipped -- refused rather "// &
                        "than run against a basis that does not describe the atom.")
         return
      end if

      call open_set(json, path, error, set)
      if (error%has_error()) return

      key = "elements."//to_char(atomic_number)
      call json%get(key//".n_core_orbitals", n_core, found_core)
      call json%get(key//".n_valence_orbitals", n_valence, found_valence)
      call json%destroy()

      if (.not. (found_core .and. found_valence)) then
         if (name == AAMBS_DEFAULT_SET) then
            call error%set(ERROR_IO, "the atomic minimal basis has no orbital counts for "// &
                           "Z = "//to_char(atomic_number)//". These are not Basis Set "// &
                           "Exchange fields; they are added by the extraction and the "// &
                           "construction cannot proceed without them.")
         else
            call error%set(ERROR_VALIDATION, "the atomic minimal basis '"//name// &
                           "' has no element Z = "//to_char(atomic_number)//", or holds "// &
                           "it without n_core_orbitals and n_valence_orbitals. A "// &
                           "generated set leaves out an element whose free atom did "// &
                           "not converge rather than filling it in another way; "// &
                           "see basis_sets/aambs/PROVENANCE.md for which.")
         end if
         n_core = 0
         n_valence = 0
      end if
   end subroutine aambs_element_counts

   subroutine aambs_dimensions(atomic_numbers, n_electrons, dims, error, set, multiplicity)
      !! The orbital-space dimensions of a molecule in the minimal basis
      !!
      !! A molecule with more occupied orbitals than its minimal basis has room
      !! for gives a negative `n_vvo`; that is refused here rather than
      !! propagated into an allocate.
      integer, intent(in) :: atomic_numbers(:)
      integer, intent(in) :: n_electrons
      type(aambs_dimensions_t), intent(out) :: dims
      type(error_t), intent(inout) :: error
      character(len=*), intent(in), optional :: set
         !! Which minimal basis; absent is the default set
      integer, intent(in), optional :: multiplicity
         !! `2S+1` of a high-spin reference whose singly occupied orbitals are
         !! counted with the occupied ones. Absent is a closed shell.

      integer :: iatom, core, valence, unpaired

      if (error%has_error()) return
      unpaired = 0
      if (present(multiplicity)) unpaired = multiplicity - 1

      if (unpaired < 0 .or. unpaired > n_electrons .or. &
          (unpaired > 0 .and. mod(n_electrons - unpaired, 2) /= 0)) then
         call error%set(ERROR_VALIDATION, to_char(n_electrons)//" electrons cannot "// &
                        "have multiplicity "//to_char(unpaired + 1)//".")
         return
      end if
      if (unpaired == 0 .and. mod(n_electrons, 2) /= 0) then
         call error%set(ERROR_VALIDATION, "the quasi-atomic analysis is closed shell: "// &
                        to_char(n_electrons)//" electrons is odd. Paper I derives the "// &
                        "construction for a single-determinant restricted reference.")
         return
      end if

      do iatom = 1, size(atomic_numbers)
         call aambs_element_counts(atomic_numbers(iatom), core, valence, error, set)
         if (error%has_error()) return
         dims%n_core = dims%n_core + core
         dims%n_mbs = dims%n_mbs + core + valence
      end do

      dims%n_valence = dims%n_mbs - dims%n_core
      dims%n_occupied = (n_electrons + unpaired)/2
      dims%n_valocc = dims%n_occupied - dims%n_core
      dims%n_vvo = dims%n_mbs - dims%n_occupied

      if (dims%n_valocc < 0) then
         call error%set(ERROR_VALIDATION, "this molecule has fewer occupied orbitals ("// &
                        to_char(dims%n_occupied)//") than chemical core orbitals ("// &
                        to_char(dims%n_core)//"), which cannot happen for a neutral or "// &
                        "modestly charged species and means the electron count and the "// &
                        "atoms disagree.")
         return
      end if

      if (dims%n_vvo < 0) then
         call error%set(ERROR_VALIDATION, "the minimal basis has "//to_char(dims%n_mbs)// &
                        " orbitals but the molecule has "//to_char(dims%n_occupied)// &
                        " occupied ones, so there are no valence-virtual orbitals to "// &
                        "recover. The construction assumes the occupied space fits "// &
                        "inside the minimal basis.")
         return
      end if
   end subroutine aambs_dimensions

end module mqc_aambs
