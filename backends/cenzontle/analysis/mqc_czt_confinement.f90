!! What confining quasi-atomic orbitals to subspaces costs the atoms
module mqc_czt_confinement
   !! The no-sharing wave function is the part of a wave function in which every
   !! atom is neutral.
   !!
   !! What is asked here is asked of one atom at a time: how often it is neutral
   !! in quasi-atomic orbitals confined to the subspaces, against how often it
   !! is in freely localized ones. An ionic atom is seldom neutral in either and
   !! passes; an atom the partition took its orbitals from is neutral in the
   !! second alone.
   ! With the localization confined to occupation-restricted subspaces an atom
   ! gets only the orbitals each subspace has for it, and a partition can leave
   ! it none to be neutral with: water's occupied orbitals apart from its
   ! virtual ones give oxygen four closed shells and the hydrogens two empty
   ! orbitals. A few thousandths of the norm are then still neutral, and a table
   ! resolved from them describes no atom.
   !
   ! The norm kept cannot tell a partition that does this from a large molecule,
   ! since it falls with every atom.
   use pic_types, only: dp
   use pic_io, only: to_char
   use pic_lapack_interfaces, only: pic_syev
   use pic_logger, only: logger => global_logger
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_aambs, only: aambs_dimensions, aambs_dimensions_t, aambs_element_counts
   use mqc_czt_integrals, only: czt_molecule_t, mixed_basis_overlap
   use mqc_czt_quao, only: build_aambs_molecule, aambs_atom_ranges, &
                           quasi_atomic_orbitals, quao_result_t
   implicit none
   private

   public :: confinement_t
   public :: valence_reference_t
   public :: measure_confinement
   public :: check_confinement
   public :: report_confinement
   public :: confine_reference
   public :: neutral_probability
   public :: windows_allow_neutral

   real(dp), parameter :: LEAST_NEUTRAL_SHARE = 0.1_dp
      !! How often an atom has to be neutral in confined orbitals, as a fraction
      !! of how often it is in free ones.
   ! Of 73 molecule and basis pairs cut into lone pairs and the rest, the 57
   ! that leave every atom a bond give 0.41 or more, boron trifluoride the
   ! lowest; the 16 that count an atom's only bond as another's lone pair
   ! give 0.017 or less.
   real(dp), parameter :: CHARACTER_LOSS = 0.05_dp
      !! Mean atomic character lost to the confinement above which the numbers
      !! are printed as a warning. It refuses nothing.
   ! Of the partitions `LEAST_NEUTRAL_SHARE` was set by, those that leave
   ! every atom a bond lose 0.04 or less and partitions by orbital energy
   ! 0.07 or more; the table is distorted by degrees.
   integer, parameter :: MAX_ENUMERATED_SUBSPACES = 16
      !! `windows_allow_neutral` looks at every set of subspaces up to here

   type :: confinement_t
      !! The atoms of one density, over confined and over free orbitals
      real(dp) :: character = 0.0_dp        !! Mean atomic character, confined
      real(dp) :: character_free = 0.0_dp   !! The same localized freely
      real(dp), allocatable :: neutral(:), neutral_free(:)
         !! (n_atoms), `neutral_probability` in either set
      real(dp), allocatable :: population(:), population_free(:)
         !! (n_atoms), valence electrons in either set
      integer, allocatable :: valence_electrons(:)   !! (n_atoms), when neutral
      integer, allocatable :: orbitals(:, :)
         !! (n_atoms, n_subspaces), the confined orbitals each atom got
      logical :: available = .false.
         !! Both sets were compared. False where an atom got no confined
         !! orbital at all, and on a charged molecule, which has no neutral
         !! atoms to ask about; nothing above is allocated then.
      logical :: starved = .false.   !! An atom got no confined orbital at all
   contains
      procedure :: destroy => confinement_destroy
   end type confinement_t

   type :: valence_reference_t
      !! A reference determinant's valence space, and how it is cut
      real(dp), allocatable :: orbitals(:, :)
         !! (n_ao, n_val), the full valence space, its occupied orbitals first
      integer :: n_occupied = 0       !! How many are doubly occupied
      integer, allocatable :: subspaces(:)
         !! The orbital each subspace starts at, counted in `orbitals`
   contains
      procedure :: destroy => valence_reference_destroy
   end type valence_reference_t

contains

   subroutine valence_reference_destroy(this)
      !! Give back the orbitals and the list of subspaces
      class(valence_reference_t), intent(inout) :: this

      if (allocated(this%orbitals)) deallocate (this%orbitals)
      if (allocated(this%subspaces)) deallocate (this%subspaces)
      this%n_occupied = 0
   end subroutine valence_reference_destroy

   subroutine confinement_destroy(this)
      !! Give back the atoms' numbers; nothing is `available` after it
      class(confinement_t), intent(inout) :: this

      if (allocated(this%neutral)) deallocate (this%neutral)
      if (allocated(this%neutral_free)) deallocate (this%neutral_free)
      if (allocated(this%population)) deallocate (this%population)
      if (allocated(this%population_free)) deallocate (this%population_free)
      if (allocated(this%valence_electrons)) deallocate (this%valence_electrons)
      if (allocated(this%orbitals)) deallocate (this%orbitals)
      this%available = .false.
   end subroutine confinement_destroy

   subroutine neutral_probability(density, n_electrons, probability, error)
      !! How often independent electrons of one density leave `n_electrons` on an atom
      !!
      !! `density` is the block of the spin-summed one-particle density over an
      !! atom's orthonormal orbitals. Its eigenvalues, halved, are the chances
      !! of independent orbitals being filled in each spin, and their number is
      !! counted exactly. Exact for a determinant; for a correlated density it
      !! is what a determinant-like state with that density would give.
      real(dp), intent(in) :: density(:, :)
      integer, intent(in) :: n_electrons
      real(dp), intent(out) :: probability
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: vectors(:, :), values(:), chance(:)
      real(dp) :: filled
      integer :: n, i, k, spin, info

      probability = 0.0_dp
      if (error%has_error()) return
      n = size(density, 1)
      allocate (vectors(n, n), values(n), chance(0:2*n))
      vectors = 0.5_dp*density
      if (n > 0) then
         call pic_syev(vectors, values, jobz="N", uplo="U", info=info)
         if (info /= 0) then
            call error%set(ERROR_VALIDATION, "an atom's density block could not be "// &
                           "diagonalized (info = "//to_char(info)//")")
            return
         end if
      end if
      chance = 0.0_dp
      chance(0) = 1.0_dp
      do spin = 1, 2
         do i = 1, n
            filled = min(max(values(i), 0.0_dp), 1.0_dp)
            do k = 2*n, 1, -1
               chance(k) = chance(k)*(1.0_dp - filled) + chance(k - 1)*filled
            end do
            chance(0) = chance(0)*(1.0_dp - filled)
         end do
      end do
      if (n_electrons >= 0 .and. n_electrons <= 2*n) probability = chance(n_electrons)
   end subroutine neutral_probability

   pure function windows_allow_neutral(orbitals, valence_electrons, min_electrons, &
                                       max_electrons) result(allowed)
      !! Whether any occupation the windows admit leaves every atom neutral
      !!
      !! Yes without looking past `MAX_ENUMERATED_SUBSPACES` subspaces.
      ! A transport problem: atom `a` spreads its electrons over its orbitals,
      ! at most two in each, and every subspace's total has to land in its
      ! window. By Hoffman's circulation theorem it has a solution exactly when
      ! no set of subspaces is asked for more than the atoms can put in it, or
      ! has to take more than its windows hold. Every set is looked at.
      integer, intent(in) :: orbitals(:, :)
         !! (n_atoms, n_subspaces), how many each atom has in each
      integer, intent(in) :: valence_electrons(:)   !! (n_atoms)
      integer, intent(in) :: min_electrons(:), max_electrons(:)
         !! (n_subspaces), both spins together
      logical :: allowed

      integer :: which, k, a, inside, outside, most, least, low, high

      allowed = .true.
      if (size(orbitals, 2) > MAX_ENUMERATED_SUBSPACES) return
      do which = 1, 2**size(orbitals, 2) - 1
         low = 0
         high = 0
         do k = 1, size(orbitals, 2)
            if (.not. btest(which, k - 1)) cycle
            low = low + min_electrons(k)
            high = high + max_electrons(k)
         end do
         most = 0
         least = 0
         do a = 1, size(orbitals, 1)
            inside = 0
            do k = 1, size(orbitals, 2)
               if (btest(which, k - 1)) inside = inside + orbitals(a, k)
            end do
            outside = sum(orbitals(a, :)) - inside
            most = most + min(valence_electrons(a), 2*inside)
            least = least + max(0, valence_electrons(a) - 2*outside)
         end do
         if (low > most .or. high < least) then
            allowed = .false.
            return
         end if
      end do
   end function windows_allow_neutral

   subroutine measure_confinement(confined, free, valence_electrons, measured, error)
      !! Compare one density over confined and over free quasi-atomic orbitals
      type(quao_result_t), intent(in) :: confined, free
         !! Two sets over one space, each with its `population_bond_order`
      integer, intent(in) :: valence_electrons(:)   !! (n_atoms), when neutral
      type(confinement_t), intent(out) :: measured
      type(error_t), intent(inout) :: error

      integer :: n_atoms, i

      if (error%has_error()) return
      n_atoms = size(valence_electrons)
      measured%valence_electrons = valence_electrons
      measured%available = .true.
      measured%character = confined%atomic_character
      measured%character_free = free%atomic_character
      call atoms_of(confined, valence_electrons, measured%neutral, measured%population, &
                    error)
      call atoms_of(free, valence_electrons, measured%neutral_free, &
                    measured%population_free, error)
      allocate (measured%orbitals(n_atoms, maxval(confined%subspace_of)))
      measured%orbitals = 0
      do i = 1, confined%n_quao
         associate (n => measured%orbitals(confined%atom_of(i), confined%subspace_of(i)))
            n = n + 1
         end associate
      end do
   end subroutine measure_confinement

   subroutine atoms_of(quao, valence_electrons, neutral, population, error)
      !! Each atom's chance of being neutral, and its valence population
      type(quao_result_t), intent(in) :: quao
      integer, intent(in) :: valence_electrons(:)
      real(dp), allocatable, intent(out) :: neutral(:), population(:)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: block(:, :)
      integer, allocatable :: mine(:)
      integer :: a, i

      allocate (neutral(size(valence_electrons)), population(size(valence_electrons)))
      do a = 1, size(valence_electrons)
         mine = pack([(i, i=1, quao%n_quao)], quao%atom_of == a)
         block = quao%population_bond_order(mine, mine)
         population(a) = sum([(block(i, i), i=1, size(mine))])
         call neutral_probability(block, valence_electrons(a), neutral(a), error)
      end do
   end subroutine atoms_of

   subroutine check_confinement(measured, element_symbols, min_electrons, max_electrons, &
                                error)
      !! Refuse, by the atom's name, subspaces that leave one no way to be neutral
      type(confinement_t), intent(in) :: measured
      character(len=*), intent(in) :: element_symbols(:)
      integer, intent(in) :: min_electrons(:), max_electrons(:)
         !! The windows, (n_subspaces)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: kept(:)
      integer :: worst

      if (error%has_error() .or. .not. measured%available) return
      kept = measured%neutral/max(measured%neutral_free, tiny(1.0_dp))
      if (any(kept < LEAST_NEUTRAL_SHARE)) then
         ! Of several, the one furthest from its own electrons: the atom that
         ! took the orbitals before the ones it took them from.
         worst = maxloc(abs(measured%population - measured%valence_electrons), 1, &
                        mask=kept < LEAST_NEUTRAL_SHARE)
         call error%set(ERROR_VALIDATION, "the occupation-restricted subspaces leave "// &
                        atom_name(element_symbols, worst)//" without the orbitals it "// &
                        "needs to be neutral, so there is no no-sharing wave function "// &
                        "to resolve. With the localization confined to them it has "// &
                        orbital_list(measured%orbitals(worst, :))//" orbitals in the "// &
                        "subspaces in turn, holding "// &
                        fixed(measured%population(worst), 3)//" electrons where the "// &
                        "neutral atom has "//to_char(measured%valence_electrons(worst))// &
                        ", and is neutral "//fixed(100.0_dp*measured%neutral(worst), 2)// &
                        "% of the time against "// &
                        fixed(100.0_dp*measured%neutral_free(worst), 2)//"% localized "// &
                        "freely. Each atom needs its lone pairs in one subspace and "// &
                        "all its bonding orbitals in another")
         return
      end if
      if (.not. windows_allow_neutral(measured%orbitals, measured%valence_electrons, &
                                      min_electrons, max_electrons)) then
         call error%set(ERROR_VALIDATION, "no occupation the windows of the "// &
                        "occupation-restricted subspaces admit leaves every atom "// &
                        "neutral, so there is no no-sharing wave function to resolve")
      end if
   end subroutine check_confinement

   subroutine report_confinement(measured, element_symbols, loud)
      !! Print what the confinement cost, as a warning where it cost much
      type(confinement_t), intent(in) :: measured
      character(len=*), intent(in) :: element_symbols(:)
      logical, intent(in) :: loud   !! Print the lines a sound partition gets

      character(len=:), allocatable :: atoms
      character(len=160) :: line
      integer :: a

      if (.not. measured%available) return
      if (loud) then
         write (line, "(a,f6.3,a,f6.3,a)") "    atomic character         ", &
            measured%character, " confined, ", measured%character_free, " localized freely"
         call logger%info(trim(line))
      end if
      if (measured%character_free - measured%character <= CHARACTER_LOSS) return
      atoms = ""
      do a = 1, size(measured%population)
         atoms = atoms//merge("; ", "  ", a > 1)//atom_name(element_symbols, a)//" "// &
                 fixed(measured%population(a), 3)//" ("// &
                 fixed(measured%population_free(a), 3)//")"
      end do
      call logger%warning("  confining the localization to the occupation-restricted "// &
                          "subspaces costs the quasi-atomic orbitals much of their "// &
                          "atomic character: "//fixed(measured%character, 3)//" against "// &
                          fixed(measured%character_free, 3)//" localized freely. The "// &
                          "no-sharing table then describes the partition as much as the "// &
                          "atoms, the orbital modification and the Coulombic rows first. "// &
                          "Valence electrons per atom, and localized freely:"//atoms)
   end subroutine report_confinement

   subroutine confine_reference(mol, atomic_numbers, element_symbols, coordinates, &
                                n_electrons, valence, minimal_basis, measured, error)
      !! The comparison for a reference determinant, before any CI is solved
      type(czt_molecule_t), intent(in) :: mol
      integer, intent(in) :: atomic_numbers(:)
      character(len=*), intent(in) :: element_symbols(:)
      real(dp), intent(in) :: coordinates(:, :)   !! Bohr, (3, n_atoms)
      integer, intent(in) :: n_electrons
      type(valence_reference_t), intent(in) :: valence
      character(len=*), intent(in) :: minimal_basis
      type(confinement_t), intent(out) :: measured
      type(error_t), intent(inout) :: error

      type(czt_molecule_t) :: aambs
      type(quao_result_t) :: confined, free
      real(dp), allocatable :: mixed(:, :)
      integer, allocatable :: core_off(:), core_n(:), val_off(:), val_n(:), neutral(:)

      if (error%has_error()) return
      call build_aambs_molecule(atomic_numbers, element_symbols, coordinates, aambs, error, &
                                minimal_basis)
      call aambs_atom_ranges(atomic_numbers, aambs, core_off, core_n, val_off, val_n, &
                             error, minimal_basis)
      if (error%has_error()) return
      call mixed_basis_overlap(mol, aambs, mixed, error)
      call aambs%destroy()
      call quasi_atomic_orbitals(atomic_numbers, valence%orbitals, valence%n_occupied, &
                                 mixed, val_off, val_n, confined, error, &
                                 subspaces=valence%subspaces, starved=measured%starved)
      if (error%has_error() .or. measured%starved) return
      call quasi_atomic_orbitals(atomic_numbers, valence%orbitals, valence%n_occupied, &
                                 mixed, val_off, val_n, free, error)
      neutral = atomic_numbers - 2*core_n
      if (error%has_error() .or. sum(atomic_numbers) /= n_electrons) return
      call measure_confinement(confined, free, neutral, measured, error)
   end subroutine confine_reference

   function atom_name(element_symbols, atom) result(name)
      !! `F2`: an element and its place in the molecule, counted from one
      character(len=*), intent(in) :: element_symbols(:)
      integer, intent(in) :: atom
      character(len=:), allocatable :: name

      name = trim(adjustl(element_symbols(atom)))//to_char(atom)
   end function atom_name

   function orbital_list(counts) result(text)
      !! Counts as `4, 0`
      integer, intent(in) :: counts(:)
      character(len=:), allocatable :: text

      integer :: k

      text = to_char(counts(1))
      do k = 2, size(counts)
         text = text//", "//to_char(counts(k))
      end do
   end function orbital_list

   pure function fixed(value, digits) result(text)
      !! A number with `digits` decimals and no padding
      real(dp), intent(in) :: value
      integer, intent(in) :: digits
      character(len=:), allocatable :: text

      character(len=32) :: buffer, form

      write (form, "(a,i0,a)") "(f24.", digits, ")"
      write (buffer, form) value
      text = trim(adjustl(buffer))
   end function fixed

end module mqc_czt_confinement
