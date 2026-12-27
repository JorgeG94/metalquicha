!! Which orbitals are the atoms' cores, and whether a wave function kept them
module mqc_czt_core_space
   !! The quasi-atomic analysis sets the chemical core apart before it does
   !! anything else, and every number after that takes it to be right. Core
   !! orbitals are some twenty-five hartree below the valence shell in a
   !! fluorine atom, so one hundredth of a lone pair in a core orbital moves
   !! the rows of the energy of formation by hundreds of millihartree, in
   !! opposite directions, and their sum by nothing.
   !!
   !! `select_core_orbitals` picks the core out of a list of orbitals.
   !! `check_core_space` asks whether an optimisation of the orbitals left it
   !! where Hartree-Fock has it.
   use pic_types, only: dp
   use pic_blas_interfaces, only: pic_gemm
   use pic_lapack_interfaces, only: pic_syev, pic_gesvd
   use pic_io, only: to_char
   use pic_logger, only: logger => global_logger
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_aambs, only: aambs_dimensions_t
   implicit none
   private

   public :: core_shells_t
   public :: projected_orbitals_t
   public :: core_trial_t
   public :: core_departure_t
   public :: CORE_FROM_DENSITY, CORE_FROM_VALENCE_SHELL, CORE_FROM_ACTIVE_SPACE
   public :: pick_core_orbitals
   public :: select_core_orbitals
   public :: check_core_space

   integer, parameter :: CORE_FROM_DENSITY = 1
      !! The core is among the natural orbitals of a relaxed density
   integer, parameter :: CORE_FROM_VALENCE_SHELL = 2
      !! It is the inactive orbitals below a complete valence shell
   integer, parameter :: CORE_FROM_ACTIVE_SPACE = 3
      !! It is among the inactive orbitals of an active space of another size

   real(dp), parameter :: CORE_WEIGHT_SLACK = 0.25_dp
      !! How far an occupied orbital's weight in the atoms' core shells may
      !! sit from one, for a core orbital, or from zero, for a valence one. A
      !! core orbital carries nearly all of itself there and a valence one a
      !! few per cent -- 0.96 and 0.03 are the worst met, in GaF -- so an
      !! orbital between the two lines is a mixture, and the molecule's
      !! orbitals as given have no core to set apart.

   real(dp), parameter :: CORE_DEPARTURE_MAX = 0.035_dp
      !! How much of a Hartree-Fock core orbital an optimisation may move out
      !! of the core. A complete valence space moves some of it by right, since
      !! its fullest orbitals are nearly closed themselves: 0.025 in AlF, 0.021
      !! in BF, both in cc-pVTZ, and 0.015 or less in every other tried. With one
      !! hole among the lone pairs NH2F moves 0.052 to 0.106 in four of five
      !! basis sets, and water, HOF and H2S all of one. The amount is
      !! continuous, so between the two this is a judgement.

   real(dp), parameter :: MISPLACED_MAX = 1.0e-3_dp
      !! How much of one may lie in other orbitals that are full in every
      !! determinant, where the wave function is the same whichever is called
      !! core. Stricter, since nothing justifies any of it: 1.4e-3 already
      !! moved a row of water's energy of formation by 120 millihartree.
      !! Inactive orbitals an optimisation leaves uncanonicalised hold 6e-4 at
      !! most, which moved one by 4, and closed lone pairs told from the core
      !! by their Fock matrix 5e-5.

   real(dp), parameter, public :: CORE_UNMOVED = 1.0e-8_dp
      !! Below this the core is the reference's own, which no orbital
      !! optimisation has touched, and what the energy leaves open does not
      !! matter. Rounding leaves 1e-14, and an optimisation that did move the
      !! core moved it by 3e-7 at the least met.

   type :: core_shells_t
      !! Where each atom's core minimal-basis functions sit
      integer, allocatable :: offset(:)   !! (n_atoms), functions before the first
      integer, allocatable :: count(:)    !! (n_atoms)
   contains
      procedure :: destroy => core_shells_destroy
   end type core_shells_t

   type :: projected_orbitals_t
      !! Orbitals, and what they are in the minimal basis
      real(dp), allocatable :: coefficients(:, :)   !! (n_ao, n_mo)
      real(dp), allocatable :: projection(:, :)
         !! (n_mo, n_mbs) `< MO | A#a >`, from `mo_aambs_overlap`
   contains
      procedure :: destroy => projected_orbitals_destroy
   end type projected_orbitals_t

   type :: core_trial_t
      !! The orbitals a wave function has for its core, and what rivals them
      integer, allocatable :: core(:)   !! (n_core)
      integer, allocatable :: also_full(:)
         !! The others that hold two electrons in every determinant
      integer :: n_undetermined = 0
         !! How many of those the orbital optimisation left mixed with the
         !! core as its path had it. Not the ones of a subspace held full,
         !! which `run_czt_casscf` separates by their Fock matrix at the end.
      integer :: source = CORE_FROM_VALENCE_SHELL
         !! What made the orbitals, one of `CORE_FROM_*`: it decides what a deck
         !! can do about them
      logical :: lone_pairs_open = .false.
         !! An occupation-restricted space lets electrons change subspace
      integer :: n_frozen_default = -1
         !! How many orbitals `keywords.mcscf.freeze_core` holds when it is not
         !! told, which stops short of a filled d shell the minimal basis counts
         !! as core
   contains
      procedure :: destroy => core_trial_destroy
   end type core_trial_t

   type :: core_departure_t
      !! How far a core lies from Hartree-Fock's, in shares of one orbital
      real(dp) :: total = 0.0_dp
         !! The most any combination of the Hartree-Fock core orbitals has
         !! outside the core
      real(dp) :: misplaced = 0.0_dp
         !! The most any has in `core_trial_t%also_full`
   end type core_departure_t

contains

   subroutine core_shells_destroy(this)
      !! Give back the lists of functions
      class(core_shells_t), intent(inout) :: this

      if (allocated(this%offset)) deallocate (this%offset)
      if (allocated(this%count)) deallocate (this%count)
   end subroutine core_shells_destroy

   subroutine projected_orbitals_destroy(this)
      !! Give back the orbitals and their projection
      class(projected_orbitals_t), intent(inout) :: this

      if (allocated(this%coefficients)) deallocate (this%coefficients)
      if (allocated(this%projection)) deallocate (this%projection)
   end subroutine projected_orbitals_destroy

   subroutine core_trial_destroy(this)
      !! Give back the lists of orbitals
      class(core_trial_t), intent(inout) :: this

      if (allocated(this%core)) deallocate (this%core)
      if (allocated(this%also_full)) deallocate (this%also_full)
      this%n_undetermined = 0
   end subroutine core_trial_destroy

   subroutine core_weights(projection, shells, weight)
      !! How much of each of the first `size(weight)` orbitals is atomic core
      real(dp), intent(in) :: projection(:, :)
         !! (n_mo, n_mbs) `< MO | A#a >`, from `mo_aambs_overlap`
      type(core_shells_t), intent(in) :: shells
      real(dp), intent(out) :: weight(:)

      integer :: iatom, k

      weight = 0.0_dp
      do iatom = 1, size(shells%count)
         do k = shells%offset(iatom) + 1, shells%offset(iatom) + shells%count(iatom)
            weight = weight + projection(1:size(weight), k)**2
         end do
      end do
   end subroutine core_weights

   subroutine pick_core_orbitals(projection, shells, dims, is_core, weight)
      !! The `n_core` occupied orbitals with the most weight in the core shells
      real(dp), intent(in) :: projection(:, :)   !! As `core_weights` takes it
      type(core_shells_t), intent(in) :: shells
      type(aambs_dimensions_t), intent(in) :: dims
      logical, allocatable, intent(out) :: is_core(:)   !! (n_occupied)
      real(dp), allocatable, intent(out) :: weight(:)
         !! (n_occupied) each orbital's weight in the atoms' core shells

      integer :: k, pick

      allocate (weight(dims%n_occupied), is_core(dims%n_occupied))
      call core_weights(projection, shells, weight)
      is_core = .false.
      do k = 1, dims%n_core
         pick = maxloc(weight, dim=1, mask=.not. is_core)
         is_core(pick) = .true.
      end do
   end subroutine pick_core_orbitals

   subroutine select_core_orbitals(projection, shells, dims, core_index, &
                                   valence_index, loud, error)
      !! Which occupied orbitals are the chemical core, by where they lie
      !!
      !! The `n_core` occupied orbitals with the most weight in the atoms'
      !! core minimal-basis shells, and the rest of the occupied ones. Not
      !! the first `n_core` in the order given: that is the order of orbital
      !! energies or of occupations, and a ligand's valence shell can lie
      !! below a metal's outermost core shell. In KF the fluorine 2s is below
      !! the potassium 3p, so counting from the bottom makes a fluorine 2s
      !! core and leaves a potassium 3p in the valence space.
      !!
      !! A choice among the orbitals as given, not a rotation of them, so
      !! wherever the core already comes first nothing changes, and a
      !! correlated density stays diagonal in its natural orbitals.
      real(dp), intent(in) :: projection(:, :)
         !! (n_mo, n_mbs) `< MO | A#a >`, from `mo_aambs_overlap`
      type(core_shells_t), intent(in) :: shells
      type(aambs_dimensions_t), intent(in) :: dims
      integer, allocatable, intent(out) :: core_index(:)
         !! (n_core) the core orbitals, in the order they were given
      integer, allocatable, intent(out) :: valence_index(:)
         !! (n_valocc) the other occupied orbitals, likewise
      logical, intent(in) :: loud
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: weight(:)
      logical, allocatable :: is_core(:)
      character(len=160) :: line
      integer :: n_occ, i, weakest_core, strongest_valence

      if (error%has_error()) return
      n_occ = dims%n_occupied
      call pick_core_orbitals(projection, shells, dims, is_core, weight)
      core_index = pack([(i, i=1, n_occ)], is_core)
      valence_index = pack([(i, i=1, n_occ)],.not. is_core)
      if (dims%n_core == 0 .or. dims%n_valocc == 0) return

      weakest_core = minloc(weight, dim=1, mask=is_core)
      strongest_valence = maxloc(weight, dim=1, mask=.not. is_core)
      if (weight(weakest_core) < 1.0_dp - CORE_WEIGHT_SLACK &
          .or. weight(strongest_valence) > CORE_WEIGHT_SLACK) then
         write (line, "(a,i0,a,f6.3,a,i0,a,f6.3,a)") "occupied orbital ", weakest_core, &
            " has ", weight(weakest_core), " of itself in the atoms' core shells and "// &
            "orbital ", strongest_valence, " has ", weight(strongest_valence), "."
         call error%set(ERROR_VALIDATION, "the occupied orbitals do not divide into a "// &
                        "chemical core and a valence shell: "//trim(line)//" A core "// &
                        "orbital carries nearly all of itself there and a valence "// &
                        "one a few per cent, so these are mixtures, and the "// &
                        "quasi-atomic analysis has no core to set apart.")
         return
      end if

      if (loud .and. any(core_index /= [(i, i=1, dims%n_core)])) then
         write (line, "(a,i0,a,f6.3,a,i0,a,f6.3,a)") "    core orbitals               "// &
            "not the lowest: orbital ", strongest_valence, " (", &
            weight(strongest_valence), " in the atoms' core shells) is valence, "// &
            "orbital ", weakest_core, " (", weight(weakest_core), ") is core"
         call logger%info(trim(line))
      end if
   end subroutine select_core_orbitals

   subroutine check_core_space(overlap, reference, analysed, shells, dims, trial, &
                               departure, error)
      !! Refuse a core that is not the molecule's
      !!
      !! The yardstick is the space of the Hartree-Fock core orbitals, which
      !! `reference` holds, and not the atoms' own: canonical orbitals put up
      !! to four per cent of a core orbital outside the atoms' shells in KF
      !! and sixteen in CaO, by where the levels happen to lie, and against
      !! that a bad core does not show. `analysed` is what the analysis is
      !! about to set apart.
      !!
      !! More than `CORE_DEPARTURE_MAX` outside is refused unless what replaced
      !! it lies better in the atoms' core shells, and that is asked of every
      !! direction that left: see `core_was_lost`.
      real(dp), intent(in) :: overlap(:, :)   !! (n_ao, n_ao)
      type(projected_orbitals_t), intent(in) :: reference
         !! Hartree-Fock's, occupied ones first
      type(projected_orbitals_t), intent(in) :: analysed
      type(core_shells_t), intent(in) :: shells
      type(aambs_dimensions_t), intent(in) :: dims
      type(core_trial_t), intent(in) :: trial   !! Which of `analysed` are the core
      type(core_departure_t), intent(out) :: departure
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: weight(:), work(:, :), cross(:, :)
      real(dp) :: least_kept
      logical, allocatable :: is_core(:)
      logical :: lost, lowest
      integer, allocatable :: core_index(:)
      integer :: i, n_ao

      if (error%has_error()) return
      if (dims%n_core == 0) return
      n_ao = size(overlap, 1)
      call pick_core_orbitals(reference%projection, shells, dims, is_core, weight)
      core_index = pack([(i, i=1, dims%n_occupied)], is_core)
      allocate (work(n_ao, dims%n_core), cross(dims%n_core, dims%n_core))
      call pic_gemm(overlap, reference%coefficients(:, core_index), work)

      if (size(trial%also_full) > 0) then
         call greatest_share(work, analysed%coefficients(:, trial%also_full), &
                             departure%misplaced, error)
      end if
      call pic_gemm(work, analysed%coefficients(:, trial%core), cross, transa="T")
      call core_was_lost(cross, core_projection(reference%projection, core_index, shells), &
                         core_projection(analysed%projection, trial%core, shells), &
                         shells, least_kept, lost, error)
      if (error%has_error()) return
      departure%total = max(1.0_dp - least_kept, 0.0_dp)
      lowest = all(core_index == [(i, i=1, dims%n_core)])

      if (departure%misplaced > MISPLACED_MAX .or. &
          (trial%n_undetermined > 0 .and. departure%total > CORE_UNMOVED)) then
         call error%set(ERROR_VALIDATION, "the core of this wave function is not "// &
                        "determined: orbitals outside it hold two electrons in every "// &
                        "determinant, as the core does, so the energy does not say "// &
                        "which is which, and they hold "// &
                        to_text(departure%misplaced)//" of a Hartree-Fock core "// &
                        "orbital. "//way_out(trial, dims%n_core, lowest, .true.))
         return
      end if
      if (lost) then
         call error%set(ERROR_VALIDATION, "the orbitals this wave function keeps "// &
                        "doubly occupied as its core are not the molecule's: up to "// &
                        to_text(departure%total)//" of a Hartree-Fock core orbital is "// &
                        "outside them, and where more than "//to_text(CORE_DEPARTURE_MAX)// &
                        " is, what took its place lies worse in the atoms' core shells. "// &
                        way_out(trial, dims%n_core, lowest, .false.))
      end if
   end subroutine check_core_space

   subroutine core_was_lost(cross, reference, analysed, shells, least_kept, lost, error)
      !! Whether a direction left the core for something less of a core
      !!
      !! The two spaces are paired direction by direction by the singular
      !! vectors of their overlap. Over the directions that left by more than
      !! `CORE_DEPARTURE_MAX`, the weight in the atoms' core shells is a
      !! quadratic form before and after, and no combination of them may have
      !! lost any. Nor may any combination of one atom's core functions have
      !! lost more than `CORE_DEPARTURE_MAX` of itself, however little any one
      !! direction moved. Looking at the worst direction of either space instead
      !! lets a semicore shell that gained hide a 1s that did not: in CaO the
      !! canonical calcium 3p has up to 0.16 of an oxygen 2s to lose.
      real(dp), intent(in) :: cross(:, :)
         !! (n_core, n_core), the reference's core orbitals over the analysed ones
      real(dp), intent(in) :: reference(:, :), analysed(:, :)
         !! (n_core, n_core_functions), `core_projection` of either
      type(core_shells_t), intent(in) :: shells
      real(dp), intent(out) :: least_kept   !! The smallest squared singular value
      logical, intent(out) :: lost
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: a(:, :), sigma(:), u(:, :), vt(:, :)
      real(dp), allocatable :: before(:, :), after(:, :), loss(:, :)
      integer :: n, left, info, iatom, at

      least_kept = 0.0_dp
      lost = .false.
      if (error%has_error()) return
      n = size(cross, 1)
      a = cross
      allocate (sigma(n), u(n, n), vt(n, n))
      call pic_gesvd(a, sigma, u, vt, info=info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "the overlap of two sets of core orbitals "// &
                        "could not be decomposed (info = "//to_char(info)//")")
         return
      end if
      least_kept = sigma(n)**2
      ! Of each atom's own functions first. A canonical core orbital that was a
      ! mixture already loses more of a function than of itself.
      at = 0
      do iatom = 1, size(shells%count)
         if (shells%count(iatom) == 0) cycle
         associate (r => reference(:, at + 1:at + shells%count(iatom)), &
                    a_core => analysed(:, at + 1:at + shells%count(iatom)))
            loss = matmul(transpose(r), r) - matmul(transpose(a_core), a_core)
         end associate
         lost = lost .or. greatest_eigenvalue(loss, error) > CORE_DEPARTURE_MAX
         at = at + shells%count(iatom)
      end do

      left = count(1.0_dp - sigma**2 > CORE_DEPARTURE_MAX)
      if (left == 0) return
      before = matmul(transpose(u(:, n - left + 1:)), reference)
      after = matmul(vt(n - left + 1:, :), analysed)
      loss = matmul(before, transpose(before)) - matmul(after, transpose(after))
      lost = lost .or. greatest_eigenvalue(loss, error) > 0.0_dp
   end subroutine core_was_lost

   function greatest_eigenvalue(matrix, error) result(greatest)
      !! Of a symmetric matrix, which is overwritten
      real(dp), intent(inout) :: matrix(:, :)
      type(error_t), intent(inout) :: error
      real(dp) :: greatest

      real(dp), allocatable :: values(:)
      integer :: info

      greatest = 0.0_dp
      if (error%has_error()) return
      allocate (values(size(matrix, 1)))
      call pic_syev(matrix, values, jobz="N", uplo="U", info=info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "the core shells' weight in two sets of core "// &
                        "orbitals could not be compared (info = "//to_char(info)//")")
         return
      end if
      greatest = values(size(values))
   end function greatest_eigenvalue

   function way_out(trial, n_core, counted_from_below, undetermined) result(text)
      !! What a wrong core does to the analysis, and what to ask for instead
      !!
      !! Only what works for the calculation that got here. Freezing the core is
      !! named for one the wave function leaves open and for no other: it is not
      !! variational in the core, and moves the kinetic and potential parts of
      !! an energy of formation by tens of millihartree.
      type(core_trial_t), intent(in) :: trial
      integer, intent(in) :: n_core
      logical, intent(in) :: counted_from_below
         !! The reference's core is its lowest orbitals, which is what
         !! `mcscf.full_valence` and `mcscf.freeze_core` take it to be
      logical, intent(in) :: undetermined
         !! Other orbitals are as full as the core, rather than the core another
      character(len=:), allocatable :: text

      if (trial%source == CORE_FROM_DENSITY) then
         ! No count of frozen orbitals is named: in KF every one is refused.
         text = "The analysis would count electrons and bonds in the wrong orbitals. "// &
                "Analyse the Hartree-Fock wave function instead, properties.density: "// &
                "'scf'."
         return
      end if
      text = "A core orbital is tens of hartrees deep, so the quasi-atomic analysis "// &
             "would move hartrees between its rows with their sum unchanged. "
      if (.not. counted_from_below) then
         text = text//"The core is not this molecule's lowest orbitals, and "// &
                "keywords.mcscf.full_valence takes those for it: analyse the "// &
                "Hartree-Fock wave function, model.method: 'hf', which is not asked to."
         return
      end if
      if (trial%source == CORE_FROM_ACTIVE_SPACE) then
         text = text//"Ask for the whole valence shell in place of this active space, "// &
                "keywords.mcscf.full_valence: true."
         return
      end if
      if (undetermined) then
         text = text//"Hold the core where Hartree-Fock has it with "// &
                "keywords.mcscf.freeze_core: true"
         if (trial%n_frozen_default /= n_core) then
            text = text//" and n_frozen_core: "//to_char(n_core)
         end if
         text = text//", for the energy of one state from optimised orbitals"
      else
         text = text//"Analyse a CI on the reference orbitals, "// &
                "keywords.mcscf.optimize_orbitals: false"
      end if
      if (trial%lone_pairs_open) then
         text = text//", or close the lone pairs with keywords.mcscf.ormas."// &
                "lone_pair_holes: 0"
      end if
      text = text//"."
   end function way_out

   pure function to_text(share) result(text)
      !! A share of an orbital, to three decimals or in the exponent it needs
      real(dp), intent(in) :: share
      character(len=:), allocatable :: text

      character(len=16) :: buffer

      if (share >= 0.001_dp) then
         write (buffer, "(f6.3)") share
      else
         write (buffer, "(es8.1)") share
      end if
      text = trim(adjustl(buffer))
   end function to_text

   subroutine greatest_share(metric_core, set, greatest, error)
      !! The most of any normalised core orbital that lies in the span of `set`
      !!
      !! Over every combination of the core orbitals: a squared singular value
      !! of their overlap with an orthonormal `set`, so it does not depend on
      !! how either space's orbitals were chosen.
      real(dp), intent(in) :: metric_core(:, :)   !! (n_ao, n_core) `S C`
      real(dp), intent(in) :: set(:, :)           !! (n_ao, n_set)
      real(dp), intent(out) :: greatest
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: cross(:, :), gram(:, :), values(:)
      integer :: n, info

      greatest = 0.0_dp
      if (error%has_error()) return
      n = size(metric_core, 2)
      allocate (cross(n, size(set, 2)), gram(n, n), values(n))
      call pic_gemm(metric_core, set, cross, transa="T")
      call pic_gemm(cross, cross, gram, transb="T")
      call pic_syev(gram, values, jobz="N", uplo="U", info=info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "the overlap of two sets of core orbitals "// &
                        "could not be diagonalized (info = "//to_char(info)//")")
         return
      end if
      greatest = values(n)
   end subroutine greatest_share

   pure function core_projection(projection, index, shells) result(rows)
      !! Some orbitals over the atoms' core shells alone
      real(dp), intent(in) :: projection(:, :)   !! As `core_weights` takes it
      integer, intent(in) :: index(:)            !! The orbitals
      type(core_shells_t), intent(in) :: shells
      real(dp), allocatable :: rows(:, :)        !! (size(index), n_core_functions)

      integer, allocatable :: functions(:)
      integer :: iatom, k

      allocate (functions(0))
      do iatom = 1, size(shells%count)
         functions = [functions, (shells%offset(iatom) + k, k=1, shells%count(iatom))]
      end do
      rows = projection(index, functions)
   end function core_projection

end module mqc_czt_core_space
