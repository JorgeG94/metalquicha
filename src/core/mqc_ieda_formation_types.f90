!! The resolution of an energy of formation, as data
module mqc_ieda_formation_types
   !! What the intrinsic energy decomposition of Del Angel Cruz, Gordon and
   !! Ruedenberg, J. Am. Chem. Soc. 147, 42262 (2025), says about one molecule,
   !! kept so it can travel with the result and into the JSON output.
   !! Backend-neutral, because `calculation_result_t` carries it.
   !!
   !! Two resolutions of the same number. The **rows** are the paper's Table 1:
   !! seven contributions that sum to the energy of formation, each with its
   !! kinetic and potential part. The **atom steps** are its Tables 5 and 6:
   !! what the first three rows are on each atom, with the potential divided
   !! into nucleus-electron and electron-electron and everything divided again
   !! into valence, core-valence and core.
   use pic_types, only: dp
   implicit none
   private

   public :: ieda_formation_t
   public :: ieda_row_name, ieda_step_name, ieda_shell_name
   public :: IEDA_N_ROWS
   public :: IEDA_ROW_PROMOTION, IEDA_ROW_ORBITAL, IEDA_ROW_EXCLUSION
   public :: IEDA_ROW_COULOMB, IEDA_ROW_SHARING_INTRA, IEDA_ROW_SHARING_COULOMB
   public :: IEDA_ROW_INTERFERENCE
   public :: IEDA_N_STEPS, IEDA_N_PARTS, IEDA_N_SHELLS, IEDA_N_COLUMNS
   public :: IEDA_KINETIC, IEDA_NUCLEAR, IEDA_REPULSION
   public :: IEDA_VALENCE, IEDA_CORE_VALENCE, IEDA_CORE
   public :: IEDA_ENERGY_COLUMN, IEDA_KINETIC_COLUMN, IEDA_POTENTIAL_COLUMN

   integer, parameter :: IEDA_N_ROWS = 7
   integer, parameter :: IEDA_ROW_PROMOTION = 1
      !! Configurational promotion: the free atom's orbitals carrying the
      !! quasi-atom's density matrices, against the free atom. Eq 5.20.
   integer, parameter :: IEDA_ROW_ORBITAL = 2
      !! Orbital modification: the free atom's orbitals deformed into the
      !! molecule-adapted ones, the density matrices held. Eq 5.21.
   integer, parameter :: IEDA_ROW_EXCLUSION = 3
      !! Antisymmetry exclusion: the molecule-adapted orbitals made orthogonal
      !! between atoms. Eq 5.17.
   integer, parameter :: IEDA_ROW_COULOMB = 4
      !! The Coulombic interactions of the quasi-atoms that share nothing
   integer, parameter :: IEDA_ROW_SHARING_INTRA = 5
      !! What sharing changes inside the atoms. Eq 5.12.
   integer, parameter :: IEDA_ROW_SHARING_COULOMB = 6
      !! What sharing changes in the Coulombic interactions. Eq 5.13.
   integer, parameter :: IEDA_ROW_INTERFERENCE = 7
      !! Interference between orbitals on different atoms. Eq 5.14.

   integer, parameter :: IEDA_N_STEPS = 3
      !! The intra-atomic steps, numbered as the first three rows are

   integer, parameter :: IEDA_N_COLUMNS = 3
   integer, parameter :: IEDA_ENERGY_COLUMN = 1
   integer, parameter :: IEDA_KINETIC_COLUMN = 2
   integer, parameter :: IEDA_POTENTIAL_COLUMN = 3

   integer, parameter :: IEDA_N_PARTS = 3
   integer, parameter :: IEDA_KINETIC = 1
   integer, parameter :: IEDA_NUCLEAR = 2      !! Nucleus-electron attraction
   integer, parameter :: IEDA_REPULSION = 3    !! Electron-electron repulsion

   integer, parameter :: IEDA_N_SHELLS = 3
   integer, parameter :: IEDA_VALENCE = 1
   integer, parameter :: IEDA_CORE_VALENCE = 2
   integer, parameter :: IEDA_CORE = 3

   type :: ieda_formation_t
      !! One molecule's energy of formation, resolved. Hartree throughout.
      logical :: available = .false.
         !! Whether the resolution ran. Everything below is meaningless when
         !! it did not.
      character(len=:), allocatable :: free_atom
         !! Which free atom the molecule was measured against, as the provider
         !! describes itself. The first three rows and the energy of formation
         !! are not comparable between two different ones.
      real(dp) :: energy = 0.0_dp
         !! `E(Psi)`, the full valence wave function the resolution is of
      real(dp) :: energy_no_sharing = 0.0_dp
         !! `E(Psi0)`, its projection on the determinants that leave every
         !! atom neutral
      real(dp) :: s_squared = 0.0_dp
         !! `<S^2>` of `Psi`: `S(S+1)` of the spin the multiplicity names
      real(dp) :: neutral_weight = 0.0_dp
         !! The squared norm of that projection before it was renormalised
      real(dp) :: rows(IEDA_N_COLUMNS, IEDA_N_ROWS) = 0.0_dp
         !! (E, T, V) of each row. The rows sum to `formation`, and in every
         !! row `E = T + V`. The two Coulombic rows have no kinetic part.
      real(dp) :: no_sharing(IEDA_N_COLUMNS) = 0.0_dp
         !! Rows one to four, eq 6.1
      real(dp) :: sharing(IEDA_N_COLUMNS) = 0.0_dp
         !! Rows five to seven, eq 6.2
      real(dp) :: formation(IEDA_N_COLUMNS) = 0.0_dp
         !! The energy of formation and its kinetic and potential parts. At
         !! the equilibrium geometry of a variationally optimised wave
         !! function measured against free atoms of the same kind, eq 6.3
         !! has `V = 2E` and `T = -E`.
      real(dp) :: adapted_overlap = 0.0_dp
         !! The smallest singular value, over the atoms, of the overlap of an
         !! atom's quasi-atomic orbitals with its own molecule-adapted ones.
         !! One when orthogonalising between atoms cost nothing.
      real(dp) :: free_overlap = 0.0_dp
         !! The smallest singular value, over the atoms, of the overlap of a
         !! free atom's minimal orbitals with that atom's molecule-adapted
         !! ones. The correspondence between the two is the orthogonal factor
         !! of that overlap, and is well defined while this is far from zero.
      real(dp), allocatable :: free_energy(:)
         !! (n_atoms) each atom's free-atom energy
      integer, allocatable :: atom_charges(:)
         !! (n_atoms) the charge each atom has free and in `Psi0`: zero, or
         !! one for a bare hydrogen nucleus
      real(dp), allocatable :: quasi_atom_energy(:)
         !! (n_atoms) each quasi-atom's energy in `Psi0`, eq 5.9's
         !! intra-atomic term. Less `free_energy`, it is the sum of that
         !! atom's three steps.
      real(dp), allocatable :: atom_steps(:, :, :, :)
         !! (IEDA_N_PARTS, IEDA_N_SHELLS, IEDA_N_STEPS, n_atoms). The three
         !! intra-atomic steps on each atom: part by shell. Summed over the
         !! first two indices and over the atoms, step `k` is row `k`.
   contains
      procedure :: destroy => ieda_formation_destroy
   end type ieda_formation_t

contains

   subroutine ieda_formation_destroy(this)
      !! Release every component and mark the resolution as not run
      class(ieda_formation_t), intent(inout) :: this

      if (allocated(this%free_atom)) deallocate (this%free_atom)
      if (allocated(this%free_energy)) deallocate (this%free_energy)
      if (allocated(this%atom_charges)) deallocate (this%atom_charges)
      if (allocated(this%quasi_atom_energy)) deallocate (this%quasi_atom_energy)
      if (allocated(this%atom_steps)) deallocate (this%atom_steps)
      this%available = .false.
   end subroutine ieda_formation_destroy

   pure function ieda_row_name(row) result(name)
      !! The key a row is written under in the output file
      integer, intent(in) :: row
      character(len=:), allocatable :: name

      select case (row)
      case (IEDA_ROW_PROMOTION)
         name = "configurational_promotion"
      case (IEDA_ROW_ORBITAL)
         name = "orbital_modification"
      case (IEDA_ROW_EXCLUSION)
         name = "antisymmetry_exclusion"
      case (IEDA_ROW_COULOMB)
         name = "coulombic_interaction"
      case (IEDA_ROW_SHARING_INTRA)
         name = "sharing_intra_atomic"
      case (IEDA_ROW_SHARING_COULOMB)
         name = "sharing_coulombic"
      case (IEDA_ROW_INTERFERENCE)
         name = "interference"
      case default
         name = "unknown"
      end select
   end function ieda_row_name

   pure function ieda_step_name(step) result(name)
      !! The key an intra-atomic step is written under: its row's
      integer, intent(in) :: step
      character(len=:), allocatable :: name

      name = ieda_row_name(step)
   end function ieda_step_name

   pure function ieda_shell_name(shell) result(name)
      !! "valence", "core_valence" or "core"
      integer, intent(in) :: shell
      character(len=:), allocatable :: name

      select case (shell)
      case (IEDA_VALENCE)
         name = "valence"
      case (IEDA_CORE_VALENCE)
         name = "core_valence"
      case (IEDA_CORE)
         name = "core"
      case default
         name = "unknown"
      end select
   end function ieda_shell_name

end module mqc_ieda_formation_types
