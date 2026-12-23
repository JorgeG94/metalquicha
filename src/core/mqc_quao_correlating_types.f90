!! Where a correlated density sits outside the quasi-atomic orbitals, as data
module mqc_quao_correlating_types
   !! What the quasi-atomic correlating orbitals of one molecule hold, kept so
   !! it can travel with the result and into the JSON output. Backend-neutral,
   !! because `calculation_result_t` carries it; the orbitals themselves stay
   !! with the backend that built them.
   !!
   !! A correlated density puts a little of itself outside the span of the
   !! quasi-atomic orbitals. With a minimal basis that names atomic correlating
   !! shells that remainder is assigned to atoms, and three numbers add up to
   !! the trace of the density analysed: the electrons in the quasi-atomic
   !! orbitals, in the correlating ones, and in neither.
   use pic_types, only: dp
   implicit none
   private

   public :: quao_correlating_t

   type :: quao_correlating_t
      !! One molecule's correlating orbitals, counted. Electrons throughout.
      logical :: available = .false.
         !! Whether the orbitals were built. Everything below is meaningless
         !! when they were not: a reference determinant, a minimal basis
         !! without correlating shells, or a molecular basis too small for
         !! them.
      character(len=:), allocatable :: correlating_basis
         !! The set the atomic correlating shells came from, a file stem
         !! under `basis_sets/aambs/`
      integer, allocatable :: n_orbitals(:)
         !! (n_atoms) correlating orbitals on each atom. Zero for an atom
         !! whose element the set has no shells for.
      real(dp), allocatable :: atom_electrons(:)
         !! (n_atoms) electrons in each atom's correlating orbitals
      real(dp), allocatable :: weakest_overlap(:)
         !! (n_atoms) the smallest singular value any of the atom's orbitals
         !! was claimed with: how much of its worst one lies in the atom's
         !! own correlating shells. Zero where `n_orbitals` is.
      logical, allocatable :: has_shells(:)
         !! (n_atoms) whether the set holds correlating shells for the
         !! atom's element. What an atom without them would have held is in
         !! `remainder`.
      real(dp) :: density_electrons = 0.0_dp
         !! Trace of the density analysed
      real(dp) :: quasi_atomic_electrons = 0.0_dp
         !! In the core and valence-internal space, the span of the
         !! quasi-atomic orbitals
      real(dp) :: correlating_electrons = 0.0_dp
         !! In the correlating orbitals, the sum of `atom_electrons`
      real(dp) :: remainder = 0.0_dp
         !! In neither: `density_electrons - quasi_atomic_electrons -
         !! correlating_electrons`
   contains
      procedure :: destroy => quao_correlating_destroy
   end type quao_correlating_t

contains

   subroutine quao_correlating_destroy(this)
      !! Release every component and mark the orbitals as not built
      class(quao_correlating_t), intent(inout) :: this

      if (allocated(this%correlating_basis)) deallocate (this%correlating_basis)
      if (allocated(this%n_orbitals)) deallocate (this%n_orbitals)
      if (allocated(this%atom_electrons)) deallocate (this%atom_electrons)
      if (allocated(this%weakest_overlap)) deallocate (this%weakest_overlap)
      if (allocated(this%has_shells)) deallocate (this%has_shells)
      this%density_electrons = 0.0_dp
      this%quasi_atomic_electrons = 0.0_dp
      this%correlating_electrons = 0.0_dp
      this%remainder = 0.0_dp
      this%available = .false.
   end subroutine quao_correlating_destroy

end module mqc_quao_correlating_types
