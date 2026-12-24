!! Quasi-atomic correlating orbitals: the part of a correlated density outside the minimal basis
module mqc_czt_correlating
   !! A wave function with dynamic correlation puts a little of its density
   !! outside the span of the quasi-atomic orbitals, in orbitals that have no
   !! counterpart in a free atom's minimal basis. The quasi-atomic analysis of
   !! the valence space cannot assign that density to atoms, and leaves it as a
   !! remainder.
   !!
   !! A correlated atomic minimal basis closes the gap from the atom's side. Its
   !! minimal shells are the dominant natural orbitals of the *correlated* free
   !! atom, and it carries the next natural-orbital shells as an atomic
   !! correlating basis. This module does for those what the valence
   !! construction does for the minimal ones:
   !!
   !! 1. the *external* space is everything in the molecular orbital space
   !!    orthogonal to the core and valence-internal orbitals;
   !! 2. the part of it closest to the correlating shells of all atoms is found
   !!    by a singular value decomposition, exactly as the valence-virtual
   !!    orbitals are found against the minimal basis;
   !! 3. within that part each atom claims the orbitals closest to its own
   !!    correlating shells, and the claims are orthogonalised symmetrically.
   !!
   !! The result is a set of orthonormal quasi-atomic correlating orbitals, each
   !! on one atom, and the electrons of the correlated one-particle density
   !! resolve into those in the quasi-atomic span, those in the correlating
   !! span, and a remainder that is reported rather than dropped.
   !!
   !! The construction follows the singular-value projections of Lu, Wang,
   !! Schmidt, Bytautas, Ho and Ruedenberg, J. Chem. Phys. 120, 2629 (2004),
   !! and of West, Schmidt, Gordon and Ruedenberg, J. Chem. Phys. 139, 234107
   !! (2013), who introduced correlating orbitals beside the quasi-atomic ones;
   !! the atomic natural orbitals it projects on are a minimal general
   !! contraction in the sense of Almlof and Taylor, J. Chem. Phys. 86, 4070
   !! (1987), and Widmark, Malmqvist and Roos, Theor. Chim. Acta 77, 291 (1990).
   use pic_types, only: dp
   use pic_io, only: to_char
   use pic_blas_interfaces, only: pic_gemm
   use pic_lapack_interfaces, only: pic_syev
   use pic_logger, only: logger => global_logger
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_czt_integrals, only: czt_molecule_t, mixed_basis_overlap, atom_ao_blocks
   use mqc_quao_correlating_types, only: quao_correlating_t
   implicit none
   private

   public :: correlating_result_t
   public :: quasi_atomic_correlating_orbitals
   public :: summarize_correlating
   public :: print_correlating_report

   real(dp), parameter :: NULL_OVERLAP = 1.0e-8_dp
      !! An eigenvalue of an overlap or projector below this is a direction that
      !! is not there. The correlating shells of one atom are orthonormal and
      !! those of neighbours overlap modestly, so nothing legitimate comes near.

   real(dp), parameter :: PROJECTOR_SPLIT = 0.5_dp
      !! A projector's eigenvalues are zero and one; anything above this is
      !! the one.

   type :: correlating_result_t
      !! The quasi-atomic correlating orbitals of one molecule and what they hold
      integer :: n_orbitals = 0
      real(dp), allocatable :: orbitals(:, :)
         !! (n_ao, n_orbitals) in the molecule's basis: orthonormal, and
         !! orthogonal to the core and valence-internal orbitals
      integer, allocatable :: atom_of(:)
         !! (n_orbitals) the atom each belongs to, 1-based
      real(dp), allocatable :: overlap(:)
         !! (n_orbitals) the singular value each was claimed with: the norm of
         !! its projection on its atom's correlating shells, before the
         !! interatomic orthogonalisation. One is a free-atom correlating
         !! orbital found intact.
      real(dp), allocatable :: population(:)
         !! (n_orbitals) electrons in each
      real(dp), allocatable :: atom_population(:)
         !! (n_atoms) electrons in each atom's correlating orbitals
      real(dp) :: n_electrons = 0.0_dp
         !! Trace of the density analysed
      real(dp) :: internal_electrons = 0.0_dp
         !! Electrons in the core and valence-internal space, which is the span
         !! of the quasi-atomic orbitals
      real(dp) :: correlating_electrons = 0.0_dp
         !! Electrons in the quasi-atomic correlating orbitals
      real(dp) :: remainder = 0.0_dp
         !! Electrons in neither: `n_electrons - internal_electrons -
         !! correlating_electrons`
      integer :: n_external = 0
         !! Dimension of the external space the orbitals were drawn from
   end type correlating_result_t

contains

   subroutine symmetric_eigen(matrix, values, error, what)
      !! Eigenvalues ascending, eigenvectors over `matrix`
      real(dp), intent(inout) :: matrix(:, :)
      real(dp), allocatable, intent(out) :: values(:)
      type(error_t), intent(inout) :: error
      character(len=*), intent(in) :: what

      integer :: info

      allocate (values(size(matrix, 1)))
      if (size(matrix, 1) == 0) return
      call pic_syev(matrix, values, jobz="V", uplo="U", info=info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "the quasi-atomic correlating orbitals: "// &
                        what//" could not be diagonalised, LAPACK info "// &
                        to_char(info)//".")
      end if
   end subroutine symmetric_eigen

   subroutine inverse_root(matrix, root, error, what)
      !! `matrix^(-1/2)` for a symmetric positive definite matrix
      real(dp), intent(in) :: matrix(:, :)
      real(dp), allocatable, intent(out) :: root(:, :)
      type(error_t), intent(inout) :: error
      character(len=*), intent(in) :: what

      real(dp), allocatable :: vectors(:, :), values(:), scaled(:, :)
      integer :: n, i

      n = size(matrix, 1)
      allocate (root(n, n))
      if (n == 0) return
      vectors = 0.5_dp*(matrix + transpose(matrix))
      call symmetric_eigen(vectors, values, error, what)
      if (error%has_error()) return
      if (values(1) < NULL_OVERLAP) then
         call error%set(ERROR_VALIDATION, "the quasi-atomic correlating orbitals: "// &
                        what//" is singular, with a smallest eigenvalue of "// &
                        to_char(values(1))//".")
         return
      end if
      allocate (scaled(n, n))
      do i = 1, n
         scaled(:, i) = vectors(:, i)/sqrt(values(i))
      end do
      call pic_gemm(scaled, vectors, root, transb="T")
   end subroutine inverse_root

   subroutine leading_left_vectors(matrix, n_wanted, vectors, singular, error, what)
      !! The left singular vectors of `matrix` with the largest singular values
      !!
      !! Through the eigenvectors of `matrix * matrix^T`, which is all an SVD
      !! is needed for here and keeps the routine on a symmetric eigensolver.
      real(dp), intent(in) :: matrix(:, :)    !! (n_rows, n_columns)
      integer, intent(in) :: n_wanted
      real(dp), allocatable, intent(out) :: vectors(:, :)   !! (n_rows, n_wanted)
      real(dp), allocatable, intent(out) :: singular(:)     !! (n_wanted), descending
      type(error_t), intent(inout) :: error
      character(len=*), intent(in) :: what

      real(dp), allocatable :: gram(:, :), values(:)
      integer :: n_rows, i

      n_rows = size(matrix, 1)
      allocate (vectors(n_rows, n_wanted), singular(n_wanted))
      if (n_wanted == 0) return
      allocate (gram(n_rows, n_rows))
      call pic_gemm(matrix, matrix, gram, transb="T")
      gram = 0.5_dp*(gram + transpose(gram))
      call symmetric_eigen(gram, values, error, what)
      if (error%has_error()) return
      do i = 1, n_wanted
         vectors(:, i) = gram(:, n_rows + 1 - i)
         singular(i) = sqrt(max(values(n_rows + 1 - i), 0.0_dp))
      end do
   end subroutine leading_left_vectors

   subroutine quasi_atomic_correlating_orbitals(mol, correlating, overlap, orbitals, &
                                                occupations, internal, result, error)
      !! Assign the external part of a correlated density to atoms
      type(czt_molecule_t), intent(in) :: mol
      type(czt_molecule_t), intent(in) :: correlating
         !! The atomic correlating shells on this molecule's nuclei
      real(dp), intent(in) :: overlap(:, :)       !! AO overlap of `mol`, (n_ao, n_ao)
      real(dp), intent(in) :: orbitals(:, :)
         !! (n_ao, n_mo) natural orbitals of the density analysed, orthonormal
      real(dp), intent(in) :: occupations(:)      !! (n_mo) their occupations
      real(dp), intent(in) :: internal(:, :)
         !! (n_ao, n_internal) the core and valence-internal orbitals:
         !! orthonormal, and inside the span of `orbitals`
      type(correlating_result_t), intent(out) :: result
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: mixed(:, :), s_corr(:, :), root(:, :), block_root(:, :)
      real(dp), allocatable :: s_orbitals(:, :), in_mo(:, :), projector(:, :), values(:)
      real(dp), allocatable :: external(:, :), against(:, :), work(:, :), selected(:, :)
      real(dp), allocatable :: left(:, :), singular(:), claims(:, :), gram(:, :)
      real(dp), allocatable :: weights(:, :)
      integer, allocatable :: offsets(:), counts(:)
      integer :: n_ao, n_mo, n_internal, n_corr, n_external, natm
      integer :: i, iatom, first, cursor

      if (error%has_error()) return
      n_ao = size(orbitals, 1)
      n_mo = size(orbitals, 2)
      n_internal = size(internal, 2)
      n_corr = correlating%nao
      natm = mol%natm
      if (size(occupations) /= n_mo) then
         call error%set(ERROR_VALIDATION, "the quasi-atomic correlating orbitals were "// &
                        "given "//to_char(size(occupations))//" occupations for "// &
                        to_char(n_mo)//" natural orbitals.")
         return
      end if

      ! The external space: what is left of the orbital space once the
      ! internal orbitals are projected out, in the basis of the natural
      ! orbitals. The projector has eigenvalue one on it and zero on the
      ! internal orbitals.
      allocate (s_orbitals(n_ao, n_mo), in_mo(n_mo, n_internal), projector(n_mo, n_mo))
      call pic_gemm(overlap, orbitals, s_orbitals)
      call pic_gemm(s_orbitals, internal, in_mo, transa="T")
      call pic_gemm(in_mo, in_mo, projector, transb="T")
      projector = -0.5_dp*(projector + transpose(projector))
      do i = 1, n_mo
         projector(i, i) = projector(i, i) + 1.0_dp
      end do
      call symmetric_eigen(projector, values, error, "the external projector")
      if (error%has_error()) return
      n_external = count(values > PROJECTOR_SPLIT)
      if (n_external /= n_mo - n_internal) then
         call error%set(ERROR_VALIDATION, "the quasi-atomic correlating orbitals: the "// &
                        to_char(n_internal)//" core and valence-internal orbitals "// &
                        "leave an external space of "//to_char(n_external)// &
                        " orbitals in "//to_char(n_mo)//", where "// &
                        to_char(n_mo - n_internal)//" was expected. They are not "// &
                        "orthonormal, or not inside the orbital space.")
         return
      end if
      result%n_external = n_external
      if (n_external < n_corr) then
         call error%set(ERROR_VALIDATION, "the atomic correlating shells of this "// &
                        "molecule hold "//to_char(n_corr)//" orbitals and its basis "// &
                        "leaves only "//to_char(n_external)//" outside the minimal-"// &
                        "basis span. The correlated density cannot be resolved onto "// &
                        "them in a basis this small; a polarised triple-zeta basis "// &
                        "or better has room.")
         return
      end if
      allocate (external(n_ao, n_external))
      call pic_gemm(orbitals, projector(:, n_mo - n_external + 1:n_mo), external)

      ! < external | correlating shells >, the shells orthogonalised among
      ! themselves so that the singular values are norms of projections.
      call correlating%overlap(s_corr)
      call mixed_basis_overlap(mol, correlating, mixed, error)
      if (error%has_error()) return
      call inverse_root(s_corr, root, error, "the overlap of the correlating shells")
      if (error%has_error()) return
      allocate (work(n_external, n_corr), against(n_external, n_corr))
      call pic_gemm(external, mixed, work, transa="T")
      call pic_gemm(work, root, against)
      call leading_left_vectors(against, n_corr, left, singular, error, &
                                "the overlap with the correlating shells")
      if (error%has_error()) return
      allocate (selected(n_ao, n_corr))
      call pic_gemm(external, left, selected)

      ! Each atom's claim on that space, from its own shells alone.
      allocate (offsets(natm), counts(natm))
      call atom_ao_blocks(correlating, offsets, counts)
      allocate (claims(n_ao, n_corr), result%atom_of(n_corr), result%overlap(n_corr))
      deallocate (work)
      cursor = 0
      do iatom = 1, natm
         if (counts(iatom) == 0) cycle
         first = offsets(iatom) + 1
         call inverse_root(s_corr(first:first + counts(iatom) - 1, &
                                  first:first + counts(iatom) - 1), block_root, error, &
                           "the overlap of one atom's correlating shells")
         if (error%has_error()) return
         allocate (work(n_corr, counts(iatom)))
         call pic_gemm(selected, mixed(:, first:first + counts(iatom) - 1), work, &
                       transa="T")
         work = matmul(work, block_root)
         call leading_left_vectors(work, counts(iatom), left, singular, error, &
                                   "one atom's claim on the correlating space")
         if (error%has_error()) return
         claims(:, cursor + 1:cursor + counts(iatom)) = matmul(selected, left)
         result%atom_of(cursor + 1:cursor + counts(iatom)) = iatom
         result%overlap(cursor + 1:cursor + counts(iatom)) = singular
         cursor = cursor + counts(iatom)
         deallocate (work)
      end do

      ! Claims of different atoms overlap; orthogonalise them symmetrically,
      ! which moves each as little as the others allow.
      allocate (work(n_ao, n_corr), gram(n_corr, n_corr))
      call pic_gemm(overlap, claims, work)
      call pic_gemm(claims, work, gram, transa="T")
      call inverse_root(gram, root, error, "the overlap of the atomic claims")
      if (error%has_error()) return
      result%n_orbitals = n_corr
      allocate (result%orbitals(n_ao, n_corr))
      call pic_gemm(claims, root, result%orbitals)

      ! Electrons: p_q = sum_i n_i <q|i>^2 for an orbital q, the density being
      ! diagonal in the natural orbitals.
      deallocate (work)
      allocate (weights(n_mo, n_corr), result%population(n_corr))
      call pic_gemm(s_orbitals, result%orbitals, weights, transa="T")
      do i = 1, n_corr
         result%population(i) = sum(occupations*weights(:, i)**2)
      end do
      allocate (result%atom_population(natm))
      result%atom_population = 0.0_dp
      do i = 1, n_corr
         result%atom_population(result%atom_of(i)) = &
            result%atom_population(result%atom_of(i)) + result%population(i)
      end do

      result%n_electrons = sum(occupations)
      result%internal_electrons = 0.0_dp
      do i = 1, n_internal
         result%internal_electrons = result%internal_electrons + &
                                     sum(occupations*in_mo(:, i)**2)
      end do
      result%correlating_electrons = sum(result%population)
      result%remainder = result%n_electrons - result%internal_electrons - &
                         result%correlating_electrons
   end subroutine quasi_atomic_correlating_orbitals

   function summarize_correlating(result, n_atoms, set_name, has_shells) result(summary)
      !! What the correlating orbitals hold, atom by atom, without the orbitals
      !!
      !! The numbers the report prints and the output file carries: the same
      !! ones, from this one place.
      type(correlating_result_t), intent(in) :: result
      integer, intent(in) :: n_atoms
      character(len=*), intent(in) :: set_name   !! The correlating basis used
      logical, intent(in), optional :: has_shells(:)
         !! (n_atoms) whether the basis holds shells for each atom's element.
         !! Absent, an atom is taken to have them exactly when it has orbitals.
      type(quao_correlating_t) :: summary

      integer :: iatom

      summary%correlating_basis = trim(set_name)
      allocate (summary%n_orbitals(n_atoms), summary%atom_electrons(n_atoms))
      allocate (summary%weakest_overlap(n_atoms), summary%has_shells(n_atoms))
      summary%atom_electrons = 0.0_dp
      summary%weakest_overlap = 0.0_dp
      do iatom = 1, n_atoms
         summary%n_orbitals(iatom) = count(result%atom_of == iatom)
         if (summary%n_orbitals(iatom) == 0) cycle
         summary%atom_electrons(iatom) = result%atom_population(iatom)
         summary%weakest_overlap(iatom) = minval(result%overlap, &
                                                 mask=result%atom_of == iatom)
      end do
      summary%has_shells = summary%n_orbitals > 0
      if (present(has_shells)) summary%has_shells = has_shells
      summary%density_electrons = result%n_electrons
      summary%quasi_atomic_electrons = result%internal_electrons
      summary%correlating_electrons = result%correlating_electrons
      summary%remainder = result%remainder
      summary%available = .true.
   end function summarize_correlating

   subroutine print_correlating_report(summary, element_symbols)
      !! Where the electrons of the correlated density are, atom by atom
      !!
      !! An atom the set has no shells for is listed as such rather than left
      !! out, since whatever it would have held is in the remainder.
      type(quao_correlating_t), intent(in) :: summary
      character(len=*), intent(in) :: element_symbols(:)

      character(len=120) :: line
      integer :: iatom

      if (.not. summary%available) return
      call logger%info("")
      call logger%info("  Quasi-atomic correlating orbitals ("// &
                       summary%correlating_basis//")")
      call logger%info("  "//repeat("-", 60))
      call logger%info("    atom      orbitals   electrons   weakest overlap")
      do iatom = 1, size(element_symbols)
         if (summary%n_orbitals(iatom) == 0) then
            if (.not. summary%has_shells(iatom)) then
               write (line, "(4x,a2,i4,6x,a)") element_symbols(iatom), iatom, &
                  "no correlating shells in this set"
               call logger%info(trim(line))
            end if
            cycle
         end if
         write (line, "(4x,a2,i4,i10,f13.6,f14.4)") element_symbols(iatom), iatom, &
            summary%n_orbitals(iatom), summary%atom_electrons(iatom), &
            summary%weakest_overlap(iatom)
         call logger%info(trim(line))
      end do
      call logger%info("  "//repeat("-", 60))
      write (line, "(4x,a,f14.6)") "electrons in the density analysed   ", &
         summary%density_electrons
      call logger%info(trim(line))
      write (line, "(4x,a,f14.6)") "in the quasi-atomic orbitals        ", &
         summary%quasi_atomic_electrons
      call logger%info(trim(line))
      write (line, "(4x,a,f14.6)") "in the correlating orbitals         ", &
         summary%correlating_electrons
      call logger%info(trim(line))
      write (line, "(4x,a,f14.6)") "in neither                          ", &
         summary%remainder
      call logger%info(trim(line))
   end subroutine print_correlating_report

end module mqc_czt_correlating
