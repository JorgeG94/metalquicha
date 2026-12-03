!! The SCF's linear algebra, one irreducible representation at a time
module mqc_scf_symmetry
   !! Orthogonalisation, diagonalisation and symmetrisation in a
   !! symmetry-adapted basis.
   !!
   !! Given an SO basis `U` whose columns are grouped by irrep, the
   !! orthogonaliser built here keeps that grouping: its columns are
   !! `X_i = U_i V_i s_i^(-1/2)` from each irrep's own overlap block. `X^T F X`
   !! is then block diagonal for any operator with the symmetry of the
   !! molecule, and each block is diagonalised on its own, which is what gives
   !! every orbital exactly one irrep even where two irreps are degenerate.
   !!
   !! Nothing here knows a point group: an irrep is a run of columns, and
   !! `blocks` holds the length of each run in `X`.
   use pic_types, only: dp
   use pic_blas_interfaces, only: pic_gemm
   use pic_lapack_interfaces, only: pic_syev
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_scf_common, only: LINEAR_DEPENDENCE_TOL
   implicit none
   private

   public :: symmetry_orthogonalizer
   public :: diagonalize_blocked
   public :: symmetrize_blocked
   public :: check_irrep_occupations

contains

   subroutine symmetry_orthogonalizer(overlap, u, irrep_dim, transform, blocks, n_mo, error, &
                                      smallest_overlap, smallest_kept, threshold)
      !! Canonical orthogonalisation of each irrep's block of the overlap
      !!
      !! `build_orthogonalizer`'s twin: the same cutoff and the same optional
      !! reports, with the eigenvalues taken per irrep.
      real(dp), intent(in) :: overlap(:, :)   !! S, (n_ao, n_ao)
      real(dp), intent(in) :: u(:, :)
         !! SO basis, (n_ao, n_ao), columns grouped by irrep.
      integer, intent(in) :: irrep_dim(:)     !! Columns of `u` in each irrep
      real(dp), allocatable, intent(out) :: transform(:, :)
         !! X, (n_ao, n_mo), columns grouped by irrep; `X^T S X = 1`.
      integer, allocatable, intent(out) :: blocks(:)
         !! Columns of `transform` in each irrep.
      integer, intent(out) :: n_mo
      type(error_t), intent(inout) :: error
      real(dp), intent(out), optional :: smallest_overlap
         !! Smallest eigenvalue over every block.
      real(dp), intent(out), optional :: smallest_kept
         !! Smallest eigenvalue that survived the cutoff.
      real(dp), intent(in), optional :: threshold
         !! Eigenvalues at or below this are dropped. Absent or non-positive
         !! takes `LINEAR_DEPENDENCE_TOL`.

      real(dp), allocatable :: su(:, :), s_blk(:, :), w(:), x_all(:, :)
      real(dp) :: tol, w_min, w_kept
      integer :: n_ao, ir, nd, off, i, info

      tol = LINEAR_DEPENDENCE_TOL
      if (present(threshold)) then
         if (threshold > 0.0_dp) tol = threshold
      end if
      if (present(smallest_overlap)) smallest_overlap = 0.0_dp
      if (present(smallest_kept)) smallest_kept = 0.0_dp

      n_ao = size(overlap, 1)
      n_mo = 0
      if (size(u, 1) /= n_ao .or. size(u, 2) /= n_ao .or. sum(irrep_dim) /= n_ao) then
         call error%set(ERROR_VALIDATION, "SCF: the symmetry-adapted basis does not match the overlap matrix")
         return
      end if

      allocate (blocks(size(irrep_dim)), x_all(n_ao, n_ao))
      blocks = 0
      w_min = huge(1.0_dp)
      w_kept = huge(1.0_dp)
      off = 0
      do ir = 1, size(irrep_dim)
         nd = irrep_dim(ir)
         if (nd == 0) cycle
         allocate (su(n_ao, nd), s_blk(nd, nd), w(nd))
         call pic_gemm(overlap, u(:, off + 1:off + nd), su)
         call pic_gemm(u(:, off + 1:off + nd), su, s_blk, transa="T")
         call pic_syev(s_blk, w, jobz="V", uplo="U", info=info)
         if (info /= 0) then
            call error%set(ERROR_VALIDATION, "SCF: overlap matrix diagonalization failed")
            return
         end if
         w_min = min(w_min, w(1))
         ! `su` is free again: reuse it for U_i V
         call pic_gemm(u(:, off + 1:off + nd), s_blk, su)
         do i = 1, nd
            if (w(i) <= tol) cycle
            n_mo = n_mo + 1
            blocks(ir) = blocks(ir) + 1
            w_kept = min(w_kept, w(i))
            x_all(:, n_mo) = su(:, i)/sqrt(w(i))
         end do
         off = off + nd
         deallocate (su, s_blk, w)
      end do

      if (present(smallest_overlap)) smallest_overlap = w_min
      if (n_mo == 0) then
         call error%set(ERROR_VALIDATION, "SCF: overlap matrix is singular")
         return
      end if
      if (present(smallest_kept)) smallest_kept = w_kept
      allocate (transform(n_ao, n_mo))
      transform = x_all(:, 1:n_mo)
   end subroutine symmetry_orthogonalizer

   subroutine check_irrep_occupations(blocks, occupied, n_expected, what, error)
      !! Refuse occupations per irrep that the basis or the electron count rules out
      integer, intent(in) :: blocks(:)     !! Orbitals each irrep has
      integer, intent(in) :: occupied(:)   !! Orbitals to occupy in each
      integer, intent(in) :: n_expected    !! What they have to add up to
      character(len=*), intent(in) :: what  !! Names the list in a message
      type(error_t), intent(inout) :: error

      character(len=32) :: got, want

      if (size(occupied) /= size(blocks)) then
         write (got, "(i0)") size(occupied)
         write (want, "(i0)") size(blocks)
         call error%set(ERROR_VALIDATION, what//" lists "//trim(got)// &
                        " irreps and the point group has "//trim(want)//".")
         return
      end if
      if (any(occupied < 0) .or. any(occupied > blocks)) then
         call error%set(ERROR_VALIDATION, what//" asks an irrep for more "// &
                        "orbitals than the basis gives it, or for fewer than none.")
         return
      end if
      if (sum(occupied) /= n_expected) then
         write (got, "(i0)") sum(occupied)
         write (want, "(i0)") n_expected
         call error%set(ERROR_VALIDATION, what//" adds up to "//trim(got)// &
                        " orbitals and the molecule fills "//trim(want)//".")
      end if
   end subroutine check_irrep_occupations

   subroutine diagonalize_blocked(fock, x, blocks, coeff, eigenvalues, irrep, error, &
                                  occupied, inner)
      !! Orbitals of a Fock matrix, each irrep's block diagonalised alone
      !!
      !! The orbitals come back in ascending energy across irreps, a tie going
      !! to the earlier irrep, so the first `n_occ` columns are the aufbau
      !! occupation exactly as they are without symmetry. Elements of
      !! `X^T F X` between irreps are never read.
      !!
      !! With `occupied` the lowest `occupied(i)` orbitals of irrep i come
      !! first, in ascending energy among themselves, and everything else
      !! after them, so the first `sum(occupied)` columns are the occupation
      !! asked for and the energies are no longer ascending across that
      !! boundary. `inner` splits the leading group the same way once more.
      real(dp), intent(in) :: fock(:, :), x(:, :)
      integer, intent(in) :: blocks(:)   !! Columns of `x` in each irrep
      real(dp), allocatable, intent(inout) :: coeff(:, :), eigenvalues(:)
      integer, allocatable, intent(inout) :: irrep(:)
         !! (n_mo): the irrep of each orbital, 1-based in the order of `blocks`.
      type(error_t), intent(inout) :: error
      integer, allocatable, intent(in), optional :: occupied(:)
         !! Orbitals of each irrep to put first; unallocated is absent
      integer, allocatable, intent(in), optional :: inner(:)
         !! Of those, how many to put first of all: the doubly occupied
         !! orbitals of a restricted open shell. Unallocated is absent.

      integer, parameter :: N_TIER = 3
      real(dp), allocatable :: work(:, :), f_blk(:, :), c_blk(:, :), e_blk(:)
      integer, allocatable :: ptr(:), first(:), limit(:, :)
      integer :: n_ao, n_mo, ir, nk, off, m, pick, info, tier

      n_ao = size(x, 1)
      n_mo = size(x, 2)
      if (sum(blocks) /= n_mo) then
         call error%set(ERROR_VALIDATION, "SCF: the irrep blocks do not add up to the orthogonaliser")
         return
      end if
      allocate (work(n_ao, n_mo), c_blk(n_ao, n_mo), e_blk(n_mo), first(size(blocks)))
      call pic_gemm(fock, x, work)                       ! F X

      off = 0
      do ir = 1, size(blocks)
         nk = blocks(ir)
         first(ir) = off
         if (nk == 0) cycle
         allocate (f_blk(nk, nk))
         call pic_gemm(x(:, off + 1:off + nk), work(:, off + 1:off + nk), f_blk, transa="T")
         call pic_syev(f_blk, e_blk(off + 1:off + nk), jobz="V", uplo="U", info=info)
         if (info /= 0) then
            call error%set(ERROR_VALIDATION, "SCF: Fock diagonalisation failed")
            return
         end if
         call pic_gemm(x(:, off + 1:off + nk), f_blk, c_blk(:, off + 1:off + nk))
         deallocate (f_blk)
         off = off + nk
      end do

      if (allocated(eigenvalues)) deallocate (eigenvalues)
      if (allocated(coeff)) deallocate (coeff)
      if (allocated(irrep)) deallocate (irrep)
      allocate (eigenvalues(n_mo), coeff(n_ao, n_mo), irrep(n_mo), ptr(size(blocks)))
      ! Each block's spectrum is ascending, so the merge only ever compares
      ! the next unused level of each irrep.
      !
      ! How far into each irrep a tier reaches. Without occupations every tier
      ! reaches the end, so the first one takes everything.
      allocate (limit(size(blocks), N_TIER))
      limit = spread(blocks, 2, N_TIER)
      if (present(occupied)) then
         if (allocated(occupied)) limit(:, 2) = min(occupied, blocks)
      end if
      limit(:, 1) = limit(:, 2)
      if (present(inner)) then
         if (allocated(inner)) limit(:, 1) = min(inner, limit(:, 2))
      end if
      ptr = 0
      m = 0
      do tier = 1, N_TIER
         do
            pick = 0
            do ir = 1, size(blocks)
               if (ptr(ir) >= limit(ir, tier)) cycle
               if (pick == 0) then
                  pick = ir
               else if (e_blk(first(ir) + ptr(ir) + 1) < e_blk(first(pick) + ptr(pick) + 1)) then
                  pick = ir
               end if
            end do
            if (pick == 0) exit
            m = m + 1
            ptr(pick) = ptr(pick) + 1
            eigenvalues(m) = e_blk(first(pick) + ptr(pick))
            coeff(:, m) = c_blk(:, first(pick) + ptr(pick))
            irrep(m) = pick
         end do
      end do
   end subroutine diagonalize_blocked

   subroutine symmetrize_blocked(fock, overlap, x, blocks)
      !! Remove from a Fock matrix what couples one irrep to another
      !!
      !! `F <- S X bd(X^T F X) X^T S`, with `bd` keeping the diagonal blocks.
      !! For an operator that already has the symmetry of the molecule this
      !! changes nothing within the span of `X`; for one that has it only to
      !! quadrature accuracy it is the gradient of the energy with respect to
      !! symmetric variations of the density.
      real(dp), intent(inout) :: fock(:, :)
      real(dp), intent(in) :: overlap(:, :), x(:, :)
      integer, intent(in) :: blocks(:)

      real(dp), allocatable :: work(:, :), f_mo(:, :), sx(:, :)
      integer :: n_ao, n_mo, ir, off, i, j
      integer, allocatable :: col_irrep(:)

      n_ao = size(x, 1)
      n_mo = size(x, 2)
      allocate (work(n_ao, n_mo), f_mo(n_mo, n_mo), sx(n_ao, n_mo), col_irrep(n_mo))
      off = 0
      do ir = 1, size(blocks)
         col_irrep(off + 1:off + blocks(ir)) = ir
         off = off + blocks(ir)
      end do
      call pic_gemm(fock, x, work)
      call pic_gemm(x, work, f_mo, transa="T")
      do j = 1, n_mo
         do i = 1, n_mo
            if (col_irrep(i) /= col_irrep(j)) f_mo(i, j) = 0.0_dp
         end do
      end do
      call pic_gemm(overlap, x, sx)
      call pic_gemm(sx, f_mo, work)
      call pic_gemm(work, sx, fock, transb="T")
   end subroutine symmetrize_blocked

end module mqc_scf_symmetry
