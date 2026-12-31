!! Carrying a CI vector from one orbital basis to another
module mqc_ci_transform
   !! A complete active space is invariant under rotation of its active
   !! orbitals: the same wave function, expanded in a different set of
   !! determinants. This module performs that re-expansion, so that a CI which
   !! has been solved in one basis need not be solved again in the other.
   !!
   !! With orbitals related by an orthogonal `T`,
   !!
   !!     |q> = sum_p |p> T(p,q)
   !!
   !! a string of creation operators factorizes into a sum over strings of the
   !! other basis with a **minor determinant** as its coefficient:
   !!
   !!     M(I,J) = det( T[ occ(I), occ(J) ] )
   !!
   !! -- rows the orbitals occupied in `I`, columns those occupied in `J`, both
   !! in ascending order. Alpha and beta factorize independently, so the whole
   !! transformation of a rectangular CI vector is two matrix products:
   !!
   !!     C' = M_alpha^T C M_beta
   !!
   !! **`M` is exactly the size of the CI vector, and the transformation costs
   !! one dimension more.** For a CAS(14,14) the products are 3432 cubed, which
   !! is dense BLAS.
   !!
   !! **`M` inherits `T`'s orthogonality**, for every electron count at once, so
   !! a violation means the rotation handed in was not what it claimed to be
   !! rather than that this arithmetic is wrong. `rotation_is_orthogonal` is the
   !! check.
   use, intrinsic :: iso_fortran_env, only: int64
   use pic_types, only: dp
   use pic_io, only: to_char
   use pic_blas_interfaces, only: pic_gemm
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_determinants, only: generate_strings, n_strings, string_address
   use mqc_davidson, only: tall_dot, tall_fill
   use mqc_ormas_space, only: ormas_space_t, ormas_strings, determinant_address
   implicit none
   private

   public :: string_rotation_matrix
   public :: transform_ci_vector
   public :: scatter_restricted_ci
   public :: gather_restricted_ci
   public :: rotation_stays_within
   public :: transform_restricted_ci
   public :: MAX_RECTANGLE
   public :: rotation_is_orthogonal
   public :: orthogonality_defect

   real(dp), parameter :: TOL_ORTHOGONAL = 1.0e-10_dp
      !! How far `T^T T` may sit from the identity, per element
   integer(int64), parameter :: MAX_RECTANGLE = 2_int64**28
      !! Determinants, about 2.1 GB of coefficients: the ceiling on
      !! `scatter_restricted_ci`, which spends the complete space even where the
      !! space being written out is a restricted one. Public because a caller
      !! that would need the rectangle can refuse before computing anything.
   integer(int64), parameter :: TURN_ELEMENTS = 32768_int64
      !! Elements a thread takes at a time in `transform_restricted_ci`, a
      !! quarter of a megabyte
   real(dp), parameter :: TOL_NORM = 1.0e-8_dp
      !! How far the transformed vector's norm may drift from the original's.
      !! An orthogonal transformation preserves it exactly, so this tolerates
      !! the accumulated rounding of two matrix products and no more.

   type :: minor_matrix_t
      !! The string rotation of one subspace holding one number of electrons
      real(dp), allocatable :: m(:, :)
         !! As `string_rotation_matrix` gives it. Unallocated for a count no
         !! occupation class has.
   contains
      procedure :: destroy => minor_matrix_destroy
   end type minor_matrix_t

contains

   subroutine minor_matrix_destroy(this)
      !! Give back the matrix
      class(minor_matrix_t), intent(inout) :: this

      if (allocated(this%m)) deallocate (this%m)
   end subroutine minor_matrix_destroy

   pure function rotation_is_orthogonal(rotation) result(orthogonal)
      !! Whether `T^T T` is the identity to `TOL_ORTHOGONAL`
      !!
      !! The precondition for everything below: a non-orthogonal rotation does
      !! not relate two orthonormal determinant bases, so its minors are not a
      !! transformation of anything.
      real(dp), intent(in) :: rotation(:, :)
      logical :: orthogonal

      orthogonal = orthogonality_defect(rotation) <= TOL_ORTHOGONAL
   end function rotation_is_orthogonal

   pure function orthogonality_defect(rotation) result(defect)
      !! The largest element of `T^T T - I`, or `huge` if `T` is not square
      !!
      !! The size of the miss is the diagnosis: two orthonormal bases of the
      !! *same* space differ by rounding, two bases of spaces that merely share
      !! a dimension by far more.
      real(dp), intent(in) :: rotation(:, :)
      real(dp) :: defect

      real(dp) :: element
      integer :: n, i, j, k

      n = size(rotation, 1)
      if (size(rotation, 2) /= n) then
         defect = huge(1.0_dp)
         return
      end if
      defect = 0.0_dp
      do j = 1, n
         do i = 1, n
            element = 0.0_dp
            do k = 1, n
               element = element + rotation(k, i)*rotation(k, j)
            end do
            if (i == j) element = element - 1.0_dp
            defect = max(defect, abs(element))
         end do
      end do
   end function orthogonality_defect

   subroutine string_rotation_matrix(rotation, n_electrons, matrix, error)
      !! The determinant-basis image of an orbital rotation, for one spin
      !!
      !! `matrix(I,J)` is the amplitude of target-basis string `J` in
      !! source-basis string `I`, so a source-basis vector is carried over by
      !! `matrix^T`. Strings are indexed as `generate_strings` orders them,
      !! which is ascending bit pattern, and the orbitals within a string are
      !! taken in ascending order -- the same convention the creation operators
      !! are written in throughout `mqc_determinants`, which is what makes the
      !! minor's sign the determinant's sign with no correction.
      real(dp), intent(in) :: rotation(:, :)
         !! (n_orbitals, n_orbitals) orthogonal. Column `q` expands target
         !! orbital `q` in the source orbitals, which is the direction
         !! `|q> = sum_p |p> T(p,q)` is written in.
      integer, intent(in) :: n_electrons
         !! Of one spin. The two spins of a CI vector need one call each unless
         !! their counts agree, in which case one matrix serves both.
      real(dp), allocatable, intent(out) :: matrix(:, :)
         !! (n_strings, n_strings)
      type(error_t), intent(inout) :: error

      integer(int64), allocatable :: strings(:)
      integer, allocatable :: occupancy(:, :)
      real(dp), allocatable :: rows(:, :), work(:, :)
      integer :: n_orb, n_str, i, j, k, p, filled

      if (error%has_error()) return

      n_orb = size(rotation, 1)
      if (size(rotation, 2) /= n_orb) then
         call error%set(ERROR_VALIDATION, "the orbital rotation is "// &
                        to_char(n_orb)//" by "//to_char(size(rotation, 2))// &
                        ", and a rotation between two bases of the same space "// &
                        "is square.")
         return
      end if
      if (.not. rotation_is_orthogonal(rotation)) then
         call error%set(ERROR_VALIDATION, "the orbital rotation is not orthogonal, so "// &
                        "it does not relate two orthonormal sets of determinants and "// &
                        "the transformation would not preserve the wave function.")
         return
      end if

      call generate_strings(n_orb, n_electrons, strings, error)
      if (error%has_error()) return
      n_str = size(strings)
      allocate (matrix(n_str, n_str))

      if (n_electrons == 0) then
         ! One string, holding nothing, and the empty determinant is the same
         ! object in either basis. The minor of an empty submatrix is one.
         matrix = 1.0_dp
         deallocate (strings)
         return
      end if

      ! Which orbitals each string occupies, ascending, once rather than once
      ! per pair.
      allocate (occupancy(n_electrons, n_str))
      do i = 1, n_str
         filled = 0
         do p = 1, n_orb
            if (btest(strings(i), p - 1)) then
               filled = filled + 1
               occupancy(filled, i) = p
            end if
         end do
      end do

      ! For a fixed source string the rows of the submatrix are the same for
      ! every target string, so only the columns gathered from them change.
      !$omp parallel default(shared) private(i, j, k, rows, work)
      allocate (rows(n_electrons, n_orb), work(n_electrons, n_electrons))
      !$omp do schedule(static)
      do i = 1, n_str
         do k = 1, n_electrons
            rows(k, :) = rotation(occupancy(k, i), :)
         end do
         do j = 1, n_str
            do k = 1, n_electrons
               work(:, k) = rows(:, occupancy(k, j))
            end do
            matrix(i, j) = determinant(work)
         end do
      end do
      !$omp end do
      deallocate (rows, work)
      !$omp end parallel

      deallocate (strings, occupancy)
   end subroutine string_rotation_matrix

   pure function determinant(a) result(value)
      !! Gaussian elimination with partial pivoting, on a copy
      !!
      !! The dimension is the electron count of one spin, and this is called
      !! once per pair of strings.
      real(dp), intent(in) :: a(:, :)
      real(dp) :: value

      real(dp) :: matrix(size(a, 1), size(a, 1))
      real(dp) :: row(size(a, 1))
      real(dp) :: factor
      integer :: n, i, j, pivot

      n = size(a, 1)
      matrix = a
      value = 1.0_dp
      do i = 1, n
         pivot = i
         do j = i + 1, n
            if (abs(matrix(j, i)) > abs(matrix(pivot, i))) pivot = j
         end do
         if (matrix(pivot, i) == 0.0_dp) then
            ! A singular submatrix is not an error: it means these two strings
            ! do not overlap, which most pairs do not.
            value = 0.0_dp
            return
         end if
         if (pivot /= i) then
            row = matrix(i, :)
            matrix(i, :) = matrix(pivot, :)
            matrix(pivot, :) = row
            value = -value
         end if
         value = value*matrix(i, i)
         do j = i + 1, n
            factor = matrix(j, i)/matrix(i, i)
            matrix(j, i + 1:n) = matrix(j, i + 1:n) - factor*matrix(i, i + 1:n)
         end do
      end do
   end function determinant

   subroutine scatter_restricted_ci(space, flat, ci, error)
      !! Lay a restricted-space CI vector out over the complete space
      !!
      !! An occupation-restricted space (ORMAS) keeps a chosen subset of the
      !! determinants, so its coefficients arrive as a flat list rather than an
      !! alpha-by-beta rectangle. This writes them into the rectangle, zero
      !! everywhere the restriction excluded, which is the same wave function
      !! written in the complete basis.
      !!
      !! **This exists so that a restricted wave function can be rotated at
      !! all.** A restricted space is not closed under rotation of its active
      !! orbitals, so a rotation carries such a wave function out of its own
      !! space and the answer lives in the complete space. A rotation that mixes
      !! no two subspaces is the exception, and `transform_restricted_ci` its
      !! route.
      !!
      !! The restriction buys a cheap *solve* and this spends the complete space
      !! to store the result, which `MAX_RECTANGLE` bounds.
      type(ormas_space_t), intent(in) :: space
      real(dp), intent(in) :: flat(:)          !! (space%n_determinants)
      real(dp), allocatable, intent(out) :: ci(:, :)
      type(error_t), intent(inout) :: error

      integer(int64), allocatable :: alpha(:), beta(:)
      integer(int64) :: n_full_alpha, n_full_beta, address
      integer :: n_orb, ia, ib, fa, fb, ga, gb
      real(dp) :: before, after
      real(dp) :: rectangle   !! Determinants of the complete space
      character(len=16) :: text

      if (error%has_error()) return

      n_orb = space%n_active_orbitals
      n_full_alpha = n_strings(n_orb, space%n_alpha)
      n_full_beta = n_strings(n_orb, space%n_beta)
      ! In floating point: the product of two string counts passes an integer
      ! from 35 active orbitals, and a negative one is under any bound.
      rectangle = real(n_full_alpha, dp)*real(n_full_beta, dp)
      if (rectangle > real(MAX_RECTANGLE, dp)) then
         write (text, "(es9.2)") rectangle
         call error%set(ERROR_VALIDATION, "the restricted space holds "// &
                        to_char(space%n_determinants)//" determinants, but the "// &
                        "complete space it would have to be written out over holds "// &
                        trim(adjustl(text))//", which is past what this "// &
                        "can allocate. The restriction makes the wave function "// &
                        "affordable to solve for and not to rotate.")
         return
      end if
      if (size(flat, kind=int64) /= space%n_determinants) then
         call error%set(ERROR_VALIDATION, "the coefficient list holds "// &
                        to_char(size(flat, kind=int64))//" values and the restricted space has "// &
                        to_char(space%n_determinants)//" determinants.")
         return
      end if

      call ormas_strings(space, alpha, beta, error)
      if (error%has_error()) return

      allocate (ci(n_full_alpha, n_full_beta))
      ci = 0.0_dp
      do ia = 1, size(alpha)
         ga = space%alpha_string_class(ia)
         fa = string_address(n_orb, space%n_alpha, alpha(ia))
         do ib = 1, size(beta)
            gb = space%beta_string_class(ib)
            ! `determinant_address` returns a plausible number for an
            ! incompatible pair rather than a signal, so the gate is here.
            if (.not. space%compatible(gb, ga)) cycle
            fb = string_address(n_orb, space%n_beta, beta(ib))
            address = determinant_address(space, ia, ib)
            ci(fa, fb) = flat(address)
         end do
      end do

      ! A collision in the addressing shows up here and nowhere else downstream.
      before = sum(flat**2)
      after = sum(ci**2)
      if (abs(after - before) > TOL_NORM*max(1.0_dp, before)) then
         call error%set(ERROR_VALIDATION, "the restricted coefficients did not "// &
                        "survive being written out over the complete space, so two "// &
                        "determinants were given the same address or one was missed.")
         return
      end if

      deallocate (alpha, beta)
   end subroutine scatter_restricted_ci

   subroutine gather_restricted_ci(space, ci, flat, error)
      !! What of a complete space's rectangle lies in a restricted space
      !!
      !! `scatter_restricted_ci` backwards, for a rectangle it wrote.
      type(ormas_space_t), intent(in) :: space
      real(dp), intent(in) :: ci(:, :)   !! (n_alpha_strings, n_beta_strings)
      real(dp), allocatable, intent(out) :: flat(:)   !! (space%n_determinants)
      type(error_t), intent(inout) :: error

      integer(int64), allocatable :: alpha(:), beta(:)
      integer :: ia, ib

      if (error%has_error()) return
      call ormas_strings(space, alpha, beta, error)
      if (error%has_error()) return
      allocate (flat(space%n_determinants))
      do ia = 1, size(alpha)
         do ib = 1, size(beta)
            if (.not. space%compatible(space%beta_string_class(ib), &
                                       space%alpha_string_class(ia))) cycle
            flat(determinant_address(space, ia, ib)) = &
               ci(string_address(space%n_active_orbitals, space%n_alpha, alpha(ia)), &
                  string_address(space%n_active_orbitals, space%n_beta, beta(ib)))
         end do
      end do
   end subroutine gather_restricted_ci

   pure function rotation_stays_within(first_orbital, rotation) result(within)
      !! Whether a rotation mixes no two subspaces of a partition
      !!
      !! What a restricted wave function needs to be re-expanded in its own
      !! space: a rotation inside a subspace moves no electron between two, so
      !! every occupation class keeps its determinants.
      integer, intent(in) :: first_orbital(:)
         !! The orbital each subspace starts at, ascending from one
      real(dp), intent(in) :: rotation(:, :)
         !! Both indices ordered by subspace
      logical :: within

      integer :: k, lo, hi, n

      n = size(rotation, 1)
      within = size(rotation, 2) == n
      if (.not. within) return
      do k = 1, size(first_orbital)
         lo = first_orbital(k)
         hi = n
         if (k < size(first_orbital)) hi = first_orbital(k + 1) - 1
         if (any(abs(rotation(:lo - 1, lo:hi)) > TOL_ORTHOGONAL) .or. &
             any(abs(rotation(hi + 1:, lo:hi)) > TOL_ORTHOGONAL)) within = .false.
      end do
   end function rotation_stays_within

   subroutine transform_restricted_ci(space, rotation, flat, transformed, error)
      !! Re-expand a restricted CI vector in rotated orbitals, inside its space
      !!
      !! For a rotation that mixes no two subspaces, which is checked.
      ! The string rotation is then block diagonal by occupation class, and
      ! within a class it is the Kronecker product of one minor matrix per
      ! subspace, so nothing here is larger than one block of the vector or one
      ! subspace's strings squared. The subspaces are ascending ranges of
      ! orbitals, so a string's minor is the product of its subspaces' with no
      ! sign.
      type(ormas_space_t), intent(in) :: space
      real(dp), intent(in) :: rotation(:, :)
         !! (n_active, n_active), as `string_rotation_matrix` takes it
      real(dp), intent(in) :: flat(:)          !! (space%n_determinants)
      real(dp), allocatable, intent(out) :: transformed(:)
      type(error_t), intent(inout) :: error

      type(minor_matrix_t), allocatable :: minors(:, :)
      real(dp), allocatable :: block(:)
      integer(int64) :: at, a
      integer :: k, n, ga, gb, lo, hi, nb, na, ia
      real(dp) :: before, after

      if (error%has_error()) return
      if (size(flat, kind=int64) /= space%n_determinants .or. &
          size(rotation, 1) /= space%n_active_orbitals) then
         call error%set(ERROR_VALIDATION, "the coefficient list or the orbital "// &
                        "rotation does not belong to this restricted space.")
         return
      end if
      if (.not. rotation_stays_within(space%first_orbital, rotation)) then
         call error%set(ERROR_VALIDATION, "the orbital rotation mixes two "// &
                        "occupation-restricted subspaces, so it carries the wave "// &
                        "function out of its own space.")
         return
      end if

      allocate (minors(space%n_subspaces, 0:maxval(space%n_orbitals)))
      do k = 1, space%n_subspaces
         lo = space%first_orbital(k)
         hi = lo + space%n_orbitals(k) - 1
         do n = 0, space%n_orbitals(k)
            if (.not. (any(space%alpha_class(k, :) == n) .or. &
                       any(space%beta_class(k, :) == n))) cycle
            call string_rotation_matrix(rotation(lo:hi, lo:hi), n, minors(k, n)%m, error)
            if (error%has_error()) return
         end do
      end do

      allocate (transformed, mold=flat)
      call tall_fill(0.0_dp, transformed)
      do ga = 1, space%n_alpha_classes
         na = int(space%alpha_class_size(ga))
         do gb = 1, space%n_beta_classes
            if (.not. space%compatible(gb, ga)) cycle
            nb = int(space%beta_class_size(gb))
            ! One dense block, beta running fastest and, within either spin, the
            ! last subspace fastest.
            allocate (block(int(na, int64)*nb))
            !$omp parallel do default(shared) schedule(static) private(ia, a, at)
            do ia = 1, na
               a = space%alpha_offset(ga) + ia
               at = space%alpha_base(a) + space%block_offset(gb, ga)
               block((ia - 1_int64)*nb + 1:int(ia, int64)*nb) = flat(at + 1:at + nb)
            end do
            !$omp end parallel do
            ! Every factor turns the index it acted on to the back, so after all
            ! of them the block is in its first order again.
            do k = space%n_subspaces, 1, -1
               call apply_and_turn(minors(k, space%beta_class(k, gb))%m, block)
            end do
            do k = space%n_subspaces, 1, -1
               call apply_and_turn(minors(k, space%alpha_class(k, ga))%m, block)
            end do
            !$omp parallel do default(shared) schedule(static) private(ia, a, at)
            do ia = 1, na
               a = space%alpha_offset(ga) + ia
               at = space%alpha_base(a) + space%block_offset(gb, ga)
               transformed(at + 1:at + nb) = block((ia - 1_int64)*nb + 1:int(ia, int64)*nb)
            end do
            !$omp end parallel do
            deallocate (block)
         end do
      end do

      before = tall_dot(flat, flat)
      after = tall_dot(transformed, transformed)
      if (abs(after - before) > TOL_NORM*max(1.0_dp, before)) then
         call error%set(ERROR_VALIDATION, "the restricted CI vector changed norm "// &
                        "under an orthogonal rotation, by "//to_char(after - before)//".")
      end if
   end subroutine transform_restricted_ci

   subroutine apply_and_turn(minor, block)
      !! `X^T M` for the block seen as `X`, with `M`'s index the fastest of `X`
      !!
      !! The index acted on comes out slowest, and the next one fastest. The
      !! BLAS is called from inside the threads.
      real(dp), intent(in) :: minor(:, :)
      real(dp), allocatable, intent(inout) :: block(:)

      real(dp), allocatable :: turned(:), before(:, :), after(:, :)
      integer(int64) :: rest, first, last, width, j
      integer :: d, k

      d = size(minor, 1)
      if (d == 1) then
         ! A subspace held empty or full has one string, whose minor is a sign.
         block = minor(1, 1)*block
         return
      end if
      rest = size(block, kind=int64)/d
      width = max(1_int64, TURN_ELEMENTS/d)
      allocate (turned, mold=block)
      !$omp parallel default(shared) private(first, last, j, k, before, after)
      allocate (before(d, width), after(width, d))
      !$omp do schedule(static)
      do first = 1_int64, rest, width
         last = min(first + width - 1_int64, rest)
         do j = first, last
            before(:, j - first + 1) = block((j - 1)*d + 1:j*d)
         end do
         call pic_gemm(before(:, :last - first + 1), minor, after(:last - first + 1, :), &
                       transa="T")
         do k = 1, d
            turned((k - 1)*rest + first:(k - 1)*rest + last) = after(:last - first + 1, k)
         end do
      end do
      !$omp end do
      deallocate (before, after)
      !$omp end parallel
      call move_alloc(turned, block)
   end subroutine apply_and_turn

   subroutine transform_ci_vector(m_alpha, m_beta, ci, transformed, error)
      !! Re-expand a CI vector in the target basis: `C' = M_alpha^T C M_beta`
      !!
      !! The amplitudes change and the wave function does not, so the energy of
      !! the result against the target-basis Hamiltonian must equal the energy
      !! it had in the basis it was solved in. That is the check a caller should
      !! make: it tests the whole chain rather than this arithmetic alone.
      real(dp), intent(in) :: m_alpha(:, :)   !! From `string_rotation_matrix`, alpha
      real(dp), intent(in) :: m_beta(:, :)    !! The same for beta
      real(dp), intent(in) :: ci(:, :)        !! (n_alpha_strings, n_beta_strings)
      real(dp), allocatable, intent(out) :: transformed(:, :)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: work(:, :)
      real(dp) :: before, after
      integer :: na, nb

      if (error%has_error()) return
      na = size(ci, 1)
      nb = size(ci, 2)
      if (size(m_alpha, 1) /= na .or. size(m_alpha, 2) /= na .or. &
          size(m_beta, 1) /= nb .or. size(m_beta, 2) /= nb) then
         call error%set(ERROR_VALIDATION, "the string transformations are "// &
                        to_char(size(m_alpha, 1))//" and "//to_char(size(m_beta, 1))// &
                        " but the coefficient array is "//to_char(na)//" by "// &
                        to_char(nb)//", so they were built for a different active space.")
         return
      end if

      allocate (work(na, nb), transformed(na, nb))
      call pic_gemm(m_alpha, ci, work, transa="T")
      call pic_gemm(work, m_beta, transformed)

      ! Orthogonal in, orthogonal out. A sign error survives this; a
      ! transformation built for the wrong space does not.
      before = sum(ci**2)
      after = sum(transformed**2)
      if (abs(after - before) > TOL_NORM*max(1.0_dp, before)) then
         call error%set(ERROR_VALIDATION, "the transformed CI vector has a different "// &
                        "norm from the one it came from, which an orthogonal "// &
                        "transformation cannot do.")
         return
      end if

      deallocate (work)
   end subroutine transform_ci_vector

end module mqc_ci_transform
