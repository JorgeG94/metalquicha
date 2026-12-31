!! The iterative eigensolver, against a dense diagonalisation
module test_mqc_davidson
   !! Every reference here is the dense solve of the same Hamiltonian, not
   !! PySCF. That separation is the point of having built `ci_hamiltonian`: the
   !! Hamiltonian itself is already validated against PySCF in
   !! `test_mqc_ci.f90`, so what is left to establish is that the iterative
   !! solver finds the eigenvalues that are actually there. Those are two
   !! different failures and they deserve two different tests -- a solver that
   !! converges neatly onto the wrong number would pass a comparison against
   !! PySCF only if the Hamiltonian were also wrong in the same way.
   !!
   !! **The model here is not the model in `test_mqc_ci.f90`, and the difference
   !! matters.** That one is built from reciprocals and comes out with its
   !! eigenvalues below every diagonal element and 3e-6 apart from each other.
   !! For testing a sigma build that is fine -- the contraction does not care
   !! whether the numbers are physical. For testing a *preconditioned* solver it
   !! is close to worthless: the preconditioner divides by `theta - H_DD`, which
   !! there is nearly the same number for every determinant, so Davidson
   !! degenerates into steepest descent and stalls at 1e-4 on a near-degenerate
   !! ground state. Measured, before this model replaced it.
   !!
   !! A real CI Hamiltonian is strongly diagonally dominant -- a determinant far
   !! from the reference is far from it in energy -- which is the property the
   !! method is built on. So the model below puts orbital energies on the
   !! diagonal of `h1e` and weak coupling off it, and the two-electron part is
   !! scaled to be a perturbation rather than the whole Hamiltonian. Testing a
   !! solver against a system its central approximation does not describe
   !! measures nothing.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp, int64
   use pic_lapack_interfaces, only: pic_syev
   use mqc_error, only: error_t
   use mqc_determinants, only: link_table_t, build_link_table
   use mqc_ci, only: absorb_one_electron, ci_hamiltonian, ci_diagonal, add_spin_penalty
   use mqc_rdm, only: spin_squared
   use mqc_davidson, only: davidson_lowest, davidson_lowest_singlet, &
                           davidson_lowest_of_spin, &
                           davidson_result_t, davidson_flat, &
                           sigma_operator_t, group_rows, starting_vectors, &
                           flat_starting_vectors
   use omp_lib, only: omp_get_max_threads, omp_set_num_threads
   implicit none
   private

   public :: collect_mqc_davidson_tests

   integer, parameter :: NORB = 6
   integer, parameter :: NCHOL = 3
   integer, parameter :: NDENSE = 40
      !! Dimension of the dense model the block-product cases run on. Small
      !! enough for a `matmul` per product, large enough that the subspace
      !! never reaches it and the solver has to iterate.
   integer, parameter :: MAX_BLOCK_CALLS = 256
      !! How many block widths the counting operator has room to record. A
      !! solve needing more than this has already failed the test it is in.

   type, extends(sigma_operator_t) :: dense_operator_t
      !! A dense symmetric matrix as an operator, keeping count of what it is
      !! asked for
      !!
      !! It inherits the default `apply_many`, so it is also the case that
      !! proves the default still works.
      real(dp), allocatable :: matrix(:, :)
      integer :: apply_calls = 0
         !! Single-vector products performed, whichever route reached them
      integer :: block_calls = 0
         !! `apply_many` calls, which only an override is in a position to count
      integer :: width(MAX_BLOCK_CALLS) = 0
         !! Columns handed to each `apply_many` call, in call order
   contains
      procedure :: apply => dense_apply
   end type dense_operator_t

   type, extends(sigma_operator_t) :: long_operator_t
      !! A diagonal plus a rank-one term, so a vector long enough to be summed
      !! in several pieces costs its length to apply and not its square.
      real(dp), allocatable :: diagonal(:), direction(:)
   contains
      procedure :: apply => long_apply
   end type long_operator_t

   type, extends(dense_operator_t) :: blocked_operator_t
      !! The same matrix, with the block product overridden rather than
      !! inherited
   contains
      procedure :: apply_many => blocked_apply_many
   end type blocked_operator_t

contains

   subroutine long_apply(this, vector, image, error)
      !! `(D + u u^T) v`, in a fixed order of operations
      class(long_operator_t), intent(inout) :: this
      real(dp), intent(in) :: vector(:)
      real(dp), intent(out) :: image(:)
      type(error_t), intent(inout) :: error

      real(dp) :: along
      integer :: i

      if (error%has_error()) return
      along = 0.0_dp
      do i = 1, size(vector)
         along = along + this%direction(i)*vector(i)
      end do
      do i = 1, size(vector)
         image(i) = this%diagonal(i)*vector(i) + along*this%direction(i)
      end do
   end subroutine long_apply

   subroutine dense_apply(this, vector, image, error)
      !! One matrix-vector product, and one more on the counter
      class(dense_operator_t), intent(inout) :: this
      real(dp), intent(in) :: vector(:)
      real(dp), intent(out) :: image(:)
      type(error_t), intent(inout) :: error

      if (error%has_error()) return
      this%apply_calls = this%apply_calls + 1
      image = matmul(this%matrix, vector)
   end subroutine dense_apply

   subroutine blocked_apply_many(this, vectors, images, error)
      !! The whole block in one call, recording how wide it was
      !!
      !! The arithmetic inside is deliberately the single-vector arithmetic,
      !! column by column. What this override exists to test is that the
      !! solver hands its new vectors over in one call; keeping the floating
      !! point identical on both sides is what lets the eigenpairs of the
      !! overriding and the inheriting operator be compared for equality
      !! rather than to a threshold.
      class(blocked_operator_t), intent(inout) :: this
      real(dp), intent(in) :: vectors(:, :)
      real(dp), intent(out) :: images(:, :)
      type(error_t), intent(inout) :: error

      integer :: i

      if (error%has_error()) return
      this%block_calls = this%block_calls + 1
      if (this%block_calls <= MAX_BLOCK_CALLS) then
         this%width(this%block_calls) = size(vectors, 2)
      end if
      do i = 1, size(vectors, 2)
         call dense_apply(this, vectors(:, i), images(:, i), error)
         if (error%has_error()) return
      end do
   end subroutine blocked_apply_many

   subroutine dense_model(matrix, diagonal)
      !! A diagonally dominant symmetric matrix, and the diagonal to
      !! precondition with
      real(dp), allocatable, intent(out) :: matrix(:, :), diagonal(:)

      integer :: i, j

      allocate (matrix(NDENSE, NDENSE), diagonal(NDENSE))
      do j = 1, NDENSE
         do i = 1, NDENSE
            if (i == j) then
               matrix(i, j) = real(i, dp)
            else
               matrix(i, j) = 0.15_dp/real(abs(i - j) + 1, dp)
            end if
         end do
      end do
      do i = 1, NDENSE
         diagonal(i) = matrix(i, i)
      end do
   end subroutine dense_model

   subroutine collect_mqc_davidson_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("ground_state_matches_dense", test_ground_state), &
                  new_unittest("spin_penalty_is_s_squared", test_spin_penalty), &
                  new_unittest("lowest_singlet", test_lowest_singlet), &
                  new_unittest("lowest_triplet", test_lowest_triplet), &
                  new_unittest("several_roots_match_dense", test_several_roots), &
                  new_unittest("eigenvectors_are_eigenvectors", test_vectors), &
                  new_unittest("subspace_collapse", test_collapse), &
                  new_unittest("wide_collapse", test_wide_collapse), &
                  new_unittest("tracked_roots_are_not_waited_for", test_tracked_roots), &
                  new_unittest("guess_is_used", test_guess), &
                  new_unittest("dependent_guess_is_replaced", test_dependent_guess), &
                  new_unittest("guess_scale_is_not_dependence", test_guess_scale), &
                  new_unittest("one_block_call_per_iteration", test_block_calls), &
                  new_unittest("block_matches_loop", test_block_matches_loop), &
                  new_unittest("thread_count_changes_nothing", test_thread_count), &
                  new_unittest("dominant_coefficient_does_not_stall", test_dominant_guess), &
                  new_unittest("nearly_even_guess_does_not_stall", test_noisy_parity), &
                  new_unittest("pieces_cover_more_rows_than_an_integer", test_long_pieces), &
                  new_unittest("flat_starts_are_the_shaped_ones", test_flat_starts), &
                  new_unittest("refusals", test_refusals) &
                  ]
   end subroutine collect_mqc_davidson_tests

   subroutine model(n_alpha, n_beta, folded, diagonal, alpha, beta, dense, err, ok)
      !! A model Hamiltonian, in both forms
      integer, intent(in) :: n_alpha, n_beta
      real(dp), allocatable, intent(out) :: folded(:, :), diagonal(:, :), dense(:, :)
      type(link_table_t), intent(out) :: alpha, beta
      type(error_t), intent(inout) :: err
      logical, intent(out) :: ok

      real(dp) :: h1e(NORB, NORB), eri(NORB, NORB, NORB, NORB), b(NORB, NORB, NCHOL)
      integer :: p, q, r, s, l

      ok = .false.
      do q = 1, NORB
         do p = 1, NORB
            if (p == q) then
               h1e(p, q) = -real(NORB - p + 1, dp)
            else
               h1e(p, q) = -0.1_dp/real(abs(p - q) + 1, dp)
            end if
         end do
      end do
      do l = 1, NCHOL
         do q = 1, NORB
            do p = 1, NORB
               b(p, q, l) = 0.45_dp/real((p - 1) + (q - 1) + (l - 1) + 3, dp)
            end do
         end do
      end do
      eri = 0.0_dp
      do s = 1, NORB
         do r = 1, NORB
            do q = 1, NORB
               do p = 1, NORB
                  do l = 1, NCHOL
                     eri(p, q, r, s) = eri(p, q, r, s) + b(p, q, l)*b(r, s, l)
                  end do
               end do
            end do
         end do
      end do

      call absorb_one_electron(h1e, eri, n_alpha + n_beta, folded, err)
      call build_link_table(NORB, n_alpha, alpha, err)
      call build_link_table(NORB, n_beta, beta, err)
      if (err%has_error()) return
      call ci_diagonal(h1e, eri, alpha, beta, diagonal, err)
      call ci_hamiltonian(folded, alpha, beta, dense, err)
      ok = .not. err%has_error()
   end subroutine model

   subroutine dense_spectrum(dense, values)
      real(dp), intent(in) :: dense(:, :)
      real(dp), allocatable, intent(out) :: values(:)

      real(dp), allocatable :: work(:, :)
      integer :: info

      allocate (work(size(dense, 1), size(dense, 2)), values(size(dense, 1)))
      work = dense
      call pic_syev(work, values, jobz="N", uplo="U", info=info)
      deallocate (work)
   end subroutine dense_spectrum

   subroutine high_spin_model(folded, diagonal, alpha, beta, dense, err, unpaired)
      !! Four electrons in five orbitals, a quintet lowest, and every symmetry apart
      !!
      !! The integrals are `(pp|qq)` and `(pq|pq)` alone, so the number of
      !! electrons in each orbital is conserved modulo two and the space falls
      !! into one block per pattern of singly occupied orbitals. The exchange
      !! is strong enough to put the high-spin states at the bottom.
      real(dp), allocatable, intent(out) :: folded(:, :), diagonal(:, :), dense(:, :)
      type(link_table_t), intent(out) :: alpha, beta
      type(error_t), intent(inout) :: err
      integer, intent(in), optional :: unpaired
         !! Alpha electrons in excess of the beta ones; none when absent

      integer, parameter :: N = 5
      real(dp) :: h1e(N, N), eri(N, N, N, N), exchange
      integer :: p, q, excess

      excess = 0
      if (present(unpaired)) excess = unpaired
      h1e = 0.0_dp
      eri = 0.0_dp
      do p = 1, N
         h1e(p, p) = 0.11_dp*real(p, dp)
         do q = 1, N
            if (p == q) then
               eri(p, p, p, p) = 0.90_dp + 0.01_dp*real(p, dp)
               cycle
            end if
            exchange = 0.12_dp + 0.005_dp*real(p*q, dp)
            eri(p, p, q, q) = 0.60_dp + 0.01_dp*real(p + q, dp)
            eri(p, q, p, q) = exchange
            eri(p, q, q, p) = exchange
         end do
      end do
      call absorb_one_electron(h1e, eri, 4, folded, err)
      call build_link_table(N, 2 + excess/2, alpha, err)
      call build_link_table(N, 2 - excess/2, beta, err)
      call ci_diagonal(h1e, eri, alpha, beta, diagonal, err)
      call ci_hamiltonian(folded, alpha, beta, dense, err)
   end subroutine high_spin_model

   subroutine test_spin_penalty(error)
      !! The penalty is `weight*S^2` as an operator, and its diagonal is that matrix's
      !!
      !! `S^2` against `spin_squared`, which builds `S_+ Psi` explicitly and
      !! shares nothing with it, and its eigenvalues against `S(S+1)`.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: WEIGHT = 0.7_dp
      type(error_t) :: err
      type(link_table_t) :: alpha, beta
      real(dp), allocatable :: folded(:, :), diagonal(:, :), plain(:, :), shifted(:, :)
      real(dp), allocatable :: spin(:, :), values(:), vector(:), before(:, :)
      integer :: i, n

      call high_spin_model(folded, diagonal, alpha, beta, plain, err)
      before = diagonal
      call add_spin_penalty(alpha, beta, WEIGHT, folded, diagonal, err)
      call ci_hamiltonian(folded, alpha, beta, shifted, err)
      call check(error,.not. err%has_error(), "the model should build: "//err%get_message())
      if (allocated(error)) return
      spin = (shifted - plain)/WEIGHT
      n = size(spin, 1)

      call check(error, maxval(abs([(shifted(i, i), i=1, n)] - reshape(diagonal, [n]))), &
                 0.0_dp, thr=1.0e-12_dp, more="the penalised diagonal is not the matrix's")
      if (allocated(error)) return
      call check(error, maxval(abs(matmul(spin, plain) - matmul(plain, spin))), 0.0_dp, &
                 thr=1.0e-12_dp, more="S^2 should commute with the Hamiltonian")
      if (allocated(error)) return

      vector = [(sin(real(i, dp)), i=1, n)]
      vector = vector/norm2(vector)
      call check(error, dot_product(vector, matmul(spin, vector)), &
                 spin_squared(5, 2, 2, reshape(vector, [alpha%n_strings, beta%n_strings]), err), &
                 thr=1.0e-12_dp, more="<S^2> of an arbitrary vector")
      if (allocated(error)) return

      call dense_spectrum(spin, values)
      call check(error, all(abs(values) < 1.0e-10_dp .or. abs(values - 2.0_dp) < 1.0e-10_dp &
                            .or. abs(values - 6.0_dp) < 1.0e-10_dp), &
                 "four electrons are a singlet, a triplet or a quintet")
      call alpha%destroy()
      call beta%destroy()
   end subroutine test_spin_penalty

   subroutine test_lowest_singlet(error)
      !! The lowest singlet, past a quintet below it and out of the start's symmetry
      !!
      !! The dense answer is the lowest eigenvalue once a penalty far larger
      !! than the spectrum has lifted everything else. The plain solver is run
      !! beside it to show that the model has the trap in it.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: FAR = 100.0_dp
      type(error_t) :: err
      type(davidson_result_t) :: result, plain
      type(link_table_t) :: alpha, beta
      real(dp), allocatable :: folded(:, :), diagonal(:, :), dense(:, :), values(:)
      real(dp), allocatable :: lifted(:, :), lifted_diagonal(:, :)

      call high_spin_model(folded, diagonal, alpha, beta, dense, err)
      lifted = folded
      lifted_diagonal = diagonal
      call add_spin_penalty(alpha, beta, FAR, lifted, lifted_diagonal, err)
      call ci_hamiltonian(lifted, alpha, beta, dense, err)
      call check(error,.not. err%has_error(), "the model should build: "//err%get_message())
      if (allocated(error)) return
      call dense_spectrum(dense, values)

      call davidson_lowest(folded, diagonal, alpha, beta, 1, plain, err)
      call davidson_lowest_singlet(folded, diagonal, alpha, beta, result, err)
      call check(error,.not. err%has_error(), "the solver should run: "//err%get_message())
      if (allocated(error)) return
      call check(error, plain%values(1) < values(1) - 1.0e-3_dp, &
                 "the model should have a state of higher spin below its lowest singlet")
      if (allocated(error)) return
      call check(error, result%converged, "it should converge")
      if (allocated(error)) return
      call check(error, result%values(1), values(1), thr=1.0e-10_dp, &
                 more="the lowest singlet against the dense spectrum")
      if (allocated(error)) return
      call check(error, spin_squared(5, 2, 2, result%vectors(:, :, 1), err), 0.0_dp, &
                 thr=1.0e-10_dp, more="and it should be a singlet")
      call alpha%destroy()
      call beta%destroy()
   end subroutine test_lowest_singlet

   subroutine test_lowest_triplet(error)
      !! The same for a spin above zero, in its component of most alpha electrons
      !!
      !! Three alpha and one beta electron hold the triplets and the quintet,
      !! which lies below them. The penalty lifts the state wanted as well as
      !! those that are not, so the value has to come back without it.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: FAR = 100.0_dp
      real(dp), parameter :: TRIPLET = 2.0_dp   !! `S(S+1)`
      type(error_t) :: err
      type(davidson_result_t) :: result
      type(link_table_t) :: alpha, beta
      real(dp), allocatable :: folded(:, :), diagonal(:, :), dense(:, :), values(:)
      real(dp), allocatable :: lifted(:, :), lifted_diagonal(:, :), plain(:)

      call high_spin_model(folded, diagonal, alpha, beta, dense, err, unpaired=2)
      call dense_spectrum(dense, plain)
      lifted = folded
      lifted_diagonal = diagonal
      call add_spin_penalty(alpha, beta, FAR, lifted, lifted_diagonal, err)
      call ci_hamiltonian(lifted, alpha, beta, dense, err)
      call check(error,.not. err%has_error(), "the model should build: "//err%get_message())
      if (allocated(error)) return
      call dense_spectrum(dense, values)
      values = values - FAR*TRIPLET
      call check(error, plain(1) < values(1) - 1.0e-3_dp, &
                 "the model should have its quintet below its lowest triplet")
      if (allocated(error)) return

      call davidson_lowest_of_spin(folded, diagonal, alpha, beta, result, err)
      call check(error,.not. err%has_error(), "the solver should run: "//err%get_message())
      if (allocated(error)) return
      call check(error, result%converged, "it should converge")
      if (allocated(error)) return
      call check(error, result%values(1), values(1), thr=1.0e-10_dp, &
                 more="the lowest triplet against the dense spectrum")
      if (allocated(error)) return
      call check(error, spin_squared(5, 3, 1, result%vectors(:, :, 1), err), TRIPLET, &
                 thr=1.0e-10_dp, more="and it should be a triplet")
      if (allocated(error)) return

      ! The component with more beta electrons is not looked in.
      call davidson_lowest_of_spin(folded, diagonal, beta, alpha, result, err)
      call check(error, err%has_error(), "more beta than alpha electrons should be refused")
      call alpha%destroy()
      call beta%destroy()
   end subroutine test_lowest_triplet

   subroutine test_ground_state(error)
      !! The lowest eigenvalue, to the residual tolerance asked for
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      type(davidson_result_t) :: result
      type(link_table_t) :: alpha, beta
      real(dp), allocatable :: folded(:, :), diagonal(:, :), dense(:, :), values(:)
      logical :: ok

      call model(3, 3, folded, diagonal, alpha, beta, dense, err, ok)
      call check(error, ok, "the model should build")
      if (allocated(error)) return
      call dense_spectrum(dense, values)

      call davidson_lowest(folded, diagonal, alpha, beta, 1, result, err)
      call check(error,.not. err%has_error(), "the solver should run")
      if (allocated(error)) return
      call check(error, result%converged, "it should converge")
      if (allocated(error)) return
      call check(error, result%values(1), values(1), &
                 "the lowest eigenvalue should be the lowest eigenvalue", &
                 thr=1.0e-11_dp)
      if (allocated(error)) return

      ! It should take far fewer matrix-vector products than the space has
      ! dimensions, or there was no point building it. 400 determinants here.
      call check(error, result%sigma_products < 100, &
                 "the whole point is convergence in far fewer sigma products "// &
                 "than the determinant space has dimensions")
      if (allocated(error)) return
      call alpha%destroy()
      call beta%destroy()
   end subroutine test_ground_state

   subroutine test_several_roots(error)
      !! Four roots at once, all matching the dense spectrum
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      type(davidson_result_t) :: result
      type(link_table_t) :: alpha, beta
      real(dp), allocatable :: folded(:, :), diagonal(:, :), dense(:, :), values(:)
      logical :: ok
      integer :: i

      call model(3, 3, folded, diagonal, alpha, beta, dense, err, ok)
      call check(error, ok, "the model should build")
      if (allocated(error)) return
      call dense_spectrum(dense, values)

      call davidson_lowest(folded, diagonal, alpha, beta, 4, result, err)
      call check(error,.not. err%has_error(), "the solver should run")
      if (allocated(error)) return
      call check(error, result%converged, "four roots should converge")
      if (allocated(error)) return

      ! Ascending, and each one the right eigenvalue. Excited roots are the
      ! harder case: the ground state can be found by almost any descent, while
      ! a wrong subspace orthogonalisation shows up first in root four.
      do i = 1, 4
         call check(error, result%values(i), values(i), &
                    "root "//char(48 + i)//" against the dense spectrum", &
                    thr=1.0e-11_dp)
         if (allocated(error)) return
         if (i > 1) then
            call check(error, result%values(i) >= result%values(i - 1), &
                       "roots should come back ascending")
            if (allocated(error)) return
         end if
      end do
      call alpha%destroy()
      call beta%destroy()
   end subroutine test_several_roots

   subroutine test_vectors(error)
      !! The vectors are normalised, orthogonal, and satisfy H c = E c
      !!
      !! The eigenvalue can be right while the vector is not -- a Rayleigh
      !! quotient is stationary, so a vector with a small error gives an energy
      !! with a much smaller one. Every density matrix downstream is built from
      !! the vector, not the energy, so the vector is what has to be checked.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      type(davidson_result_t) :: result
      type(link_table_t) :: alpha, beta
      real(dp), allocatable :: folded(:, :), diagonal(:, :), dense(:, :)
      real(dp), allocatable :: flat(:), image(:)
      logical :: ok
      integer :: na, nb, ndet, i, j

      call model(3, 3, folded, diagonal, alpha, beta, dense, err, ok)
      call check(error, ok, "the model should build")
      if (allocated(error)) return
      na = alpha%n_strings
      nb = beta%n_strings
      ndet = na*nb

      call davidson_lowest(folded, diagonal, alpha, beta, 3, result, err)
      call check(error, result%converged .and. .not. err%has_error(), &
                 "three roots should converge")
      if (allocated(error)) return

      do i = 1, 3
         flat = reshape(result%vectors(:, :, i), [ndet])
         call check(error, abs(dot_product(flat, flat) - 1.0_dp) < 1.0e-10_dp, &
                    "each eigenvector should be normalised")
         if (allocated(error)) return

         image = matmul(dense, flat)
         call check(error, maxval(abs(image - result%values(i)*flat)) < 1.0e-9_dp, &
                    "H c should equal E c, element by element")
         if (allocated(error)) return

         do j = 1, i - 1
            call check(error, abs(dot_product(reshape(result%vectors(:, :, j), [ndet]), &
                                              flat)) < 1.0e-9_dp, &
                       "eigenvectors of different roots should be orthogonal")
            if (allocated(error)) return
         end do
      end do
      call alpha%destroy()
      call beta%destroy()
   end subroutine test_vectors

   subroutine test_collapse(error)
      !! A subspace too small to grow into still converges
      !!
      !! Capped at the smallest subspace that can hold the roots plus a little,
      !! so the solver has to collapse onto its Ritz vectors and restart
      !! repeatedly. The answer must not depend on that: collapsing is a
      !! memory strategy, not an approximation. It is also the path least
      !! likely to be taken by a small test and most likely to be wrong,
      !! because the sigma vectors have to be carried through the collapse
      !! rather than recomputed.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      type(davidson_result_t) :: roomy, cramped
      type(link_table_t) :: alpha, beta
      real(dp), allocatable :: folded(:, :), diagonal(:, :), dense(:, :)
      logical :: ok
      integer :: i

      call model(3, 3, folded, diagonal, alpha, beta, dense, err, ok)
      call check(error, ok, "the model should build")
      if (allocated(error)) return

      call davidson_lowest(folded, diagonal, alpha, beta, 2, roomy, err)
      call davidson_lowest(folded, diagonal, alpha, beta, 2, cramped, err, &
                           max_subspace=5)
      call check(error,.not. err%has_error(), "both should run")
      if (allocated(error)) return
      call check(error, cramped%converged, "the cramped solve should still converge")
      if (allocated(error)) return

      do i = 1, 2
         call check(error, cramped%values(i), roomy%values(i), &
                    "collapsing the subspace must not change the answer", &
                    thr=1.0e-10_dp)
         if (allocated(error)) return
      end do

      ! It should have cost more, or the cap did nothing and the test is empty.
      call check(error, cramped%sigma_products > roomy%sigma_products, &
                 "a cramped subspace should need more matrix-vector products, "// &
                 "otherwise the collapse path was never taken")
      call alpha%destroy()
      call beta%destroy()
   end subroutine test_collapse

   subroutine test_wide_collapse(error)
      !! Keeping more Ritz vectors than roots at a collapse
      !!
      !! `collapse_to` overwrites the basis with combinations of itself, the
      !! one place in the solver that has to go through a temporary. Run with
      !! a subspace cap small enough that it collapses many times, the roots
      !! must still be the dense spectrum's; and the product count must differ
      !! from a narrow collapse, or the wide path was never taken.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      type(dense_operator_t) :: narrow_op, wide_op
      real(dp), allocatable :: diagonal(:), exact(:)
      real(dp), allocatable :: narrow_values(:), narrow_vectors(:, :), narrow_residuals(:)
      real(dp), allocatable :: wide_values(:), wide_vectors(:, :), wide_residuals(:)
      integer :: narrow_iterations, narrow_products, wide_iterations, wide_products
      logical :: narrow_converged, wide_converged
      integer :: i

      call dense_model(narrow_op%matrix, diagonal)
      call dense_model(wide_op%matrix, diagonal)
      call dense_spectrum(wide_op%matrix, exact)

      call davidson_flat(narrow_op, diagonal, 3, narrow_values, narrow_vectors, &
                         narrow_residuals, narrow_iterations, narrow_products, &
                         narrow_converged, err, tolerance=1.0e-9_dp, max_subspace=8)
      call davidson_flat(wide_op, diagonal, 3, wide_values, wide_vectors, &
                         wide_residuals, wide_iterations, wide_products, &
                         wide_converged, err, tolerance=1.0e-9_dp, max_subspace=8, &
                         collapse_to=5)
      call check(error,.not. err%has_error(), "both solves should run")
      if (allocated(error)) return
      call check(error, narrow_converged .and. wide_converged, "and both converge")
      if (allocated(error)) return

      do i = 1, 3
         call check(error, wide_values(i), exact(i), &
                    "a wide collapse must still find the dense spectrum", thr=1.0e-10_dp)
         if (allocated(error)) return
      end do
      call check(error, maxval(wide_residuals) < 1.0e-9_dp, &
                 "with residuals under the tolerance")
      if (allocated(error)) return
      call check(error, wide_products /= narrow_products, &
                 "keeping five Ritz vectors rather than three should change the "// &
                 "path, otherwise collapse_to was never read")
   end subroutine test_wide_collapse

   subroutine test_tracked_roots(error)
      !! Roots past `n_converge` are carried, not converged
      !!
      !! Five roots tracked and three required: the three must be the dense
      !! spectrum's to the tolerance, and the solve must not cost more than
      !! one that waits for all five.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      type(dense_operator_t) :: all_op, some_op
      real(dp), allocatable :: diagonal(:), exact(:)
      real(dp), allocatable :: all_values(:), all_vectors(:, :), all_residuals(:)
      real(dp), allocatable :: some_values(:), some_vectors(:, :), some_residuals(:)
      integer :: all_iterations, all_products, some_iterations, some_products
      logical :: all_converged, some_converged
      integer :: i

      call dense_model(all_op%matrix, diagonal)
      call dense_model(some_op%matrix, diagonal)
      call dense_spectrum(some_op%matrix, exact)

      call davidson_flat(all_op, diagonal, 5, all_values, all_vectors, all_residuals, &
                         all_iterations, all_products, all_converged, err, &
                         tolerance=1.0e-9_dp)
      call davidson_flat(some_op, diagonal, 5, some_values, some_vectors, some_residuals, &
                         some_iterations, some_products, some_converged, err, &
                         tolerance=1.0e-9_dp, n_converge=3)
      call check(error,.not. err%has_error(), "both solves should run")
      if (allocated(error)) return
      call check(error, all_converged .and. some_converged, "and both converge")
      if (allocated(error)) return
      call check(error, size(some_values), 5, "every tracked root comes back")
      if (allocated(error)) return

      do i = 1, 3
         call check(error, some_values(i), exact(i), &
                    "the required roots are the dense spectrum's", thr=1.0e-10_dp)
         if (allocated(error)) return
         call check(error, some_residuals(i) < 1.0e-9_dp, &
                    "and converged to the tolerance")
         if (allocated(error)) return
      end do
      call check(error, some_products <= all_products, &
                 "not waiting for two roots should not cost more than waiting")
   end subroutine test_tracked_roots

   subroutine test_guess(error)
      !! A supplied starting vector reaches the same answer
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      type(davidson_result_t) :: plain, guided
      type(link_table_t) :: alpha, beta
      real(dp), allocatable :: folded(:, :), diagonal(:, :), dense(:, :)
      real(dp), allocatable :: guess(:, :, :)
      logical :: ok

      call model(3, 3, folded, diagonal, alpha, beta, dense, err, ok)
      call check(error, ok, "the model should build")
      if (allocated(error)) return

      call davidson_lowest(folded, diagonal, alpha, beta, 1, plain, err)
      call check(error, plain%converged, "the default start should converge")
      if (allocated(error)) return

      ! Start from the converged answer. It should be recognised as converged
      ! almost at once, which is what a macro-iteration of CASSCF depends on --
      ! the CI is re-solved every time the orbitals move, from an answer that is
      ! nearly right.
      allocate (guess(alpha%n_strings, beta%n_strings, 1))
      guess(:, :, 1) = plain%vectors(:, :, 1)
      call davidson_lowest(folded, diagonal, alpha, beta, 1, guided, err, guess=guess)
      call check(error,.not. err%has_error(), "the guided solve should run")
      if (allocated(error)) return
      call check(error, guided%converged, "and converge")
      if (allocated(error)) return
      call check(error, guided%values(1), plain%values(1), &
                 "to the same eigenvalue", thr=1.0e-11_dp)
      if (allocated(error)) return
      call check(error, guided%sigma_products < plain%sigma_products, &
                 "starting from the answer should cost less than starting from a "// &
                 "unit vector")
      call alpha%destroy()
      call beta%destroy()
   end subroutine test_guess

   subroutine test_dependent_guess(error)
      !! A guess whose second vector repeats the first still solves
      !!
      !! Orthogonalising the repeat against the original leaves nothing, and a
      !! subspace started on a near-null column produces Ritz vectors that mean
      !! nothing -- so the column has to be replaced rather than kept. A CASSCF
      !! macro-iteration hands the CI the previous cycle's vectors, and two of
      !! those can collapse onto each other when roots cross.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      type(dense_operator_t) :: plain, guided
      real(dp), allocatable :: diagonal(:), guess_diagonal(:), guess(:, :)
      real(dp), allocatable :: plain_values(:), plain_vectors(:, :), plain_residuals(:)
      real(dp), allocatable :: values(:), vectors(:, :), residuals(:)
      integer :: iterations, products, i
      logical :: converged

      call dense_model(plain%matrix, diagonal)
      call dense_model(guided%matrix, guess_diagonal)

      call davidson_flat(plain, diagonal, 2, plain_values, plain_vectors, &
                         plain_residuals, iterations, products, converged, err)
      call check(error, converged .and. .not. err%has_error(), &
                 "the unguided solve should converge")
      if (allocated(error)) return

      ! Both columns the same vector, and not one of the unit vectors the
      ! fallback picks, so the replacement has to survive orthogonalisation.
      allocate (guess(NDENSE, 2))
      guess(:, 1) = 1.0_dp/sqrt(real(NDENSE, dp))
      guess(:, 2) = guess(:, 1)
      call davidson_flat(guided, guess_diagonal, 2, values, vectors, residuals, &
                         iterations, products, converged, err, guess=guess)
      call check(error,.not. err%has_error(), "the guided solve should run")
      if (allocated(error)) return
      call check(error, converged, "and converge despite the repeated column")
      if (allocated(error)) return
      do i = 1, 2
         call check(error, values(i), plain_values(i), &
                    "to the eigenvalues the unguided solve found", thr=1.0e-10_dp)
         if (allocated(error)) return
      end do
   end subroutine test_dependent_guess

   subroutine test_guess_scale(error)
      !! The same guess at two magnitudes gives the same solve
      !!
      !! Whether a starting vector is worth keeping is a question about its
      !! direction, so the linear-dependence test asks what *fraction* of a
      !! column survives projection rather than how long what survives is.
      !! Scaling the whole guess must therefore change nothing. Tested with a
      !! factor small enough that an absolute test would throw the guess away
      !! -- `2**-40` is nine orders below `LINEAR_DEPENDENCE` -- and a power
      !! of two, so that every operation on the scaled guess is the unscaled
      !! one with the exponent moved and the comparison below can be equality
      !! rather than a threshold.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      type(dense_operator_t) :: plain, scaled
      real(dp), allocatable :: plain_diagonal(:), scaled_diagonal(:), guess(:, :)
      real(dp), allocatable :: plain_values(:), plain_vectors(:, :), plain_residuals(:)
      real(dp), allocatable :: values(:), vectors(:, :), residuals(:)
      integer :: plain_iterations, plain_products, iterations, products, i
      logical :: plain_converged, converged
      real(dp), parameter :: SMALL_SCALE = 2.0_dp**(-40)

      call dense_model(plain%matrix, plain_diagonal)
      call dense_model(scaled%matrix, scaled_diagonal)

      ! Two independent columns, neither of them a unit vector the fallback
      ! could reach for, and not orthogonal to each other either -- so the
      ! second one has to survive the projection on its own merits.
      allocate (guess(NDENSE, 2))
      guess = 0.0_dp
      guess(:, 1) = 1.0_dp/sqrt(real(NDENSE, dp))
      guess(1, 2) = 1.0_dp

      call davidson_flat(plain, plain_diagonal, 2, plain_values, plain_vectors, &
                         plain_residuals, plain_iterations, plain_products, &
                         plain_converged, err, guess=guess)
      call davidson_flat(scaled, scaled_diagonal, 2, values, vectors, residuals, &
                         iterations, products, converged, err, &
                         guess=SMALL_SCALE*guess)
      call check(error,.not. err%has_error(), "both solves should run")
      if (allocated(error)) return
      call check(error, plain_converged .and. converged, "and both converge")
      if (allocated(error)) return

      call check(error, iterations, plain_iterations, &
                 "a scaled guess should take the same number of iterations")
      if (allocated(error)) return
      call check(error, products, plain_products, &
                 "and the same number of sigma products")
      if (allocated(error)) return
      do i = 1, 2
         call check(error, values(i) == plain_values(i), &
                    "root "//char(48 + i)//" should be bit-identical")
         if (allocated(error)) return
      end do
      call check(error, all(vectors == plain_vectors), &
                 "and so should the eigenvectors")
   end subroutine test_guess_scale

   subroutine test_block_calls(error)
      !! One block product per iteration, and nothing applied outside a block
      !!
      !! This is the property a batched operator is built on: if the solver
      !! reached `apply` directly anywhere, the vectors it applied there would
      !! not be in any block, and an operator whose saving comes from sharing
      !! work across a block would silently lose it.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      type(blocked_operator_t) :: operator
      real(dp), allocatable :: diagonal(:), values(:), vectors(:, :), residuals(:)
      integer :: iterations, products, i
      logical :: converged

      call dense_model(operator%matrix, diagonal)
      call davidson_flat(operator, diagonal, 3, values, vectors, residuals, &
                         iterations, products, converged, err)
      call check(error,.not. err%has_error(), "the solver should run")
      if (allocated(error)) return
      call check(error, converged, "three roots should converge")
      if (allocated(error)) return

      ! One call before the loop for the starting vectors, then one per
      ! iteration that expands the subspace. The last iteration finds every
      ! root converged and leaves without expanding, so the two counts meet.
      call check(error, operator%block_calls, iterations, &
                 "the operator should be asked once per Davidson iteration")
      if (allocated(error)) return
      call check(error, operator%width(1), 3, &
                 "the first block is the starting vectors, one per root")
      if (allocated(error)) return
      call check(error, maxval(operator%width(1:operator%block_calls)), 3, &
                 "and an expansion block is as wide as the roots still running")
      if (allocated(error)) return
      do i = 1, operator%block_calls
         call check(error, operator%width(i) >= 1, "no block should be empty")
         if (allocated(error)) return
      end do
      call check(error, sum(operator%width(1:operator%block_calls)), products, &
                 "every sigma product should have arrived inside a block")
      if (allocated(error)) return
      call check(error, operator%apply_calls, products, &
                 "and the blocks should hold exactly those vectors")
   end subroutine test_block_calls

   subroutine test_thread_count(error)
      !! The solver gives the same bits on one thread and on three
      !!
      !! Its sums over determinants are threaded, and a threaded sum that lets
      !! the threads decide the order of addition gives a different last digit
      !! from one run to the next. They are cut into pieces that do not depend
      !! on the thread count and added in order, which this holds them to: a
      !! vector of 20,000 is several pieces, and the thread counts are set
      !! here because the comparison is to the bit.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      integer, parameter :: LONG = 20000
      type(long_operator_t) :: op
      real(dp), allocatable :: one_values(:), one_vectors(:, :), one_residuals(:)
      real(dp), allocatable :: three_values(:), three_vectors(:, :), three_residuals(:)
      integer :: one_iterations, one_products, three_iterations, three_products
      logical :: one_converged, three_converged
      integer :: i, threads_before

      allocate (op%diagonal(LONG), op%direction(LONG))
      do i = 1, LONG
         op%diagonal(i) = real(i, dp)/100.0_dp + 0.3_dp*sin(real(i, dp))
         op%direction(i) = 1.0_dp/real(10 + mod(7*i, 23), dp)
      end do

      threads_before = omp_get_max_threads()
      call omp_set_num_threads(1)
      call davidson_flat(op, op%diagonal, 2, one_values, one_vectors, one_residuals, &
                         one_iterations, one_products, one_converged, err)
      call omp_set_num_threads(3)
      call davidson_flat(op, op%diagonal, 2, three_values, three_vectors, three_residuals, &
                         three_iterations, three_products, three_converged, err)
      call omp_set_num_threads(threads_before)

      call check(error,.not. err%has_error(), "both solves should run")
      if (allocated(error)) return
      call check(error, one_converged .and. three_converged, "and both converge")
      if (allocated(error)) return
      call check(error, one_products > 4, "in more than a step or two")
      if (allocated(error)) return
      call check(error, one_products, three_products, &
                 "the thread count changed the number of sigma products")
      if (allocated(error)) return
      call check(error, all(one_values == three_values), &
                 "the thread count changed an eigenvalue")
      if (allocated(error)) return
      call check(error, all(one_vectors == three_vectors), &
                 "the thread count changed an eigenvector")
   end subroutine test_thread_count

   subroutine test_long_pieces(error)
      !! The pieces a sum over determinants is cut into, for a vector too long
      !! for a default integer: they follow one another and end at the last row
      type(error_type), allocatable, intent(out) :: error

      integer(int64), parameter :: ROWS(3) = [2147483648_int64, 2927242164_int64, &
                                              1099511627776_int64]
      integer, parameter :: PIECES = 256
      integer(int64) :: low, high, before
      integer :: k, group

      do k = 1, size(ROWS)
         before = 0_int64
         do group = 1, PIECES
            call group_rows(ROWS(k), PIECES, group, low, high)
            call check(error, low == before + 1_int64 .and. &
                       abs(high - low + 1_int64 - ROWS(k)/PIECES) <= 1_int64, &
                       "a piece does not follow the one before it")
            if (allocated(error)) return
            before = high
         end do
         call check(error, before == ROWS(k), "the pieces do not end at the last row")
         if (allocated(error)) return
      end do
   end subroutine test_long_pieces

   subroutine test_flat_starts(error)
      !! Starting vectors of a list of determinants and of a rectangle of them
      type(error_type), allocatable, intent(out) :: error

      real(dp) :: diagonal(6, 5), flat(30, 3)
      real(dp), allocatable :: shaped(:, :, :)
      integer :: k

      diagonal = reshape([(sin(real(7*k, dp)), k=1, 30)], [6, 5])
      call starting_vectors(diagonal, 3, .false., shaped)
      call flat_starting_vectors(30_int64, diagonal, 3, flat)
      call check(error, maxval(abs(flat - reshape(shaped, [30, 3]))), 0.0_dp, thr=0.0_dp)
      if (allocated(error)) return
      ! Each has its own determinant, the lowest first.
      call check(error, maxloc(abs(flat(:, 1)), 1), minloc(reshape(diagonal, [30]), 1), &
                 "the first start is not on the lowest determinant")
      if (allocated(error)) return
      call check(error, maxloc(abs(flat(:, 1)), 1) /= maxloc(abs(flat(:, 2)), 1) .and. &
                 maxloc(abs(flat(:, 2)), 1) /= maxloc(abs(flat(:, 3)), 1), &
                 "two starts are on one determinant")
   end subroutine test_flat_starts

   subroutine test_noisy_parity(error)
      !! A guess that is even under exchanging the two spins' strings but for
      !! rounding is solved as an even one, from its first vector
      !!
      !! A solve asked to keep its vectors even (`symmetrize_singlet`) projects
      !! every correction. The starting vector has to be projected with them:
      !! what it carries of the other parity is otherwise never corrected, and
      !! the residual keeps the Hamiltonian applied to it -- a floor a few
      !! times the eigenvalue times the noise, at or above a tolerance of
      !! 1e-11. A solve that only took its guess for even, without projecting
      !! it, left 13 of 48 reseeded solves on small spaces unconverged.
      !!
      !! The guess is the converged ground state plus an odd part of 2e-13,
      !! 5e-13 and 4e-10 a coefficient, which is what an earlier solve that
      !! was not held to a parity leaves behind. Each is asked for 1e-11 and
      !! has to get there in a few products, on a vector that is even.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      type(davidson_result_t) :: plain, noisy
      type(link_table_t) :: alpha, beta
      real(dp), allocatable :: folded(:, :), diagonal(:, :), dense(:, :)
      real(dp), allocatable :: guess(:, :, :), odd(:, :)
      real(dp) :: sizes(3)
      integer :: ia, ib, trial
      logical :: ok

      call model(3, 3, folded, diagonal, alpha, beta, dense, err, ok)
      call check(error, ok, "the model should build")
      if (allocated(error)) return
      call davidson_lowest(folded, diagonal, alpha, beta, 1, plain, err, tolerance=1.0e-11_dp, &
                           symmetrize_singlet=.true.)
      call check(error, plain%converged, "the default start should converge")
      if (allocated(error)) return

      allocate (guess(alpha%n_strings, beta%n_strings, 1))
      allocate (odd(alpha%n_strings, beta%n_strings))
      do ib = 1, beta%n_strings
         do ia = 1, alpha%n_strings
            odd(ia, ib) = sin(real(3*ia + 7*ib, dp)) - sin(real(3*ib + 7*ia, dp))
         end do
      end do

      sizes = [2.0e-13_dp, 5.0e-13_dp, 4.0e-10_dp]
      do trial = 1, 3
         guess(:, :, 1) = plain%vectors(:, :, 1) + sizes(trial)*odd
         call davidson_lowest(folded, diagonal, alpha, beta, 1, noisy, err, &
                              tolerance=1.0e-11_dp, guess=guess, symmetrize_singlet=.true.)
         call check(error,.not. err%has_error(), "the seeded solve should run")
         if (allocated(error)) return
         call check(error, noisy%converged, &
                    "a guess even but for rounding did not converge")
         if (allocated(error)) return
         call check(error, noisy%sigma_products <= 6, &
                    "a guess even but for rounding took more than a few products")
         if (allocated(error)) return
         call check(error, noisy%values(1), plain%values(1), &
                    "to the same eigenvalue", thr=1.0e-11_dp)
         if (allocated(error)) return
         call check(error, maxval(abs(noisy%vectors(:, :, 1) &
                                      - transpose(noisy%vectors(:, :, 1)))) < 1.0e-14_dp, &
                    "the vector it returns is not even")
         if (allocated(error)) return
      end do
      call alpha%destroy()
      call beta%destroy()
   end subroutine test_noisy_parity

   subroutine test_dominant_guess(error)
      !! A guess that is one large coefficient and many tiny ones is
      !! normalised to the last digit, and so converges
      !!
      !! What a CI vector looks like: the reference determinant near one, the
      !! rest near nothing. A plain sum of squares adds each tiny square to a
      !! running total that is already one, and a square under half the
      !! spacing of the numbers there -- 1.1e-16 -- is rounded away. Here every
      !! one of 200,000 is 4.9e-17, so a plain sum returns a length that is
      !! short by up to 1e-11. The subspace is then not orthonormal by that
      !! much, the Ritz value is off by that times the eigenvalue, and the
      !! residual keeps a component along the vector itself that no correction
      !! can remove, because a correction is made orthogonal to the vector.
      !!
      !! The operator has -1e5 on the first determinant, zero on the rest of
      !! the diagonal and a weak coupling between all of them, so the answer
      !! is very nearly that determinant and the floor a wrong length leaves is
      !! 1e-11 of 1e5, four orders above the tolerance. The coupling is there
      !! because on an exactly diagonal operator the Davidson correction is
      !! the vector itself and the solve has nothing to add. That floor was a
      !! full valence CASSCF spending 200 iterations on every CI after its
      !! first and stopping unconverged at 4e-10.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      integer, parameter :: LONG = 200000
      type(long_operator_t) :: op
      real(dp), allocatable :: guess(:, :), values(:), vectors(:, :), residuals(:)
      integer :: iterations, products
      logical :: converged

      allocate (op%diagonal(LONG), op%direction(LONG), guess(LONG, 1))
      op%diagonal = 0.0_dp
      op%diagonal(1) = -1.0e5_dp
      op%direction = 1.0e-3_dp
      guess = 7.0e-9_dp
      guess(1, 1) = 1.0_dp

      call davidson_flat(op, op%diagonal, 1, values, vectors, residuals, iterations, &
                         products, converged, err, max_iterations=30, guess=guess)
      call check(error,.not. err%has_error(), "the solve should run")
      if (allocated(error)) return
      call check(error, converged, "a guess with one dominant coefficient did not converge")
      if (allocated(error)) return
      call check(error, values(1), -1.0e5_dp, thr=1.0e-5_dp, &
                 more="the eigenvalue of the dominant determinant")
      if (allocated(error)) return
      call check(error, iterations <= 10, &
                 "a gap this wide should take a few steps, not stall")
   end subroutine test_dominant_guess

   subroutine test_block_matches_loop(error)
      !! Overriding the block product changes nothing about the answer
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      type(dense_operator_t) :: looped
      type(blocked_operator_t) :: blocked
      real(dp), allocatable :: loop_diagonal(:), block_diagonal(:)
      real(dp), allocatable :: loop_values(:), loop_vectors(:, :), loop_residuals(:)
      real(dp), allocatable :: block_values(:), block_vectors(:, :), block_residuals(:)
      integer :: loop_iterations, loop_products, block_iterations, block_products
      logical :: loop_converged, block_converged
      integer :: i

      call dense_model(looped%matrix, loop_diagonal)
      call dense_model(blocked%matrix, block_diagonal)

      call davidson_flat(looped, loop_diagonal, 3, loop_values, loop_vectors, &
                         loop_residuals, loop_iterations, loop_products, &
                         loop_converged, err)
      call davidson_flat(blocked, block_diagonal, 3, block_values, block_vectors, &
                         block_residuals, block_iterations, block_products, &
                         block_converged, err)
      call check(error,.not. err%has_error(), "both solves should run")
      if (allocated(error)) return
      call check(error, loop_converged .and. block_converged, "and both converge")
      if (allocated(error)) return

      ! `looped` inherits `apply_many`, so nothing it owns can ever increment
      ! `block_calls` and asserting it is zero asserts nothing. What the
      ! inherited route is on the hook for is one single-vector product per
      ! sigma product counted -- which is also what makes the comparison
      ! below one between two different routes rather than one route twice.
      call check(error, looped%apply_calls, loop_products, &
                 "the inherited default should apply one vector per sigma product")
      if (allocated(error)) return
      call check(error, blocked%block_calls > 0, "and the override is")
      if (allocated(error)) return
      call check(error, loop_iterations, block_iterations, &
                 "the two routes should take the same number of iterations")
      if (allocated(error)) return
      call check(error, loop_products, block_products, &
                 "and the same number of sigma products")
      if (allocated(error)) return

      ! Equality, not a threshold. The inherited loop and this override do the
      ! same arithmetic in the same order, so anything other than bit-identical
      ! output means the solver took a different path through one of them.
      do i = 1, 3
         call check(error, loop_values(i) == block_values(i), &
                    "root "//char(48 + i)//" should be bit-identical")
         if (allocated(error)) return
      end do
      call check(error, all(loop_vectors == block_vectors), &
                 "and so should the eigenvectors")
   end subroutine test_block_matches_loop

   subroutine test_refusals(error)
      !! Requests that do not describe an eigenproblem
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      type(davidson_result_t) :: result
      type(link_table_t) :: alpha, beta
      real(dp), allocatable :: folded(:, :), diagonal(:, :), dense(:, :)
      logical :: ok

      call model(3, 3, folded, diagonal, alpha, beta, dense, err, ok)
      call check(error, ok, "the model should build")
      if (allocated(error)) return

      call davidson_lowest(folded, diagonal, alpha, beta, 0, result, err)
      call check(error, err%has_error(), "zero roots should be refused")
      if (allocated(error)) return
      call err%clear()

      call davidson_lowest(folded, diagonal, alpha, beta, 10, result, err, &
                           max_subspace=4)
      call check(error, err%has_error(), &
                 "a subspace too small to hold the roots asked for should be refused")
      call err%clear()
      call alpha%destroy()
      call beta%destroy()
   end subroutine test_refusals

end module test_mqc_davidson

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_davidson, only: collect_mqc_davidson_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_davidson", collect_mqc_davidson_tests)]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if
end program tester
