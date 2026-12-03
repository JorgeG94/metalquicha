!! The SCF's linear algebra in a symmetry-adapted basis
module test_mqc_scf_symmetry
   !! `mqc_scf_symmetry` on a six-function model with one mirror.
   !!
   !! The operation P swaps functions 1 and 2, swaps 3 and 4, fixes 5 and
   !! flips the sign of 6, so the even irrep holds (1+2), (3+4) and 5 and the
   !! odd one (1-2), (3-4) and 6. Overlap and Fock matrices are made by
   !! averaging an arbitrary symmetric matrix over {1, P}: no molecule, no
   !! integral and no point group, which is all the module itself knows.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use pic_lapack_interfaces, only: pic_syev
   use mqc_error, only: error_t
   use mqc_scf_common, only: build_orthogonalizer
   use mqc_scf_symmetry, only: symmetry_orthogonalizer, diagonalize_blocked, symmetrize_blocked, &
                               check_irrep_occupations
   implicit none
   private
   public :: collect_mqc_scf_symmetry_tests

   integer, parameter :: N = 6
   integer, parameter :: MAP(N) = [2, 1, 4, 3, 5, 6]
   integer, parameter :: SGN(N) = [1, 1, 1, 1, 1, -1]
   integer, parameter :: DIMS(2) = [3, 3]

contains

   subroutine collect_mqc_scf_symmetry_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("orthogonalizer_is_blocked_and_orthonormal", test_orthogonalizer), &
                  new_unittest("blocked_spectrum_is_the_dense_one", test_spectrum), &
                  new_unittest("orbitals_have_one_irrep_each", test_labels), &
                  new_unittest("degenerate_irreps_do_not_mix", test_degenerate), &
                  new_unittest("occupations_per_irrep_order_the_orbitals", test_occupied), &
                  new_unittest("linear_dependence_is_dropped_per_irrep", test_lindep), &
                  new_unittest("symmetrize_removes_only_the_coupling", test_symmetrize), &
                  new_unittest("mismatched_basis_is_refused", test_refused) &
                  ]
   end subroutine collect_mqc_scf_symmetry_tests

   pure function so_basis() result(u)
      !! Columns: the three even combinations, then the three odd ones
      real(dp) :: u(N, N)
      real(dp), parameter :: H = sqrt(0.5_dp)

      u = 0.0_dp
      u([1, 2], 1) = H
      u([3, 4], 2) = H
      u(5, 3) = 1.0_dp
      u(1, 4) = H
      u(2, 4) = -H
      u(3, 5) = H
      u(4, 5) = -H
      u(6, 6) = 1.0_dp
   end function so_basis

   pure function transformed(a) result(b)
      !! P a P^T
      real(dp), intent(in) :: a(N, N)
      real(dp) :: b(N, N)
      integer :: i, j

      do j = 1, N
         do i = 1, N
            b(i, j) = real(SGN(i)*SGN(j), dp)*a(MAP(i), MAP(j))
         end do
      end do
   end function transformed

   pure function arbitrary(seed) result(a)
      !! A symmetric matrix with no symmetry under P
      integer, intent(in) :: seed
      real(dp) :: a(N, N)
      integer :: i, j

      do j = 1, N
         do i = 1, N
            a(i, j) = sin(real(seed + 3*min(i, j) + 7*max(i, j), dp))
         end do
      end do
   end function arbitrary

   pure function model_overlap() result(s)
      !! Symmetric under P and positive definite
      real(dp) :: s(N, N), a(N, N)
      integer :: i

      a = 0.1_dp*arbitrary(1)
      s = 0.5_dp*(a + transformed(a))
      do i = 1, N
         s(i, i) = s(i, i) + 1.0_dp
      end do
   end function model_overlap

   pure function model_fock() result(f)
      real(dp) :: f(N, N), a(N, N)

      a = arbitrary(11)
      f = 0.5_dp*(a + transformed(a))
   end function model_fock

   pure function parity(c) result(p)
      !! <c|P|c> / <c|c> in the Euclidean sense: +1 or -1 for a pure orbital
      real(dp), intent(in) :: c(N)
      real(dp) :: p
      integer :: i

      p = 0.0_dp
      do i = 1, N
         p = p + c(i)*real(SGN(i), dp)*c(MAP(i))
      end do
      p = p/dot_product(c, c)
   end function parity

   subroutine test_orthogonalizer(error)
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      real(dp), allocatable :: x(:, :)
      integer, allocatable :: blocks(:)
      real(dp) :: m(N, N), s(N, N)
      integer :: n_mo, i

      s = model_overlap()
      call symmetry_orthogonalizer(s, so_basis(), DIMS, x, blocks, n_mo, err)
      call check(error,.not. err%has_error(), "no error: "//err%get_message())
      if (allocated(error)) return
      call check(error, n_mo == N .and. all(blocks == DIMS), "nothing dropped")
      if (allocated(error)) return
      m = matmul(transpose(x), matmul(s, x))
      do i = 1, N
         m(i, i) = m(i, i) - 1.0_dp
      end do
      call check(error, maxval(abs(m)) < 1.0e-13_dp, "X^T S X = 1")
      if (allocated(error)) return
      do i = 1, N
         call check(error, abs(parity(x(:, i)) - merge(1.0_dp, -1.0_dp, i <= 3)) < 1.0e-13_dp, &
                    "a column of X belongs to its irrep")
         if (allocated(error)) return
      end do
   end subroutine test_orthogonalizer

   subroutine test_spectrum(error)
      !! Against the route with no symmetry in it: the plain orthogonaliser
      !! and one dense diagonalisation.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      real(dp), allocatable :: x(:, :), x_dense(:, :), coeff(:, :), eps(:)
      integer, allocatable :: blocks(:), irrep(:)
      real(dp) :: s(N, N), f(N, N), f_dense(N, N), eps_dense(N)
      integer :: n_mo, info

      s = model_overlap()
      f = model_fock()
      call symmetry_orthogonalizer(s, so_basis(), DIMS, x, blocks, n_mo, err)
      call diagonalize_blocked(f, x, blocks, coeff, eps, irrep, err)
      call check(error,.not. err%has_error(), "no error: "//err%get_message())
      if (allocated(error)) return

      call build_orthogonalizer(s, x_dense, n_mo, err)
      f_dense = matmul(transpose(x_dense), matmul(f, x_dense))
      call pic_syev(f_dense, eps_dense, jobz="N", uplo="U", info=info)
      call check(error, maxval(abs(eps - eps_dense)) < 1.0e-12_dp, "the same orbital energies")
      if (allocated(error)) return
      ! F C = S C eps
      call check(error, maxval(abs(matmul(f, coeff) - matmul(s, coeff)*spread(eps, 1, N))) < 1.0e-12_dp, &
                 "the orbitals solve the generalised eigenproblem")
   end subroutine test_spectrum

   subroutine test_labels(error)
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      real(dp), allocatable :: x(:, :), coeff(:, :), eps(:)
      integer, allocatable :: blocks(:), irrep(:)
      integer :: n_mo, m

      call symmetry_orthogonalizer(model_overlap(), so_basis(), DIMS, x, blocks, n_mo, err)
      call diagonalize_blocked(model_fock(), x, blocks, coeff, eps, irrep, err)
      call check(error, count(irrep == 1) == 3 .and. count(irrep == 2) == 3, "three orbitals per irrep")
      if (allocated(error)) return
      call check(error, all(eps(2:) >= eps(:N - 1)), "ascending across irreps")
      if (allocated(error)) return
      do m = 1, N
         call check(error, abs(parity(coeff(:, m)) - merge(1.0_dp, -1.0_dp, irrep(m) == 1)) < 1.0e-12_dp, &
                    "the label is the orbital's parity")
         if (allocated(error)) return
      end do
   end subroutine test_labels

   subroutine test_degenerate(error)
      !! F = S makes every orbital energy one. A dense diagonalisation may
      !! return any mixture; the blocked one cannot, and breaks the tie
      !! towards the first irrep.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      real(dp), allocatable :: x(:, :), coeff(:, :), eps(:)
      integer, allocatable :: blocks(:), irrep(:)
      integer :: n_mo, m

      call symmetry_orthogonalizer(model_overlap(), so_basis(), DIMS, x, blocks, n_mo, err)
      call diagonalize_blocked(model_overlap(), x, blocks, coeff, eps, irrep, err)
      call check(error, maxval(abs(eps - 1.0_dp)) < 1.0e-13_dp, "six degenerate levels")
      if (allocated(error)) return
      do m = 1, N
         call check(error, abs(abs(parity(coeff(:, m))) - 1.0_dp) < 1.0e-12_dp, "no orbital mixes the irreps")
         if (allocated(error)) return
      end do
   end subroutine test_degenerate

   subroutine test_occupied(error)
      !! The orbitals asked for come first, the `inner` ones first of all.
      !! With F = S every level is degenerate to rounding, so nothing but the
      !! occupations can be deciding which irreps lead.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      real(dp), allocatable :: x(:, :), coeff(:, :), eps(:)
      integer, allocatable :: blocks(:), irrep(:), plain(:), occupied(:), inner(:), nothing(:)
      integer :: n_mo

      call symmetry_orthogonalizer(model_overlap(), so_basis(), DIMS, x, blocks, n_mo, err)
      call diagonalize_blocked(model_overlap(), x, blocks, coeff, eps, plain, err)
      call diagonalize_blocked(model_overlap(), x, blocks, coeff, eps, irrep, err, &
                               occupied=nothing, inner=nothing)
      call check(error, all(irrep == plain), "unallocated occupations change nothing")
      if (allocated(error)) return

      occupied = [1, 2]
      call diagonalize_blocked(model_overlap(), x, blocks, coeff, eps, irrep, err, &
                               occupied=occupied)
      call check(error, count(irrep(1:3) == 1) == 1 .and. count(irrep(1:3) == 2) == 2, &
                 "one of the first irrep and two of the second lead")
      if (allocated(error)) return
      call check(error, count(irrep == 1) == 3 .and. count(irrep == 2) == 3, &
                 "no orbital is lost or repeated")
      if (allocated(error)) return

      inner = [0, 1]
      call diagonalize_blocked(model_overlap(), x, blocks, coeff, eps, irrep, err, &
                               occupied=occupied, inner=inner)
      call check(error, irrep(1) == 2 .and. count(irrep(2:3) == 1) == 1, &
                 "the inner orbital leads the occupied ones")
      if (allocated(error)) return

      call check_irrep_occupations(blocks, occupied, 3, "the list", err)
      call check(error,.not. err%has_error(), "a list that fits is accepted")
      if (allocated(error)) return
      call check_irrep_occupations(blocks, occupied, 4, "the list", err)
      call check(error, err%has_error(), "a list that does not add up is refused")
      if (allocated(error)) return
      call check_irrep_occupations(blocks, [4, 0], 4, "the list", err)
      call check(error, err%has_error(), "more orbitals than an irrep has is refused")
      if (allocated(error)) return
      call check_irrep_occupations(blocks, [1, 1, 1], 3, "the list", err)
      call check(error, err%has_error(), "a list of the wrong length is refused")
   end subroutine test_occupied

   subroutine test_lindep(error)
      !! Function 6 is alone in its irrep with 5 in the other; scaling its
      !! overlap down makes one odd eigenvalue small without touching the
      !! even block.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      real(dp), allocatable :: x(:, :)
      integer, allocatable :: blocks(:)
      real(dp) :: s(N, N), s_min, s_kept
      integer :: n_mo

      s = 0.0_dp
      s(1, 1) = 1.0_dp
      s(2, 2) = 1.0_dp
      s(3, 3) = 1.0_dp
      s(4, 4) = 1.0_dp
      s(5, 5) = 1.0_dp
      s(6, 6) = 1.0e-9_dp
      call symmetry_orthogonalizer(s, so_basis(), DIMS, x, blocks, n_mo, err, &
                                   smallest_overlap=s_min, smallest_kept=s_kept)
      call check(error, n_mo == 5 .and. all(blocks == [3, 2]), "one odd function dropped")
      if (allocated(error)) return
      call check(error, abs(s_min - 1.0e-9_dp) < 1.0e-15_dp .and. abs(s_kept - 1.0_dp) < 1.0e-13_dp, &
                 "the smallest eigenvalues are reported")
      if (allocated(error)) return
      call symmetry_orthogonalizer(s, so_basis(), DIMS, x, blocks, n_mo, err, threshold=1.0e-10_dp)
      call check(error, n_mo == N, "a lower threshold keeps it")
   end subroutine test_lindep

   subroutine test_symmetrize(error)
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      real(dp), allocatable :: x(:, :)
      integer, allocatable :: blocks(:)
      real(dp) :: s(N, N), f(N, N), once(N, N)
      integer :: n_mo

      s = model_overlap()
      call symmetry_orthogonalizer(s, so_basis(), DIMS, x, blocks, n_mo, err)

      f = model_fock()
      call symmetrize_blocked(f, s, x, blocks)
      call check(error, maxval(abs(f - model_fock())) < 1.0e-12_dp, "a symmetric operator is unchanged")
      if (allocated(error)) return

      f = arbitrary(5)
      call check(error, maxval(abs(f - transformed(f))) > 1.0e-2_dp, "the test matrix has no symmetry to begin with")
      if (allocated(error)) return
      call symmetrize_blocked(f, s, x, blocks)
      once = f
      call check(error, maxval(abs(f - transformed(f))) < 1.0e-12_dp, "the result commutes with P")
      if (allocated(error)) return
      call symmetrize_blocked(f, s, x, blocks)
      call check(error, maxval(abs(f - once)) < 1.0e-12_dp, "applying it twice changes nothing")
   end subroutine test_symmetrize

   subroutine test_refused(error)
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      real(dp), allocatable :: x(:, :), coeff(:, :), eps(:)
      integer, allocatable :: blocks(:), irrep(:)
      integer :: n_mo

      call symmetry_orthogonalizer(model_overlap(), so_basis(), [3, 2], x, blocks, n_mo, err)
      call check(error, err%has_error(), "irrep sizes that do not add up")
      if (allocated(error)) return
      call err%clear()
      call symmetry_orthogonalizer(model_overlap(), so_basis(), DIMS, x, blocks, n_mo, err)
      call diagonalize_blocked(model_fock(), x, [3, 2], coeff, eps, irrep, err)
      call check(error, err%has_error(), "blocks that do not cover the orthogonaliser")
   end subroutine test_refused

end module test_mqc_scf_symmetry

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_scf_symmetry, only: collect_mqc_scf_symmetry_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0

   testsuites = [ &
                new_testsuite("mqc_scf_symmetry", collect_mqc_scf_symmetry_tests) &
                ]

   do is = 1, size(testsuites)
      write (*, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if

end program tester
