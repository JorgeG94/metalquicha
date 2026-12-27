!! The Hamiltonian diagonal over an occupation-restricted active space
module test_mqc_ormas_ci
   !! Two things are being checked here at once, and they are worth separating.
   !!
   !! The *physics* is not new. A restricted space contains fewer determinants
   !! than a complete one, not different ones, so every diagonal element is the
   !! same Slater rule it always was. `matches_slater_rules` recomputes each
   !! one from the two occupation strings by the textbook expression and
   !! compares.
   !!
   !! The *layout* is new, and is the reason this test exists at all.
   !! `ormas_diagonal` fills its array by walking the space in storage order
   !! with a running counter, never once evaluating an address; the test reaches
   !! the same elements through `determinant_address`. Agreement at every
   !! determinant means the counter and the formula describe the same layout,
   !! which is a far sharper statement than any energy could make and is
   !! available before a single excitation has been written. If the two ever
   !! disagree, the offsets are wrong and everything built on them would be
   !! wrong in a way that shows up as a plausible number much later.
   !!
   !! `agrees_with_the_cas_diagonal` closes the loop from the other side: a
   !! partition that restricts nothing must reproduce, element for element, the
   !! diagonal that `mqc_ci` was validated against PySCF for.
   !!
   !! The traces come from `tools/ormas_reference/ormas_reference.py`, which
   !! builds the same model Hamiltonian and the same partitions in Python and
   !! is itself checked against `pyscf.fci`. It shares no code, no ordering and
   !! no language with any of this, so agreement is not two readings of one
   !! mistake -- and unlike the element-by-element comparison, a trace notices
   !! a determinant that was visited twice.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp, int64
   use mqc_error, only: error_t
   use mqc_determinants, only: link_table_t, build_link_table
   use mqc_ormas_space, only: ormas_space_t, build_ormas_space, ormas_strings, &
                              determinant_address, ormas_closure_t, build_ormas_closure
   use mqc_ci, only: ci_diagonal, absorb_one_electron
   use mqc_davidson, only: SPIN_PENALTY, davidson_control_t
   use mqc_rdm, only: rdm_energy, active_space_rdms, spin_square_of_density
   use mqc_ci_transform, only: string_rotation_matrix, transform_ci_vector, &
                               scatter_restricted_ci, rotation_stays_within, &
                               transform_restricted_ci
   use mqc_ormas_ci, only: ormas_diagonal, full_space_index, ormas_lowest, &
                           ormas_sigma, ormas_sigma_direct, ormas_solve, &
                           ormas_sigma_tiled, ormas_density_matrices, build_ormas_links, &
                           penalise_spin, ormas_transition_densities
   use mqc_ormas_product, only: ormas_plan_t, plan_ormas_product, ormas_product, &
                                ormas_exchange_parity, ormas_team_size, average_exchange, &
                                ormas_one_electron, ormas_one_electron_overlaps
   use mqc_ormas_response, only: ormas_response_t
   use mqc_ormas_memory, only: SUBSPACE_LEAST
   use omp_lib, only: omp_get_max_threads, omp_set_num_threads
   implicit none
   private

   public :: collect_mqc_ormas_ci_tests

   integer, parameter :: NCHOL = 3
   real(dp), parameter :: TOL = 1.0e-12_dp

contains

   subroutine collect_mqc_ormas_ci_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("matches_slater_rules", test_slater), &
                  new_unittest("agrees_with_the_cas_diagonal", test_against_cas), &
                  new_unittest("energies_match_the_python_reference", test_energies), &
                  new_unittest("direct_sigma_matches_the_projected_one", test_direct), &
                  new_unittest("product_matches_the_tiled_one", test_product), &
                  new_unittest("product_takes_a_spin_penalty", test_penalised_product), &
                  new_unittest("penalty_lifts_by_the_spin", test_penalised_solve), &
                  new_unittest("product_repeats_to_the_bit", test_repeats), &
                  new_unittest("product_is_not_transposed", test_one_sided_tensor), &
                  new_unittest("other_tensors_take_the_tiled_route", test_other_tensor), &
                  new_unittest("iterative_solver_finds_the_same_states", test_iterative), &
                  new_unittest("even_solve_stays_even", test_stays_even), &
                  new_unittest("a_small_subspace_finds_the_same_state", test_small_subspace), &
                  new_unittest("nearly_even_guess_does_not_stall", test_noisy_parity), &
                  new_unittest("chained_solves_do_not_stall", test_chained), &
                  new_unittest("densities_rebuild_the_energy", test_densities), &
                  new_unittest("transition_densities_are_a_difference", test_transition), &
                  new_unittest("one_electron_operators_against_the_product", &
                               test_one_electron), &
                  new_unittest("closed_subspaces_are_inactive", test_closed), &
                  new_unittest("contained_rotation_matches_the_complete_one", &
                               test_contained_rotation), &
                  new_unittest("an_unsolved_response_is_counted", test_unsolved_response), &
                  new_unittest("a_degenerate_partner_is_left_out", test_partner), &
                  new_unittest("a_change_that_moves_nothing_has_no_response", &
                               test_null_response), &
                  new_unittest("rejects_mismatched_integrals", test_refusals) &
                  ]
   end subroutine collect_mqc_ormas_ci_tests

   subroutine model_integrals(norb, h1e, eri, dominant)
      !! A Hamiltonian with the right symmetries and no physics
      !!
      !! `h_pq = -1/(p+q)` and a Cholesky-factorised two-electron tensor
      !! `(pq|rs) = sum_L B_pqL B_rsL` with `B_pqL = 1/(p+q+L)`, on zero-based
      !! indices. Factorising rather than filling entries at random is what
      !! makes `(pq|rs)` carry the eightfold permutational symmetry a real
      !! integral has, which the diagonal expression quietly assumes.
      integer, intent(in) :: norb
      real(dp), allocatable, intent(out) :: h1e(:, :)
      real(dp), allocatable, intent(out) :: eri(:, :, :, :)
      logical, intent(in), optional :: dominant
         !! Separate the orbitals in energy, so the determinants separate too.
         !! The plain model puts the whole spectrum inside a few times 1e-4,
         !! which is fine for checking a Hamiltonian and useless for checking a
         !! solver that preconditions with the diagonal -- there the diagonal
         !! says almost nothing about where a determinant's energy sits, and
         !! Davidson stalls for reasons that have nothing to do with the code
         !! under test.

      real(dp) :: b(norb, norb, NCHOL)
      integer :: p, q, r, s, l

      allocate (h1e(norb, norb), eri(norb, norb, norb, norb))
      do q = 1, norb
         do p = 1, norb
            h1e(p, q) = -1.0_dp/real((p - 1) + (q - 1) + 2, dp)
         end do
      end do
      if (present(dominant)) then
         if (dominant) then
            do p = 1, norb
               h1e(p, p) = -2.0_dp*real(norb - p + 1, dp)
            end do
         end if
      end if
      do l = 1, NCHOL
         do q = 1, norb
            do p = 1, norb
               b(p, q, l) = 1.0_dp/real((p - 1) + (q - 1) + (l - 1) + 3, dp)
            end do
         end do
      end do

      eri = 0.0_dp
      do s = 1, norb
         do r = 1, norb
            do q = 1, norb
               do p = 1, norb
                  do l = 1, NCHOL
                     eri(p, q, r, s) = eri(p, q, r, s) + b(p, q, l)*b(r, s, l)
                  end do
               end do
            end do
         end do
      end do
   end subroutine model_integrals

   pure function slater_diagonal(alpha, beta, norb, h1e, eri) result(element)
      !! `<D|H|D>` written out directly from the two strings
      !!
      !! Deliberately the naive form -- every pair, no hoisting, no
      !! precomputed vectors -- so that it shares nothing with the
      !! implementation but the integrals themselves.
      integer(int64), intent(in) :: alpha, beta
      integer, intent(in) :: norb
      real(dp), intent(in) :: h1e(:, :), eri(:, :, :, :)
      real(dp) :: element

      integer :: p, q

      element = 0.0_dp

      do p = 1, norb
         if (btest(alpha, p - 1)) element = element + h1e(p, p)
         if (btest(beta, p - 1)) element = element + h1e(p, p)
      end do

      do p = 1, norb
         do q = p + 1, norb
            if (btest(alpha, p - 1) .and. btest(alpha, q - 1)) &
               element = element + eri(p, p, q, q) - eri(p, q, q, p)
            if (btest(beta, p - 1) .and. btest(beta, q - 1)) &
               element = element + eri(p, p, q, q) - eri(p, q, q, p)
         end do
      end do

      do p = 1, norb
         if (.not. btest(alpha, p - 1)) cycle
         do q = 1, norb
            if (btest(beta, q - 1)) element = element + eri(p, p, q, q)
         end do
      end do
   end function slater_diagonal

   subroutine check_one_partition(first_orbital, norb, na, nb, min_e, max_e, trace, error)
      !! Every determinant of one partition, by Slater rules and by address
      !!
      !! `trace` is the sum of the diagonal, computed independently by
      !! `tools/ormas_reference/ormas_reference.py`. Being a sum it does not
      !! care what order the determinants were enumerated in, which is what
      !! lets a number from another language check this one at all -- and it
      !! catches a determinant counted twice or missed, which comparing
      !! elements one at a time cannot.
      integer, intent(in) :: first_orbital(:), min_e(:), max_e(:)
      integer, intent(in) :: norb, na, nb
      real(dp), intent(in) :: trace
      type(error_type), allocatable, intent(inout) :: error

      type(ormas_space_t) :: space
      type(error_t) :: err
      integer(int64), allocatable :: alpha(:), beta(:)
      real(dp), allocatable :: h1e(:, :), eri(:, :, :, :), diagonal(:)
      logical, allocatable :: seen(:)
      integer :: ia, ib, ga, gb
      integer(int64) :: at
      real(dp) :: expected

      call model_integrals(norb, h1e, eri)
      call build_ormas_space(first_orbital, norb, na, nb, min_e, max_e, space, err)
      call ormas_strings(space, alpha, beta, err)
      call ormas_diagonal(space, alpha, beta, h1e, eri, diagonal, err)
      call check(error,.not. err%has_error(), "building the diagonal failed")
      if (allocated(error)) return

      call check(error, size(diagonal, kind=int64) == space%n_determinants, &
                 "the diagonal is the wrong length")
      if (allocated(error)) return

      allocate (seen(space%n_determinants))
      seen = .false.

      do ia = 1, size(alpha)
         do ib = 1, size(beta)
            ga = space%alpha_string_class(ia)
            gb = space%beta_string_class(ib)
            if (.not. space%compatible(gb, ga)) cycle

            at = determinant_address(space, ia, ib)
            expected = slater_diagonal(alpha(ia), beta(ib), norb, h1e, eri)
            call check(error, diagonal(at), expected, thr=TOL, &
                       message="a diagonal element disagrees with the Slater rules")
            if (allocated(error)) return
            seen(at) = .true.
         end do
      end do

      call check(error, all(seen), "the walk skipped a determinant the address "// &
                 "formula reaches")
      if (allocated(error)) return

      call check(error, sum(diagonal), trace, thr=1.0e-9_dp, &
                 message="the trace disagrees with the python reference")
      if (allocated(error)) return

      deallocate (seen, diagonal, h1e, eri, alpha, beta)
      call space%destroy()
   end subroutine check_one_partition

   subroutine test_slater(error)
      !! Four partitions, every determinant of each
      type(error_type), allocatable, intent(out) :: error

      call check_one_partition([1, 3], 4, 2, 2, [2, 0], [4, 2], &
                               -20.010664176292_dp, error)
      if (allocated(error)) return

      call check_one_partition([1, 3, 5], 6, 3, 3, [2, 0, 0], [4, 4, 2], &
                               -173.027624139105_dp, error)
      if (allocated(error)) return

      ! Subspaces of unequal width.
      call check_one_partition([1, 4], 7, 3, 3, [4, 0], [6, 2], &
                               -155.090056159540_dp, error)
      if (allocated(error)) return

      ! Unequal spins, so the alpha and beta class lists differ and the layout
      ! is not symmetric.
      call check_one_partition([1, 3, 5], 6, 3, 1, [1, 0, 0], [4, 4, 2], &
                               -67.145428591886_dp, error)
      if (allocated(error)) return

      ! Windows the tightening pass rewrites.
      call check_one_partition([1, 4], 6, 2, 2, [0, 3], [6, 6], &
                               -28.034091825652_dp, error)
      if (allocated(error)) return
   end subroutine test_slater

   subroutine test_against_cas(error)
      !! A partition that restricts nothing reproduces `mqc_ci`'s diagonal
      !!
      !! Both spellings of an unrestricted space are checked: one subspace, and
      !! two subspaces with open windows -- the second has three occupation
      !! classes per spin and a full compatibility grid, so it exercises the
      !! whole layout and must still come out as the plain rectangle.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NORB = 4, NA = 2, NB = 2
      type(ormas_space_t) :: space
      type(error_t) :: err
      type(link_table_t) :: alpha_table, beta_table
      integer(int64), allocatable :: alpha(:), beta(:)
      real(dp), allocatable :: h1e(:, :), eri(:, :, :, :)
      real(dp), allocatable :: diagonal(:), reference(:, :)
      integer :: ia, ib
      integer(int64) :: at

      call model_integrals(NORB, h1e, eri)
      call build_link_table(NORB, NA, alpha_table, err)
      call build_link_table(NORB, NB, beta_table, err)
      call ci_diagonal(h1e, eri, alpha_table, beta_table, reference, err)
      call check(error,.not. err%has_error(), "the reference diagonal failed")
      if (allocated(error)) return

      call build_ormas_space([1], NORB, NA, NB, [NA + NB], [NA + NB], space, err)
      call ormas_strings(space, alpha, beta, err)
      call ormas_diagonal(space, alpha, beta, h1e, eri, diagonal, err)
      call check(error,.not. err%has_error(), "the restricted diagonal failed")
      if (allocated(error)) return

      do ib = 1, size(beta)
         do ia = 1, size(alpha)
            at = determinant_address(space, ia, ib)
            call check(error, diagonal(at), reference(ia, ib), thr=TOL, &
                       message="one open subspace differs from the CAS diagonal")
            if (allocated(error)) return
         end do
      end do
      deallocate (diagonal, alpha, beta)
      call space%destroy()

      call build_ormas_space([1, 3], NORB, NA, NB, [0, 0], [4, 4], space, err)
      call ormas_strings(space, alpha, beta, err)
      call ormas_diagonal(space, alpha, beta, h1e, eri, diagonal, err)
      call check(error,.not. err%has_error(), "the restricted diagonal failed")
      if (allocated(error)) return
      call check(error, space%n_alpha_classes, 3, "the partition should have classes")
      if (allocated(error)) return

      ! The strings are grouped by class here and so are not in the order
      ! `mqc_ci` uses, which is exactly why the comparison goes through the
      ! address rather than through a shared index.
      do ib = 1, size(beta)
         do ia = 1, size(alpha)
            at = determinant_address(space, ia, ib)
            call check(error, diagonal(at), &
                       slater_diagonal(alpha(ia), beta(ib), NORB, h1e, eri), thr=TOL, &
                       message="open windows differ from the Slater rules")
            if (allocated(error)) return
         end do
      end do

      call check(error, abs(sum(diagonal) - sum(reference)) < TOL, &
                 "the two spellings of an unrestricted space have different traces")
      if (allocated(error)) return

      call space%destroy()
      call alpha_table%destroy()
      call beta_table%destroy()
   end subroutine test_against_cas

   subroutine energies_of(first_orbital, norb, na, nb, min_e, max_e, expected, error)
      !! The three lowest roots of one partition, against transcribed values
      integer, intent(in) :: first_orbital(:), min_e(:), max_e(:)
      integer, intent(in) :: norb, na, nb
      real(dp), intent(in) :: expected(:)
      type(error_type), allocatable, intent(inout) :: error

      type(ormas_space_t) :: space
      type(error_t) :: err
      type(link_table_t) :: alpha_table, beta_table
      integer(int64), allocatable :: alpha(:), beta(:)
      integer, allocatable :: in_alpha(:), in_beta(:)
      real(dp), allocatable :: h1e(:, :), eri(:, :, :, :), folded(:, :), energies(:)
      integer :: root

      call model_integrals(norb, h1e, eri)
      call absorb_one_electron(h1e, eri, na + nb, folded, err)
      call build_link_table(norb, na, alpha_table, err)
      call build_link_table(norb, nb, beta_table, err)

      call build_ormas_space(first_orbital, norb, na, nb, min_e, max_e, space, err)
      call ormas_strings(space, alpha, beta, err)
      call full_space_index(space, alpha, beta, in_alpha, in_beta)
      call ormas_lowest(space, folded, alpha_table, beta_table, in_alpha, in_beta, &
                        size(expected), energies, err)
      call check(error,.not. err%has_error(), "solving the restricted space failed")
      if (allocated(error)) return

      do root = 1, size(expected)
         call check(error, energies(root), expected(root), thr=1.0e-10_dp, &
                    message="a root disagrees with the python reference")
         if (allocated(error)) return
      end do

      call space%destroy()
      call alpha_table%destroy()
      call beta_table%destroy()
   end subroutine energies_of

   subroutine test_energies(error)
      !! Every partition, against energies computed outside this language
      !!
      !! The numbers come from `tools/ormas_reference/ormas_reference.py`, which
      !! enumerates the determinants its own way, builds the Hamiltonian by the
      !! Slater-Condon rules and diagonalises it, and which reproduces
      !! `pyscf.fci` exactly when the windows exclude nothing. Nothing about the
      !! occupation classes, the compatibility grid or the addressing exists on
      !! that side, so agreement here is a statement about the space and the
      !! physics rather than about a shared convention.
      !!
      !! Three roots rather than one on purpose. A ground state can come out
      !! right from a Hamiltonian that is wrong on everything above it -- the
      !! lowest eigenvalue is the least sensitive thing the matrix has to say.
      type(error_type), allocatable, intent(out) :: error

      call energies_of([1, 3], 4, 2, 2, [2, 0], [4, 2], &
                       [-1.058450665249_dp, -1.049170312395_dp, -1.046492881715_dp], error)
      if (allocated(error)) return

      call energies_of([1, 3, 5], 6, 3, 3, [2, 0, 0], [4, 4, 2], &
                       [-1.186905707931_dp, -1.186602623927_dp, -1.186573312464_dp], error)
      if (allocated(error)) return

      call energies_of([1, 4], 7, 3, 3, [4, 0], [6, 2], &
                       [-1.229988119132_dp, -1.214487093893_dp, -1.212223692704_dp], error)
      if (allocated(error)) return

      call energies_of([1, 3, 5], 6, 3, 1, [1, 0, 0], [4, 4, 2], &
                       [-1.185387147112_dp, -1.184328705476_dp, -1.175651771473_dp], error)
      if (allocated(error)) return

      call energies_of([1, 4], 6, 2, 2, [0, 3], [6, 6], &
                       [-1.121243956258_dp, -1.121240844637_dp, -1.121137600250_dp], error)
      if (allocated(error)) return
   end subroutine test_energies

   subroutine direct_matches(first_orbital, norb, na, nb, min_e, max_e, error)
      !! One partition: the two sigma builds, on several vectors
      integer, intent(in) :: first_orbital(:), min_e(:), max_e(:)
      integer, intent(in) :: norb, na, nb
      type(error_type), allocatable, intent(inout) :: error

      type(ormas_space_t) :: space
      type(ormas_closure_t) :: closure
      type(error_t) :: err
      type(link_table_t) :: alpha_table, beta_table
      type(link_table_t) :: alpha_links, beta_links
      integer(int64), allocatable :: alpha(:), beta(:)
      integer, allocatable :: in_alpha(:), in_beta(:)
      real(dp), allocatable :: h1e(:, :), eri(:, :, :, :), folded(:, :)
      real(dp), allocatable :: ci(:), projected(:), direct(:)
      integer :: ndet, d, trial

      call model_integrals(norb, h1e, eri)
      call absorb_one_electron(h1e, eri, na + nb, folded, err)
      call build_link_table(norb, na, alpha_table, err)
      call build_link_table(norb, nb, beta_table, err)

      call build_ormas_space(first_orbital, norb, na, nb, min_e, max_e, space, err)
      call ormas_strings(space, alpha, beta, err)
      call full_space_index(space, alpha, beta, in_alpha, in_beta)
      call build_ormas_links(space, alpha, .true., alpha_links, err)
      call build_ormas_links(space, beta, .false., beta_links, err)
      call build_ormas_closure(space, closure, err)
      call check(error,.not. err%has_error(), "building the closure failed")
      if (allocated(error)) return

      ! Wider than the space, because an excitation leaves it; narrower than the
      ! rectangle, because that is the saving the whole exercise is for.
      call check(error, closure%n_determinants >= space%n_determinants, &
                 "the closure does not contain the space")
      if (allocated(error)) return
      call check(error, closure%n_determinants <= &
                 int(size(alpha), int64)*int(size(beta), int64), &
                 "the closure exceeds the complete space")
      if (allocated(error)) return

      ndet = int(space%n_determinants)
      allocate (ci(ndet), projected(ndet), direct(ndet))

      do trial = 1, 3
         ! Deterministic and spread over several orders of magnitude, so a term
         ! dropped anywhere shows rather than hiding under a larger one.
         do d = 1, ndet
            ci(d) = sin(real(d*trial, dp))/real(d + trial, dp)
         end do

         call ormas_sigma(space, folded, alpha_table, beta_table, in_alpha, in_beta, &
                          ci, projected, err)
         call ormas_sigma_direct(space, closure, folded, alpha_links, beta_links, &
                                 ci, direct, err)
         call check(error,.not. err%has_error(), "a sigma build failed")
         if (allocated(error)) return

         do d = 1, ndet
            call check(error, direct(d), projected(d), thr=1.0e-11_dp, &
                       message="the direct sigma differs from the projected one")
            if (allocated(error)) return
         end do

         ! And again with the intermediate forced into many small runs. The
         ! answer cannot depend on how it was cut up, and one run per alpha
         ! string is the most cutting up there is -- which is also the case
         ! where a contribution landing outside the run being built would show.
         call ormas_sigma_direct(space, closure, folded, alpha_links, beta_links, &
                                 ci, direct, err, max_columns=1_int64)
         call check(error,.not. err%has_error(), "the tiled sigma failed")
         if (allocated(error)) return
         do d = 1, ndet
            call check(error, direct(d), projected(d), thr=1.0e-11_dp, &
                       message="the sigma depends on how the intermediate was tiled")
            if (allocated(error)) return
         end do
      end do

      ! And symmetric, which is a different claim from matching the projected
      ! build and fails differently: an asymmetric sigma gives a Davidson that
      ! stalls at a residual it cannot reduce rather than one that reports
      ! anything wrong.
      block
         real(dp), allocatable :: matrix(:, :)
         real(dp) :: worst
         integer :: r, c
         allocate (matrix(ndet, ndet))
         do d = 1, ndet
            ci = 0.0_dp
            ci(d) = 1.0_dp
            call ormas_sigma_direct(space, closure, folded, alpha_links, beta_links, &
                                    ci, direct, err)
            matrix(:, d) = direct
         end do
         worst = 0.0_dp
         do c = 1, ndet
            do r = 1, ndet
               worst = max(worst, abs(matrix(r, c) - matrix(c, r)))
            end do
         end do
         call check(error, worst < 1.0e-11_dp, "the direct sigma is not symmetric")
         deallocate (matrix)
      end block
      if (allocated(error)) return

      deallocate (ci, projected, direct)
      call space%destroy()
      call closure%destroy()
      call alpha_table%destroy()
      call beta_table%destroy()
      call alpha_links%destroy()
      call beta_links%destroy()
   end subroutine direct_matches

   subroutine test_direct(error)
      !! The sigma that stays inside the closure, against the one that does not
      !!
      !! The projected build is already known good -- its energies reproduce an
      !! independent reference that itself reproduces PySCF. So this asks a
      !! single sharp question: does restricting the intermediate to the space
      !! plus one excitation lose anything? If the closure were too small the
      !! two would differ, and differ in exactly the terms that are hardest to
      !! reason about -- a double excitation whose intermediate step is outside
      !! the space, which no count and no symmetry would miss.
      !!
      !! Compared vector by vector rather than through an energy. An eigenvalue
      !! is a scalar summary and a wrong sigma can still produce a plausible
      !! one; two sigma vectors agreeing at every determinant, on several
      !! unrelated inputs, cannot be a coincidence.
      type(error_type), allocatable, intent(out) :: error

      call direct_matches([1, 3], 4, 2, 2, [2, 0], [4, 2], error)
      if (allocated(error)) return

      call direct_matches([1, 3, 5], 6, 3, 3, [2, 0, 0], [4, 4, 2], error)
      if (allocated(error)) return

      call direct_matches([1, 4], 7, 3, 3, [4, 0], [6, 2], error)
      if (allocated(error)) return

      call direct_matches([1, 3, 5], 6, 3, 1, [1, 0, 0], [4, 4, 2], error)
      if (allocated(error)) return

      call direct_matches([1, 4], 6, 2, 2, [0, 3], [6, 6], error)
      if (allocated(error)) return

      ! And a partition that restricts nothing, where the closure is the whole
      ! rectangle and the two builds must agree trivially.
      call direct_matches([1, 3], 4, 2, 2, [0, 0], [4, 4], error)
      if (allocated(error)) return

      ! A partition where classes are actually dropped -- three of the ten sit
      ! two excitations out and their strings are never built. The projected
      ! build knows nothing of that and works over the complete space, so this
      ! is where a class pruned too eagerly would show as a missing term.
      call direct_matches([1, 5, 9], 12, 3, 3, [4, 0, 0], [6, 2, 0], error)
      if (allocated(error)) return
   end subroutine test_direct

   subroutine scrambled_vector(space, parity, vector)
      !! A vector with no structure, or with that parity under the exchange of
      !! the two spins' strings
      type(ormas_space_t), intent(in) :: space
      integer, intent(in) :: parity   !! +1, -1, or 0 for none
      real(dp), allocatable, intent(out) :: vector(:)

      integer(int64) :: d, across
      integer :: ia, ib

      allocate (vector(space%n_determinants))
      do d = 1, space%n_determinants
         vector(d) = sin(real(mod(d*7919_int64, 104729_int64), dp))
      end do
      if (parity == 0) return
      do ia = 1, size(space%alpha_string_class)
         do ib = 1, ia
            if (.not. space%compatible(space%beta_string_class(ib), &
                                       space%alpha_string_class(ia))) cycle
            d = determinant_address(space, ia, ib)
            across = determinant_address(space, ib, ia)
            vector(d) = 0.5_dp*(vector(d) + parity*vector(across))
            vector(across) = parity*vector(d)
         end do
      end do
   end subroutine scrambled_vector

   subroutine product_matches(first_orbital, norb, na, nb, min_e, max_e, error, team, &
                              penalised)
      !! One partition: the product and the densities against the tiled route
      !!
      !! On vectors even, odd and neither, which are two code paths and a sign,
      !! and with one thread and three on offer, since what a thread scatters
      !! out of its own strings goes through a buffer of its own. A space takes
      !! a thread per 500 determinants, so the small ones run on one either
      !! way; `team` says which must not.
      integer, intent(in) :: first_orbital(:), min_e(:), max_e(:)
      integer, intent(in) :: norb, na, nb
      type(error_type), allocatable, intent(inout) :: error
      integer, intent(in), optional :: team
         !! Threads this space has to take when three are on offer
      logical, intent(in), optional :: penalised
         !! Whether the Hamiltonian carries a penalty on spin

      type(ormas_space_t) :: space
      type(ormas_closure_t) :: closure
      type(ormas_plan_t) :: plan
      type(error_t) :: err
      type(link_table_t) :: alpha_links, beta_links
      integer(int64), allocatable :: alpha(:), beta(:)
      real(dp), allocatable :: h1e(:, :), eri(:, :, :, :), folded(:, :)
      real(dp), allocatable :: ci(:), tiled(:), sigma(:)
      real(dp), allocatable :: dm1(:, :), dm2(:, :, :, :), ref1(:, :), ref2(:, :, :, :)
      integer :: parity, threads, before
      logical :: with_penalty

      call model_integrals(norb, h1e, eri)
      with_penalty = .false.
      if (present(penalised)) with_penalty = penalised
      if (with_penalty) call penalise_spin(eri)
      call absorb_one_electron(h1e, eri, na + nb, folded, err)
      call build_ormas_space(first_orbital, norb, na, nb, min_e, max_e, space, err)
      call build_ormas_closure(space, closure, err)
      call ormas_strings(space, alpha, beta, err)
      call build_ormas_links(space, alpha, .true., alpha_links, err)
      call build_ormas_links(space, beta, .false., beta_links, err)
      call plan_ormas_product(space, alpha_links, beta_links, plan, err, folded)
      call check(error,.not. err%has_error(), "preparing the product failed")
      if (allocated(error)) return
      call check(error, plan%usable, "a real Hamiltonian was refused by the product")
      if (allocated(error)) return
      call check(error, allocated(plan%antisymmetric) .eqv. with_penalty, &
                 "the antisymmetric pairs should be there for a penalty and not otherwise")
      if (allocated(error)) return

      allocate (tiled(space%n_determinants), sigma(space%n_determinants))
      before = omp_get_max_threads()
      do parity = -1, 1
         if (parity /= 0 .and. na /= nb) cycle
         call scrambled_vector(space, parity, ci)
         if (na == nb) then
            call check(error, ormas_exchange_parity(space, ci), parity, &
                       "the parity of a vector was read wrongly")
            if (allocated(error)) return
         end if
         call ormas_sigma_tiled(space, closure, folded, alpha_links, beta_links, ci, tiled, err)
         call ormas_density_matrices(space, ci, ref1, ref2, err, max_columns=10000_int64)
         do threads = 1, 3, 2
            call omp_set_num_threads(threads)
            if (present(team) .and. threads == 3) then
               call check(error, ormas_team_size(space), team, &
                          "the space was not worked by the threads it should be")
               if (allocated(error)) return
            end if
            call ormas_product(space, closure, plan, ci, sigma)
            call ormas_density_matrices(space, ci, dm1, dm2, err)
            call omp_set_num_threads(before)
            call check(error,.not. err%has_error(), "a density build failed")
            if (allocated(error)) return
            call check(error, maxval(abs(sigma - tiled)) <= 1.0e-13_dp*maxval(abs(tiled)), &
                       "the product differs from the tiled one")
            if (allocated(error)) return
            call check(error, maxval(abs(dm1 - ref1)) <= 1.0e-13_dp*maxval(abs(ref1)), &
                       "the one-particle density differs from the tiled one")
            if (allocated(error)) return
            call check(error, maxval(abs(dm2 - ref2)) <= 1.0e-13_dp*maxval(abs(ref2)), &
                       "the two-particle density differs from the tiled one")
            if (allocated(error)) return
         end do
      end do

      call space%destroy()
      call closure%destroy()
      call alpha_links%destroy()
      call beta_links%destroy()
   end subroutine product_matches

   subroutine test_product(error)
      !! The threaded product against `ormas_sigma_tiled`, at every shape
      type(error_type), allocatable, intent(out) :: error

      ! Three closed pairs beside six electrons in six orbitals, and up to
      ! two holes in the pairs. Six orbitals give the last subspace enough
      ! strings to be a run of their own; four give it too few.
      call product_matches([1, 4], 9, 6, 6, [6, 0], [6, 6], error, team=1)
      if (allocated(error)) return
      call product_matches([1, 4], 9, 6, 6, [5, 0], [6, 7], error, team=3)
      if (allocated(error)) return
      call product_matches([1, 4], 9, 6, 6, [4, 0], [6, 8], error, team=3)
      if (allocated(error)) return
      call product_matches([1, 4], 7, 5, 5, [5, 0], [6, 5], error)
      if (allocated(error)) return

      ! The same with the bonds first, where a run spans the holes.
      call product_matches([1, 7], 9, 6, 6, [0, 5], [7, 6], error, team=3)
      if (allocated(error)) return

      ! Unequal counts, one of them leaving a run longer than a piece may be.
      call product_matches([1, 4], 9, 6, 5, [5, 0], [6, 6], error)
      if (allocated(error)) return
      call product_matches([1, 2], 12, 1, 6, [1, 0], [2, 6], error)
      if (allocated(error)) return
      call product_matches([1, 2], 12, 6, 1, [1, 0], [2, 6], error)
      if (allocated(error)) return
      call product_matches([1, 3], 6, 3, 0, [1, 0], [2, 2], error)
      if (allocated(error)) return

      ! Three subspaces with a floor and a ceiling on each, and one that
      ! restricts nothing.
      call product_matches([1, 4, 7], 9, 4, 4, [2, 1, 1], [4, 4, 3], error)
      if (allocated(error)) return
      call product_matches([1, 4, 7], 9, 5, 3, [2, 1, 1], [4, 4, 3], error)
      if (allocated(error)) return
      call product_matches([1, 4], 7, 3, 3, [0, 0], [6, 6], error)
      if (allocated(error)) return
   end subroutine test_product

   subroutine test_penalised_product(error)
      !! The product of a Hamiltonian with a penalty on spin
      !!
      !! Its tensor is not symmetric under exchanging the orbitals of one pair.
      !! The tiled route works in ordered pairs and does not mind.
      type(error_type), allocatable, intent(out) :: error

      call product_matches([1, 4], 9, 6, 6, [5, 0], [6, 7], error, team=3, penalised=.true.)
      if (allocated(error)) return
      call product_matches([1, 7], 9, 6, 6, [0, 5], [7, 6], error, team=3, penalised=.true.)
      if (allocated(error)) return
      call product_matches([1, 4], 9, 6, 5, [5, 0], [6, 6], error, penalised=.true.)
      if (allocated(error)) return
      call product_matches([1, 2], 12, 1, 6, [1, 0], [2, 6], error, penalised=.true.)
      if (allocated(error)) return
      call product_matches([1, 3], 6, 3, 0, [1, 0], [2, 2], error, penalised=.true.)
      if (allocated(error)) return
      call product_matches([1, 4, 7], 9, 4, 4, [2, 1, 1], [4, 4, 3], error, penalised=.true.)
      if (allocated(error)) return
      call product_matches([1, 4, 7], 9, 5, 3, [2, 1, 1], [4, 4, 3], error, penalised=.true.)
   end subroutine test_penalised_product

   subroutine penalised_solve_of(first_orbital, norb, na, nb, min_e, max_e, error)
      !! One partition: the eigenvalues with the penalty against the densities
      !!
      !! `E + SPIN_PENALTY (S(S+1) + N(N-4)/4)`, with the energy and the spin of
      !! the unpenalised Hamiltonian's density matrices.
      integer, intent(in) :: first_orbital(:), min_e(:), max_e(:)
      integer, intent(in) :: norb, na, nb
      type(error_type), allocatable, intent(inout) :: error

      integer, parameter :: ROOTS = 3
      type(ormas_space_t) :: space
      type(error_t) :: err
      real(dp), allocatable :: h1e(:, :), eri(:, :, :, :), penalised(:, :, :, :)
      real(dp), allocatable :: energies(:), vectors(:, :), dm1(:, :), dm2(:, :, :, :)
      real(dp) :: spin, lift, s
      integer :: root, n

      n = na + nb
      call model_integrals(norb, h1e, eri, dominant=.true.)
      penalised = eri
      call penalise_spin(penalised)
      call build_ormas_space(first_orbital, norb, na, nb, min_e, max_e, space, err)
      call ormas_solve(space, h1e, penalised, ROOTS, energies, vectors, err)
      call check(error,.not. err%has_error(), "the penalised solve failed")
      if (allocated(error)) return
      do root = 1, ROOTS
         call ormas_density_matrices(space, vectors(:, root), dm1, dm2, err)
         spin = spin_square_of_density(dm2, n)
         lift = SPIN_PENALTY*(spin + 0.25_dp*real(n*(n - 4), dp))
         call check(error, energies(root) - lift, rdm_energy(h1e, eri, dm1, dm2), &
                    thr=1.0e-9_dp, message="the penalty is not a multiple of S^2")
         if (allocated(error)) return
         s = 0.5_dp*(sqrt(1.0_dp + 4.0_dp*spin) - 1.0_dp)
         call check(error, abs(2.0_dp*s - nint(2.0_dp*s)) < 1.0e-6_dp, &
                    "a root of a Hamiltonian that commutes with S^2 has no definite spin")
         if (allocated(error)) return
      end do
   end subroutine penalised_solve_of

   subroutine test_penalised_solve(error)
      !! What a penalty on spin does to the eigenvalues, closed subspaces
      !! included: those are folded into the integrals of the others
      type(error_type), allocatable, intent(out) :: error

      call penalised_solve_of([1, 4], 7, 4, 3, [5, 0], [6, 2], error)
      if (allocated(error)) return
      call penalised_solve_of([1, 3, 6, 8], 8, 4, 4, [4, 2, 0, 0], [4, 4, 2, 0], error)
      if (allocated(error)) return
      call penalised_solve_of([1, 3], 7, 4, 3, [4, 3], [4, 3], error)
   end subroutine test_penalised_solve

   subroutine test_repeats(error)
      !! One thread count, one answer: the same bits however often it is asked
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NORB = 9, N_EACH = 6, REPEATS = 5
      type(ormas_space_t) :: space
      type(ormas_closure_t) :: closure
      type(ormas_plan_t) :: plan
      type(error_t) :: err
      type(link_table_t) :: alpha_links, beta_links
      integer(int64), allocatable :: alpha(:), beta(:)
      real(dp), allocatable :: h1e(:, :), eri(:, :, :, :), folded(:, :)
      real(dp), allocatable :: ci(:), first(:), again(:)
      integer :: before, k, parity

      call model_integrals(NORB, h1e, eri)
      call absorb_one_electron(h1e, eri, 2*N_EACH, folded, err)
      call build_ormas_space([1, 4], NORB, N_EACH, N_EACH, [5, 0], [6, 7], space, err)
      call build_ormas_closure(space, closure, err)
      call ormas_strings(space, alpha, beta, err)
      call build_ormas_links(space, alpha, .true., alpha_links, err)
      call build_ormas_links(space, beta, .false., beta_links, err)
      call plan_ormas_product(space, alpha_links, beta_links, plan, err, folded)
      call check(error,.not. err%has_error(), "preparing the product failed")
      if (allocated(error)) return

      allocate (first(space%n_determinants), again(space%n_determinants))
      before = omp_get_max_threads()
      call omp_set_num_threads(4)
      do parity = 0, 1
         call scrambled_vector(space, parity, ci)
         call ormas_product(space, closure, plan, ci, first)
         do k = 1, REPEATS
            call ormas_product(space, closure, plan, ci, again)
            if (any(again /= first)) exit
         end do
         if (k <= REPEATS) exit
      end do
      call omp_set_num_threads(before)
      call check(error, all(again == first), "the product changed between two calls")
   end subroutine test_repeats

   subroutine test_one_sided_tensor(error)
      !! A tensor with `g(pq,rs) /= g(rs,pq)` is multiplied by, not by its transpose
      !!
      !! No Hamiltonian is one. The product takes any tensor symmetric within
      !! each pair, so for this one it has to agree with the tiled route too.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NORB = 7, N_EACH = 4
      type(ormas_space_t) :: space
      type(ormas_closure_t) :: closure
      type(ormas_plan_t) :: plan
      type(error_t) :: err
      type(link_table_t) :: alpha_links, beta_links
      integer(int64), allocatable :: alpha(:), beta(:)
      real(dp), allocatable :: h1e(:, :), eri(:, :, :, :), folded(:, :)
      real(dp), allocatable :: ci(:), tiled(:), transposed(:), sigma(:)
      integer :: p, q, r, s, parity

      call model_integrals(NORB, h1e, eri)
      call absorb_one_electron(h1e, eri, 2*N_EACH, folded, err)
      do s = 1, NORB
         do r = 1, NORB
            do q = 1, NORB
               do p = 1, NORB
                  associate (element => folded(p + NORB*(q - 1), r + NORB*(s - 1)))
                     element = element + 0.01_dp*real((p + q)*r*s, dp)
                  end associate
               end do
            end do
         end do
      end do
      call build_ormas_space([1, 3], NORB, N_EACH, N_EACH, [3, 0], [4, 5], space, err)
      call build_ormas_closure(space, closure, err)
      call ormas_strings(space, alpha, beta, err)
      call build_ormas_links(space, alpha, .true., alpha_links, err)
      call build_ormas_links(space, beta, .false., beta_links, err)
      call plan_ormas_product(space, alpha_links, beta_links, plan, err, folded)
      call check(error,.not. err%has_error(), "preparing the product failed")
      if (allocated(error)) return
      call check(error, plan%usable, "a tensor symmetric within each pair was refused")
      if (allocated(error)) return

      allocate (tiled(space%n_determinants), transposed(space%n_determinants))
      allocate (sigma(space%n_determinants))
      do parity = 0, 1
         call scrambled_vector(space, parity, ci)
         call ormas_sigma_tiled(space, closure, folded, alpha_links, beta_links, ci, tiled, err)
         call ormas_sigma_tiled(space, closure, transpose(folded), alpha_links, beta_links, &
                                ci, transposed, err)
         call ormas_product(space, closure, plan, ci, sigma)
         call check(error, maxval(abs(tiled - transposed)) > 1.0e-3_dp*maxval(abs(tiled)), &
                    "the tensor and its transpose do the same, so this tests nothing")
         if (allocated(error)) return
         call check(error, maxval(abs(sigma - tiled)) <= 1.0e-13_dp*maxval(abs(tiled)), &
                    "the product is that of another tensor")
         if (allocated(error)) return
      end do
      call plan%destroy()
      call check(error,.not. (plan%usable .or. allocated(plan%symmetric) .or. &
                              allocated(plan%run_class) .or. allocated(plan%alpha%dest)), &
                 "a destroyed plan still holds its tables")
   end subroutine test_one_sided_tensor

   subroutine test_other_tensor(error)
      !! A tensor the unordered pairs cannot carry is worked in ordered ones
      !!
      !! The exchange integrals `(ps|rq)` in the place of `(pq|rs)`: symmetric
      !! under exchanging the orbitals of both pairs and not of one, as a spin
      !! penalty is, and unlike one they couple different antisymmetric pairs.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NORB = 6, N_EACH = 3
      type(ormas_space_t) :: space
      type(ormas_closure_t) :: closure
      type(ormas_plan_t) :: plan
      type(error_t) :: err
      type(link_table_t) :: alpha_links, beta_links, alpha_table, beta_table
      integer(int64), allocatable :: alpha(:), beta(:)
      integer, allocatable :: in_alpha(:), in_beta(:)
      real(dp), allocatable :: h1e(:, :), eri(:, :, :, :), exchange(:, :, :, :), folded(:, :)
      real(dp), allocatable :: ci(:), projected(:), direct(:)
      integer :: q, s

      call model_integrals(NORB, h1e, eri)
      allocate (exchange, mold=eri)
      do s = 1, NORB
         do q = 1, NORB
            exchange(:, q, :, s) = eri(:, s, :, q)
         end do
      end do
      call absorb_one_electron(h1e, exchange, 2*N_EACH, folded, err)
      call build_link_table(NORB, N_EACH, alpha_table, err)
      call build_link_table(NORB, N_EACH, beta_table, err)

      call build_ormas_space([1, 3], NORB, N_EACH, N_EACH, [3, 0], [4, 3], space, err)
      call build_ormas_closure(space, closure, err)
      call ormas_strings(space, alpha, beta, err)
      call full_space_index(space, alpha, beta, in_alpha, in_beta)
      call build_ormas_links(space, alpha, .true., alpha_links, err)
      call build_ormas_links(space, beta, .false., beta_links, err)
      call plan_ormas_product(space, alpha_links, beta_links, plan, err, folded)
      call check(error,.not. err%has_error(), "preparing the product failed")
      if (allocated(error)) return
      call check(error,.not. plan%usable, "the exchange tensor was taken as symmetric")
      if (allocated(error)) return

      allocate (projected(space%n_determinants), direct(space%n_determinants))
      call scrambled_vector(space, 0, ci)
      call ormas_sigma(space, folded, alpha_table, beta_table, in_alpha, in_beta, ci, &
                       projected, err)
      call ormas_sigma_direct(space, closure, folded, alpha_links, beta_links, ci, direct, err)
      call check(error,.not. err%has_error(), "a sigma build failed")
      if (allocated(error)) return
      call check(error, maxval(abs(direct - projected)) < 1.0e-12_dp, &
                 "the product of another tensor differs from the projected one")
   end subroutine test_other_tensor

   subroutine iterative_of(first_orbital, norb, na, nb, min_e, max_e, expected, error)
      !! Davidson over one partition, against the transcribed reference
      integer, intent(in) :: first_orbital(:), min_e(:), max_e(:)
      integer, intent(in) :: norb, na, nb
      real(dp), intent(in) :: expected(:)
      type(error_type), allocatable, intent(inout) :: error

      type(ormas_space_t) :: space
      type(error_t) :: err
      real(dp), allocatable :: h1e(:, :), eri(:, :, :, :)
      real(dp), allocatable :: energies(:), vectors(:, :)
      integer :: root
      real(dp) :: norm

      call model_integrals(norb, h1e, eri, dominant=.true.)
      call build_ormas_space(first_orbital, norb, na, nb, min_e, max_e, space, err)
      call ormas_solve(space, h1e, eri, size(expected), energies, vectors, err)
      call check(error,.not. err%has_error(), "the iterative solve failed")
      if (allocated(error)) return

      do root = 1, size(expected)
         call check(error, energies(root), expected(root), thr=1.0e-9_dp, &
                    message="an iterative root disagrees with the reference")
         if (allocated(error)) return

         norm = sqrt(sum(vectors(:, root)**2))
         call check(error, norm, 1.0_dp, thr=1.0e-10_dp, &
                    message="an eigenvector came back unnormalised")
         if (allocated(error)) return
      end do

      call space%destroy()
   end subroutine iterative_of

   subroutine test_iterative(error)
      !! Davidson finds what the dense solve found
      !!
      !! Same reference values as `energies_match_the_python_reference`, reached
      !! without ever forming a matrix. Comparing against the same numbers on
      !! purpose: the dense route and this one share the space, the addressing
      !! and the integrals but not the sigma -- one goes through the complete
      !! space and the other through the closure -- so agreement is a statement
      !! about the two sigma builds, and about the solver finding the states
      !! rather than merely something low.
      !!
      !! Three roots each, because a preconditioner that is subtly wrong still
      !! finds a ground state and stalls or lands elsewhere above it.
      !!
      !! Against a separated one-electron diagonal, not the one the other tests
      !! use. With the plain model every state of these spaces lies within a few
      !! times 1e-4 of every other -- two of them nine digits apart -- and a
      !! diagonal preconditioner has nothing to tell the determinants apart
      !! with. Davidson then stalls at a residual it cannot reduce while the
      !! energies are already right to eight digits, which is a statement about
      !! the model and not about the solver. Separating the orbitals in energy
      !! puts the problem in the regime any real CI is in, where the gaps here
      !! run from 0.08 to 1.9.
      type(error_type), allocatable, intent(out) :: error

      call iterative_of([1, 3], 4, 2, 2, [2, 0], [4, 2], &
                        [-27.420851433945_dp, -25.535119017717_dp, -25.422516051785_dp], error)
      if (allocated(error)) return

      call iterative_of([1, 3, 5], 6, 3, 3, [2, 0, 0], [4, 4, 2], &
                        [-59.024917557510_dp, -57.103222181291_dp, -57.026760563957_dp], error)
      if (allocated(error)) return

      call iterative_of([1, 4], 7, 3, 3, [4, 0], [6, 2], &
                        [-71.029902648387_dp, -69.101862579285_dp, -69.026073765100_dp], error)
      if (allocated(error)) return

      call iterative_of([1, 3, 5], 6, 3, 1, [1, 0, 0], [4, 4, 2], &
                        [-41.547254882025_dp, -39.740658079124_dp, -39.547023100484_dp], error)
      if (allocated(error)) return

      call iterative_of([1, 4], 6, 2, 2, [0, 3], [6, 6], &
                        [-27.880210126288_dp, -27.766902778851_dp, -25.947416001524_dp], error)
      if (allocated(error)) return
   end subroutine test_iterative

   subroutine test_small_subspace(error)
      !! The fewest vectors a run short of memory solves with, and two, for the
      !! same state. Two are more products, or the limit is not passed on.
      type(error_type), allocatable, intent(out) :: error

      type(ormas_space_t) :: space
      type(error_t) :: err
      real(dp), allocatable :: h1e(:, :), eri(:, :, :, :)
      real(dp), allocatable :: energies(:), few(:), vectors(:, :), cramped(:, :)
      integer :: products, more, k

      call model_integrals(7, h1e, eri, dominant=.true.)
      call build_ormas_space([1, 4], 7, 3, 3, [4, 0], [6, 2], space, err)
      products = 0
      call ormas_solve(space, h1e, eri, 1, energies, vectors, err, products=products)
      do k = 1, 2
         more = 0
         call ormas_solve(space, h1e, eri, 1, few, cramped, err, &
                          davidson_control_t(max_subspace=merge(SUBSPACE_LEAST, 2, k == 1)), &
                          products=more)
         call check(error,.not. err%has_error(), err%get_message())
         if (allocated(error)) return
         call check(error, few(1), energies(1), thr=1.0e-10_dp)
         if (allocated(error)) return
         call check(error, abs(dot_product(vectors(:, 1), cramped(:, 1))), 1.0_dp, &
                    thr=1.0e-10_dp)
         if (allocated(error)) return
      end do
      call check(error, more > products, "the subspace was not held to two vectors")
   end subroutine test_small_subspace

   subroutine test_stays_even(error)
      !! A solve from a closed-shell determinant ends exactly even
      !!
      !! To the bit, not to a tolerance: what the product reads the parity off
      !! is a normalised correction, in which a rounding error of the vectors
      !! it is the difference of is large.
      type(error_type), allocatable, intent(out) :: error

      type(ormas_space_t) :: space
      type(error_t) :: err
      real(dp), allocatable :: h1e(:, :), eri(:, :, :, :), energies(:), vectors(:, :)
      integer :: ia, ib
      logical :: even

      call model_integrals(9, h1e, eri, dominant=.true.)
      call build_ormas_space([1, 4], 9, 6, 6, [5, 0], [6, 7], space, err)
      call ormas_solve(space, h1e, eri, 1, energies, vectors, err)
      call check(error,.not. err%has_error(), "the iterative solve failed")
      if (allocated(error)) return

      even = .true.
      do ia = 1, size(space%alpha_string_class)
         do ib = 1, ia
            if (.not. space%compatible(space%beta_string_class(ib), &
                                       space%alpha_string_class(ia))) cycle
            even = even .and. vectors(determinant_address(space, ia, ib), 1) == &
               vectors(determinant_address(space, ib, ia), 1)
         end do
      end do
      call check(error, even, "the eigenvector is even only to rounding")
   end subroutine test_stays_even

   subroutine test_noisy_parity(error)
      !! A guess that is an even eigenvector plus a little odd noise converges
      !!
      !! What the previous macro-iteration of an ORMAS-SCF hands over where its
      !! solve began at an open-shell determinant. A product that takes such a
      !! vector for an even one multiplies another vector than the one the solver
      !! keeps, and the residual stops at the energy times the noise.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: LAST = 3
      real(dp), parameter :: NOISE_SIZE(LAST) = [1.0e-13_dp, 3.0e-13_dp, 9.0e-13_dp]
      type(ormas_space_t) :: space
      type(error_t) :: err
      real(dp), allocatable :: h1e(:, :), eri(:, :, :, :), energies(:), vectors(:, :)
      real(dp), allocatable :: found(:), again(:, :), guess(:, :), noise(:)
      integer :: k

      call model_integrals(9, h1e, eri, dominant=.true.)
      call build_ormas_space([1, 4], 9, 6, 6, [5, 0], [6, 7], space, err)
      call ormas_solve(space, h1e, eri, 1, energies, vectors, err, &
                       davidson_control_t(tolerance=1.0e-11_dp))
      call check(error,.not. err%has_error(), "the solve from a determinant failed")
      if (allocated(error)) return
      call scrambled_vector(space, -1, noise)
      guess = vectors
      do k = 1, LAST
         guess(:, 1) = vectors(:, 1) + NOISE_SIZE(k)*noise
         call ormas_solve(space, h1e, eri, 1, found, again, err, &
                          davidson_control_t(tolerance=1.0e-11_dp), &
                          guess=guess)
         call check(error,.not. err%has_error(), "a nearly even guess stalled")
         if (allocated(error)) return
         call check(error, found(1), energies(1), thr=1.0e-10_dp, &
                    message="a nearly even guess found another state")
         if (allocated(error)) return
      end do
   end subroutine test_noisy_parity

   subroutine test_chained(error)
      !! Each solve started from the last one's vector, as an ORMAS-SCF does
      !!
      !! The first starts from a vector with no parity and converges on an even
      !! state, with whatever odd part its tolerance leaves. The Hamiltonian
      !! then moves a little at a time.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: STARTS = 6, STEPS = 4
      type(ormas_space_t) :: space
      type(error_t) :: err
      real(dp), allocatable :: h1e(:, :), eri(:, :, :, :), energies(:), vectors(:, :)
      real(dp), allocatable :: guess(:, :), next(:, :), rough(:), moved(:, :)
      integer :: start, step

      call model_integrals(9, h1e, eri, dominant=.true.)
      call build_ormas_space([1, 4], 9, 6, 6, [5, 0], [6, 7], space, err)
      call ormas_solve(space, h1e, eri, 1, energies, vectors, err, &
                       davidson_control_t(tolerance=1.0e-11_dp))
      call check(error,.not. err%has_error(), "the solve from a determinant failed")
      if (allocated(error)) return
      call scrambled_vector(space, 0, rough)
      do start = 1, STARTS
         guess = vectors
         guess(:, 1) = guess(:, 1) + 0.5_dp*10.0_dp**(-start)*rough
         moved = h1e
         do step = 1, STEPS
            call ormas_solve(space, moved, eri, 1, energies, next, err, &
                             davidson_control_t(tolerance=1.0e-11_dp), guess=guess)
            call check(error,.not. err%has_error(), "a solve from the last vector stalled")
            if (allocated(error)) return
            guess = next
            moved(1, 2) = moved(1, 2) + 1.0e-5_dp
            moved(2, 1) = moved(1, 2)
            moved(5, 7) = moved(5, 7) + 1.0e-5_dp
            moved(7, 5) = moved(5, 7)
         end do
      end do
   end subroutine test_chained

   subroutine densities_of(first_orbital, norb, na, nb, min_e, max_e, error)
      !! One partition: solve, take densities, rebuild the energy from them
      integer, intent(in) :: first_orbital(:), min_e(:), max_e(:)
      integer, intent(in) :: norb, na, nb
      type(error_type), allocatable, intent(inout) :: error

      type(ormas_space_t) :: space
      type(error_t) :: err
      real(dp), allocatable :: h1e(:, :), eri(:, :, :, :)
      real(dp), allocatable :: energies(:), vectors(:, :)
      real(dp), allocatable :: dm1(:, :), dm2(:, :, :, :)
      real(dp) :: electrons
      integer :: p

      call model_integrals(norb, h1e, eri, dominant=.true.)
      call build_ormas_space(first_orbital, norb, na, nb, min_e, max_e, space, err)
      call ormas_solve(space, h1e, eri, 1, energies, vectors, err)
      call ormas_density_matrices(space, vectors(:, 1), dm1, dm2, err, &
                                  max_columns=1_int64)
      call check(error,.not. err%has_error(), "building the densities failed")
      if (allocated(error)) return

      ! The electron count, which a wrong intermediate would usually still get
      ! right -- worth asserting, and worth not stopping at.
      electrons = 0.0_dp
      do p = 1, norb
         electrons = electrons + dm1(p, p)
      end do
      call check(error, electrons, real(na + nb, dp), thr=1.0e-10_dp, &
                 message="the one-particle density does not hold the electrons")
      if (allocated(error)) return

      ! The energy, which it would not. Reached by arithmetic that shares
      ! nothing with the eigensolver: a contraction of two density matrices
      ! against the integrals, against a Davidson eigenvalue.
      call check(error, rdm_energy(h1e, eri, dm1, dm2), energies(1), thr=1.0e-9_dp, &
                 message="the densities do not rebuild the CI energy")
      if (allocated(error)) return

      call space%destroy()
   end subroutine densities_of

   subroutine test_densities(error)
      !! The density matrices, by the one check that catches everything
      !!
      !! Contracting them back against the integrals has to give the energy the
      !! CI already found. The two numbers are reached by completely different
      !! arithmetic, so a transposed index, a factor of two, or an intermediate
      !! summed over the space instead of its closure will not survive it --
      !! while every trace identity would still hold in all three cases.
      !!
      !! That last one is the reason this test is here rather than left to a
      !! trace. The two-particle matrix is an inner product of two
      !! intermediates, both of which have weight outside the space; restricting
      !! the sum to the space loses those products quietly and leaves densities
      !! that look entirely healthy.
      type(error_type), allocatable, intent(out) :: error

      call densities_of([1, 3], 4, 2, 2, [2, 0], [4, 2], error)
      if (allocated(error)) return

      call densities_of([1, 3, 5], 6, 3, 3, [2, 0, 0], [4, 4, 2], error)
      if (allocated(error)) return

      call densities_of([1, 4], 7, 3, 3, [4, 0], [6, 2], error)
      if (allocated(error)) return

      call densities_of([1, 3, 5], 6, 3, 1, [1, 0, 0], [4, 4, 2], error)
      if (allocated(error)) return

      call densities_of([1, 4], 6, 2, 2, [0, 3], [6, 6], error)
      if (allocated(error)) return

      ! And against the complete-space densities where the two must agree.
      call densities_against_cas(error)
   end subroutine test_densities

   subroutine test_transition(error)
      !! The densities between two vectors, against those of their sum and
      !! difference
      !!
      !! `<c|..|x> + <x|..|c>` is half of what the densities of `c + x` and
      !! `c - x` differ by, which is how it was built before it had a route of
      !! its own. Three spaces: two spins alike with both vectors even, where
      !! half of each is worked over; the same with an uneven one; and unequal
      !! counts.
      type(error_type), allocatable, intent(out) :: error

      call transition_of(3, .true., error)
      if (allocated(error)) return
      call transition_of(3, .false., error)
      if (allocated(error)) return
      call transition_of(2, .false., error)
   end subroutine test_transition

   subroutine transition_of(n_beta, even, error)
      !! `test_transition` for one count of beta electrons
      integer, intent(in) :: n_beta
      logical, intent(in) :: even
      type(error_type), allocatable, intent(out) :: error

      type(ormas_space_t) :: space
      type(error_t) :: err
      real(dp), allocatable :: c(:), x(:), dm1(:, :), dm2(:, :, :, :)
      real(dp), allocatable :: up1(:, :), up2(:, :, :, :), down1(:, :), down2(:, :, :, :)

      call build_ormas_space([1, 3, 5], 6, 3, n_beta, [2, 0, 0], [4, 4, 2], space, err)
      call two_vectors(space, even, c, x)
      call ormas_transition_densities(space, c, x, dm1, dm2, err)
      call ormas_density_matrices(space, c + x, up1, up2, err)
      call ormas_density_matrices(space, c - x, down1, down2, err)
      call check(error,.not. err%has_error(), "the densities should be built")
      if (allocated(error)) return
      call check(error, maxval(abs(dm1 - 0.5_dp*(up1 - down1))), 0.0_dp, thr=1.0e-11_dp, &
                 more="one particle, against the sum and the difference")
      if (allocated(error)) return
      call check(error, maxval(abs(dm2 - 0.5_dp*(up2 - down2))), 0.0_dp, thr=1.0e-11_dp, &
                 more="two particles, against the sum and the difference")
      call space%destroy()
   end subroutine transition_of

   subroutine two_vectors(space, even, c, x)
      !! Two generic vectors, even under exchanging the spins if asked
      type(ormas_space_t), intent(in) :: space
      logical, intent(in) :: even
      real(dp), allocatable, intent(out) :: c(:), x(:)

      integer :: i

      allocate (c(space%n_determinants), x(space%n_determinants))
      do i = 1, size(c)
         c(i) = sin(real(i, dp))
         x(i) = cos(1.7_dp*real(i, dp))
      end do
      if (even) then
         call average_exchange(space, c)
         call average_exchange(space, x)
      end if
      c = c/norm2(c)
      x = x/norm2(x)
   end subroutine two_vectors

   subroutine test_one_electron(error)
      !! A one-electron operator on a restricted vector, and its elements
      !! between two
      !!
      !! A symmetric one against the CI product of the same integrals with no
      !! repulsion. For any other, `<x|m|c>` contracted from the elements and
      !! from the image, and the transpose of the elements with the vectors
      !! exchanged.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: NORB = 6
      type(ormas_space_t) :: space
      type(ormas_closure_t) :: closure
      type(link_table_t) :: alpha_table, beta_table
      type(ormas_plan_t) :: plan
      type(error_t) :: err
      integer(int64), allocatable :: alpha(:), beta(:)
      real(dp), allocatable :: c(:), x(:), image(:), expected(:), folded(:, :)
      real(dp) :: matrix(NORB, NORB), eri(NORB, NORB, NORB, NORB), elements(NORB, NORB)
      real(dp) :: turned(NORB, NORB)
      integer :: p, q

      call build_ormas_space([1, 3, 5], NORB, 3, 2, [2, 0, 0], [4, 4, 2], space, err)
      call two_vectors(space, .false., c, x)
      call ormas_strings(space, alpha, beta, err)
      call build_ormas_closure(space, closure, err)
      call build_ormas_links(space, alpha, .true., alpha_table, err)
      call build_ormas_links(space, beta, .false., beta_table, err)
      do q = 1, NORB
         do p = 1, NORB
            matrix(p, q) = 1.0_dp/real(p + q, dp)
         end do
      end do
      eri = 0.0_dp
      call absorb_one_electron(matrix, eri, 5, folded, err)
      call plan_ormas_product(space, alpha_table, beta_table, plan, err, folded)
      call check(error,.not. err%has_error() .and. plan%usable, "the product should be planned")
      if (allocated(error)) return
      allocate (image(size(c)), expected(size(c)))
      call ormas_product(space, closure, plan, c, expected)
      call ormas_one_electron(space, alpha_table, beta_table, matrix, c, image)
      call check(error, maxval(abs(image - expected)), 0.0_dp, thr=1.0e-12_dp, &
                 more="a symmetric operator against the CI product")
      if (allocated(error)) return

      do q = 1, NORB
         do p = 1, NORB
            matrix(p, q) = sin(real(p + 7*q, dp))
         end do
      end do
      call ormas_one_electron(space, alpha_table, beta_table, matrix, c, image)
      call ormas_one_electron_overlaps(space, alpha_table, beta_table, x, c, elements)
      call check(error, sum(matrix*elements), dot_product(x, image), thr=1.0e-12_dp, &
                 more="the elements against the image")
      if (allocated(error)) return
      call ormas_one_electron_overlaps(space, alpha_table, beta_table, c, x, turned)
      call check(error, maxval(abs(elements - transpose(turned))), 0.0_dp, thr=1.0e-12_dp, &
                 more="the elements with the vectors exchanged")
      call space%destroy()
      call closure%destroy()
   end subroutine test_one_electron

   subroutine densities_against_cas(error)
      !! With windows that restrict nothing, `mqc_rdm`'s answer, element by
      !! element
      type(error_type), allocatable, intent(inout) :: error

      integer, parameter :: NORB = 4, NA = 2, NB = 2
      type(ormas_space_t) :: space
      type(error_t) :: err
      type(link_table_t) :: alpha_table, beta_table
      real(dp), allocatable :: h1e(:, :), eri(:, :, :, :)
      real(dp), allocatable :: energies(:), vectors(:, :)
      real(dp), allocatable :: dm1(:, :), dm2(:, :, :, :)
      real(dp), allocatable :: ref1(:, :), ref2(:, :, :, :), square(:, :)
      integer :: p, q, r, s

      call model_integrals(NORB, h1e, eri, dominant=.true.)
      call build_ormas_space([1], NORB, NA, NB, [NA + NB], [NA + NB], space, err)
      call ormas_solve(space, h1e, eri, 1, energies, vectors, err)
      call ormas_density_matrices(space, vectors(:, 1), dm1, dm2, err)
      call check(error,.not. err%has_error(), "the restricted densities failed")
      if (allocated(error)) return

      call build_link_table(NORB, NA, alpha_table, err)
      call build_link_table(NORB, NB, beta_table, err)
      allocate (square(alpha_table%n_strings, beta_table%n_strings))
      square = reshape(vectors(:, 1), [alpha_table%n_strings, beta_table%n_strings])
      call active_space_rdms(square, alpha_table, beta_table, ref1, ref2, err)
      call check(error,.not. err%has_error(), "the complete-space densities failed")
      if (allocated(error)) return

      do q = 1, NORB
         do p = 1, NORB
            call check(error, dm1(p, q), ref1(p, q), thr=1.0e-10_dp, &
                       message="the one-particle densities differ")
            if (allocated(error)) return
         end do
      end do
      do s = 1, NORB
         do r = 1, NORB
            do q = 1, NORB
               do p = 1, NORB
                  call check(error, dm2(p, q, r, s), ref2(p, q, r, s), thr=1.0e-10_dp, &
                             message="the two-particle densities differ")
                  if (allocated(error)) return
               end do
            end do
         end do
      end do

      deallocate (square)
      call space%destroy()
      call alpha_table%destroy()
      call beta_table%destroy()
   end subroutine densities_against_cas

   subroutine closed_of(first_orbital, norb, na, nb, min_e, max_e, error)
      !! One partition with closed subspaces, against the complete space
      !!
      !! The energies against the dense embedded Hamiltonian and the densities
      !! of a vector with no structure against the complete space's, neither of
      !! which knows that a subspace can be taken out.
      integer, intent(in) :: first_orbital(:), min_e(:), max_e(:)
      integer, intent(in) :: norb, na, nb
      type(error_type), allocatable, intent(inout) :: error

      integer, parameter :: NROOTS = 2
      type(ormas_space_t) :: space
      type(error_t) :: err
      type(link_table_t) :: alpha_table, beta_table
      integer(int64), allocatable :: alpha(:), beta(:)
      integer, allocatable :: in_alpha(:), in_beta(:)
      real(dp), allocatable :: h1e(:, :), eri(:, :, :, :), folded(:, :), square(:, :)
      real(dp), allocatable :: dense(:), energies(:), vectors(:, :), ci(:)
      real(dp), allocatable :: dm1(:, :), dm2(:, :, :, :), ref1(:, :), ref2(:, :, :, :)
      integer :: d

      call model_integrals(norb, h1e, eri, dominant=.true.)
      call absorb_one_electron(h1e, eri, na + nb, folded, err)
      call build_link_table(norb, na, alpha_table, err)
      call build_link_table(norb, nb, beta_table, err)
      call build_ormas_space(first_orbital, norb, na, nb, min_e, max_e, space, err)
      call ormas_strings(space, alpha, beta, err)
      call full_space_index(space, alpha, beta, in_alpha, in_beta)
      call ormas_lowest(space, folded, alpha_table, beta_table, in_alpha, in_beta, &
                        NROOTS, dense, err)
      call ormas_solve(space, h1e, eri, NROOTS, energies, vectors, err)
      call check(error,.not. err%has_error(), "a solve failed: "//err%get_message())
      if (allocated(error)) return
      call check(error, maxval(abs(energies - dense)) < 1.0e-9_dp, &
                 "a closed subspace changed the energies")
      if (allocated(error)) return

      ! The vector itself, signs included: its own densities, by the route that
      ! does not reduce, have to give the energy.
      call scatter_restricted_ci(space, vectors(:, 1), square, err)
      call active_space_rdms(square, alpha_table, beta_table, ref1, ref2, err)
      call check(error,.not. err%has_error(), "the complete-space densities failed")
      if (allocated(error)) return
      call check(error, rdm_energy(h1e, eri, ref1, ref2), dense(1), thr=1.0e-9_dp, &
                 message="the vector is not the state its energy belongs to")
      if (allocated(error)) return

      allocate (ci(space%n_determinants))
      do d = 1, size(ci)
         ci(d) = sin(3.0_dp*real(d, dp))
      end do
      ci = ci/sqrt(sum(ci**2))
      call scatter_restricted_ci(space, ci, square, err)
      call active_space_rdms(square, alpha_table, beta_table, ref1, ref2, err)
      call ormas_density_matrices(space, ci, dm1, dm2, err)
      call check(error,.not. err%has_error(), "the densities failed")
      if (allocated(error)) return
      call check(error, maxval(abs(dm1 - ref1)) < 1.0e-12_dp, &
                 "the one-particle density is not the complete space's")
      if (allocated(error)) return
      call check(error, maxval(abs(dm2 - ref2)) < 1.0e-12_dp, &
                 "the two-particle density is not the complete space's")
   end subroutine closed_of

   subroutine test_closed(error)
      !! A subspace held full or empty is taken out and put back exactly
      !!
      !! A full subspace of an odd number of orbitals between two open ones is
      !! the case that needs a sign: moving its operators past an odd number of
      !! electrons changes it, and how many there are differs from one class to
      !! the next.
      type(error_type), allocatable, intent(out) :: error

      ! Full first, the shape frozen lone pairs have.
      call closed_of([1, 3], 6, 4, 4, [4, 4], [4, 4], error)
      if (allocated(error)) return
      ! Full, odd, between two open subspaces that exchange electrons.
      call closed_of([1, 3, 4], 6, 3, 3, [1, 2, 1], [3, 2, 3], error)
      if (allocated(error)) return
      ! The same with unequal spins, and an empty subspace at the end.
      call closed_of([1, 3, 4, 7], 7, 3, 2, [1, 2, 0, 0], [3, 2, 2, 0], error)
      if (allocated(error)) return
      ! Two full ones, one odd and one even.
      call closed_of([1, 2, 3, 5], 7, 5, 5, [0, 2, 4, 2], [2, 2, 4, 4], error)
   end subroutine test_closed

   subroutine block_rotation(first_orbital, norb, rotation)
      !! An orthogonal matrix that mixes orbitals only within a subspace
      integer, intent(in) :: first_orbital(:), norb
      real(dp), allocatable, intent(out) :: rotation(:, :)

      real(dp) :: column(norb), angle
      integer :: k, last, p, q

      allocate (rotation(norb, norb))
      rotation = 0.0_dp
      do p = 1, norb
         rotation(p, p) = 1.0_dp
      end do
      do k = 1, size(first_orbital)
         last = norb
         if (k < size(first_orbital)) last = first_orbital(k + 1) - 1
         do p = first_orbital(k), last
            do q = p + 1, last
               angle = 0.4_dp*real(p, dp) + 0.7_dp*real(q, dp)
               column = rotation(:, p)
               rotation(:, p) = cos(angle)*column + sin(angle)*rotation(:, q)
               rotation(:, q) = -sin(angle)*column + cos(angle)*rotation(:, q)
            end do
         end do
      end do
   end subroutine block_rotation

   subroutine contained_of(first_orbital, norb, na, nb, min_e, max_e, error)
      !! One partition: rotated in its own space and in the complete one
      integer, intent(in) :: first_orbital(:), min_e(:), max_e(:)
      integer, intent(in) :: norb, na, nb
      type(error_type), allocatable, intent(inout) :: error

      type(ormas_space_t) :: space
      type(error_t) :: err
      real(dp), allocatable :: rotation(:, :), m_alpha(:, :), m_beta(:, :)
      real(dp), allocatable :: ci(:), turned(:), square(:, :), expected(:, :), got(:, :)
      integer :: d

      call build_ormas_space(first_orbital, norb, na, nb, min_e, max_e, space, err)
      call block_rotation(first_orbital, norb, rotation)
      allocate (ci(space%n_determinants))
      do d = 1, size(ci)
         ci(d) = sin(5.0_dp*real(d, dp))
      end do

      call transform_restricted_ci(space, rotation, ci, turned, err)
      call scatter_restricted_ci(space, turned, got, err)
      call scatter_restricted_ci(space, ci, square, err)
      call string_rotation_matrix(rotation, na, m_alpha, err)
      call string_rotation_matrix(rotation, nb, m_beta, err)
      call transform_ci_vector(m_alpha, m_beta, square, expected, err)
      call check(error,.not. err%has_error(), "a rotation failed: "//err%get_message())
      if (allocated(error)) return
      call check(error, maxval(abs(got - expected)) < 1.0e-12_dp, &
                 "the vector rotated in its own space is not the one rotated in "// &
                 "the complete space")
   end subroutine contained_of

   subroutine test_contained_rotation(error)
      !! A rotation that mixes no two subspaces, by per-subspace minors
      !!
      !! Against the expansion over the complete space, element by element,
      !! which also says that nothing left the restricted one. And a rotation
      !! that does mix them is refused rather than truncated.
      type(error_type), allocatable, intent(out) :: error

      type(ormas_space_t) :: space
      type(error_t) :: err
      real(dp), allocatable :: rotation(:, :), ci(:), turned(:)

      call contained_of([1, 3], 4, 2, 2, [2, 0], [4, 2], error)
      if (allocated(error)) return
      call contained_of([1, 3, 6], 8, 4, 3, [2, 2, 0], [4, 5, 2], error)
      if (allocated(error)) return
      call contained_of([1, 4], 7, 5, 5, [6, 4], [6, 4], error)
      if (allocated(error)) return
      call contained_of([1], 5, 3, 2, [5], [5], error)
      if (allocated(error)) return

      call build_ormas_space([1, 3], 4, 2, 2, [2, 0], [4, 2], space, err)
      call block_rotation([1], 4, rotation)
      allocate (ci(space%n_determinants))
      ci = 1.0_dp
      call check(error,.not. rotation_stays_within(space%first_orbital, rotation), &
                 "a rotation of all four orbitals was taken to respect the subspaces")
      if (allocated(error)) return
      call transform_restricted_ci(space, rotation, ci, turned, err)
      call check(error, err%has_error(), "a rotation out of the space was accepted")
   end subroutine test_contained_rotation

   subroutine test_partner(error)
      !! The response of a state degenerate with another of its spin
      !!
      !! Three electrons that do not interact, the odd one in either of two
      !! orbitals of one energy, and a change that couples the two by next to
      !! nothing beside what it does to the rest. `H - E` is zero on the partner,
      !! so the equations had no solution: the first singlet of O2, whose two
      !! components rounding couples, ended one optimisation in five on
      !! curvatures that are not there. Coupled by more, the pair splits, and
      !! that is counted as no response.
      type(error_type), allocatable, intent(out) :: error

      type(ormas_space_t) :: space
      type(ormas_response_t) :: response
      type(error_t) :: err
      real(dp) :: h1e(5, 5), eri(5, 5, 5, 5), dh(5, 5)
      real(dp), allocatable :: energies(:), vectors(:, :), dm1(:, :), dm2(:, :, :, :)
      real(dp), allocatable :: ddm1(:, :), ddm2(:, :, :, :), alone(:, :)
      integer :: p, q
      real(dp), parameter :: LEVEL(5) = [-3.0_dp, -1.0_dp, -1.0_dp, 0.5_dp, 1.0_dp]

      h1e = 0.0_dp
      eri = 0.0_dp
      do p = 1, 5
         h1e(p, p) = LEVEL(p)
         do q = 1, 5
            dh(p, q) = 0.1_dp/real(p + q, dp)
         end do
      end do
      ! The second orbital a little lower, to have the one determinant.
      h1e(2, 2) = LEVEL(2) - 0.1_dp
      call build_ormas_space([1, 2], 5, 2, 1, [1, 1], [2, 2], space, err)
      call ormas_solve(space, h1e, eri, 1, energies, vectors, err, &
                       davidson_control_t(tolerance=1.0e-13_dp))
      call ormas_density_matrices(space, vectors(:, 1), dm1, dm2, err)
      h1e(2, 2) = LEVEL(2)
      call response%prepare(space, h1e, eri, vectors(:, 1), dm1, err)
      call check(error,.not. err%has_error(), "the state should be there")
      if (allocated(error)) return

      dh(2, 3) = 0.0_dp
      dh(3, 2) = 0.0_dp
      call response%respond(dh, eri, alone, ddm2, err, tolerance=1.0e-10_dp)
      call check(error, response%unsolved, 0, "uncoupled, the partner does not matter")
      if (allocated(error)) return

      dh(2, 3) = 1.0e-7_dp
      dh(3, 2) = 1.0e-7_dp
      call response%respond(dh, eri, ddm1, ddm2, err, tolerance=1.0e-10_dp)
      call check(error,.not. err%has_error(), "the response should run")
      if (allocated(error)) return
      call check(error, response%n_partners, 1, "the degenerate state was not found")
      if (allocated(error)) return
      call check(error, response%unsolved, 0, "and without it the response is solved")
      if (allocated(error)) return
      call check(error, maxval(abs(ddm1 - alone)), 0.0_dp, thr=1.0e-6_dp, &
                 more="and is what it was")
      if (allocated(error)) return

      ! The same with the two apart by what rounding leaves, where the equations
      ! have a solution and it is a hundred thousand long.
      h1e(3, 3) = LEVEL(3) + 1.0e-12_dp
      call response%prepare(space, h1e, eri, vectors(:, 1), dm1, err)
      call response%respond(dh, eri, ddm1, ddm2, err, tolerance=1.0e-10_dp)
      call check(error, response%n_partners, 1, "the nearly degenerate state was not found")
      if (allocated(error)) return
      call check(error, maxval(abs(ddm1 - alone)), 0.0_dp, thr=1.0e-6_dp, &
                 more="and the response is what it was")
      if (allocated(error)) return

      dh(2, 3) = 1.0e-2_dp
      dh(3, 2) = 1.0e-2_dp
      call response%respond(dh, eri, ddm1, ddm2, err)
      call check(error, response%unsolved, 1, "a pair that splits has no curvature to give")
      call response%destroy()
      call space%destroy()
   end subroutine test_partner

   subroutine test_null_response(error)
      !! A change of the Hamiltonian the state is an eigenvector of
      !!
      !! The electron count, and the Hamiltonian itself. What is left of `V c`
      !! beside the state is then rounding, much of it along the state, where
      !! `H - E` is zero. The solve ran two hundred cycles on that and was
      !! counted as failed, and in water it once gave a curvature of -1e14.
      type(error_type), allocatable, intent(out) :: error

      type(ormas_space_t) :: space
      type(ormas_response_t) :: response
      type(error_t) :: err
      real(dp), allocatable :: h1e(:, :), eri(:, :, :, :), dh(:, :), deri(:, :, :, :)
      real(dp), allocatable :: energies(:), vectors(:, :), dm1(:, :), dm2(:, :, :, :)
      real(dp), allocatable :: ddm1(:, :), ddm2(:, :, :, :)
      integer :: p
      integer, parameter :: NORB = 7

      call model_integrals(NORB, h1e, eri, dominant=.true.)
      call build_ormas_space([1, 3], NORB, 4, 3, [3, 0], [4, 4], space, err)
      call ormas_solve(space, h1e, eri, 1, energies, vectors, err, &
                       davidson_control_t(tolerance=1.0e-11_dp))
      call ormas_density_matrices(space, vectors(:, 1), dm1, dm2, err)
      call response%prepare(space, h1e, eri, vectors(:, 1), dm1, err)
      allocate (dh(NORB, NORB), deri(NORB, NORB, NORB, NORB))
      dh = 0.0_dp
      deri = 0.0_dp
      do p = 1, NORB
         dh(p, p) = 1.0_dp
      end do
      call response%respond(dh, deri, ddm1, ddm2, err)
      call check(error,.not. err%has_error(), "the response should run")
      if (allocated(error)) return
      call check(error, response%unsolved, 0, "no response was counted as a failed one")
      if (allocated(error)) return
      call check(error, response%products, 1, "and it takes the product that finds it")
      if (allocated(error)) return
      call check(error, maxval(abs(ddm2)), 0.0_dp, thr=1.0e-14_dp, &
                 more="counting the electrons moves nothing")
      if (allocated(error)) return

      call response%respond(h1e, eri, ddm1, ddm2, err)
      call check(error, response%unsolved, 0, "what the CI's own residual leaves is solved for")
      if (allocated(error)) return
      call check(error, maxval(abs(ddm2)) < 1.0e-8_dp, "and is as small as it")
      call response%destroy()
      call space%destroy()
   end subroutine test_null_response

   subroutine test_unsolved_response(error)
      !! A CI response that did not converge is known not to have
      !!
      !! Three ways through the solve: to its tolerance; to a tolerance nothing
      !! reaches, which ends at the limit of cycles; and about a state that is
      !! not the lowest, where the equations are indefinite and conjugate
      !! gradients stop at the first direction that goes down. The last used to
      !! return no response at all and say nothing, which is the orbital
      !! Hessian at fixed CI under another name.
      type(error_type), allocatable, intent(out) :: error

      type(ormas_space_t) :: space
      type(ormas_response_t) :: response
      type(error_t) :: err
      real(dp), allocatable :: h1e(:, :), eri(:, :, :, :), dh(:, :), deri(:, :, :, :)
      real(dp), allocatable :: energies(:), vectors(:, :), dm1(:, :), dm2(:, :, :, :)
      real(dp), allocatable :: ddm1(:, :), ddm2(:, :, :, :)
      integer :: p, q
      integer, parameter :: NORB = 6

      call model_integrals(NORB, h1e, eri, dominant=.true.)
      call build_ormas_space([1, 3], NORB, 3, 3, [3, 0], [4, 3], space, err)
      call ormas_solve(space, h1e, eri, 4, energies, vectors, err, &
                       davidson_control_t(tolerance=1.0e-11_dp))
      call check(error,.not. err%has_error(), "the states should converge: "// &
                 err%get_message())
      if (allocated(error)) return

      ! A one-electron perturbation that mixes everything.
      allocate (dh(NORB, NORB), deri(NORB, NORB, NORB, NORB))
      deri = 0.0_dp
      do q = 1, NORB
         do p = 1, NORB
            dh(p, q) = 1.0_dp/real(p + q, dp)
         end do
      end do

      call ormas_density_matrices(space, vectors(:, 1), dm1, dm2, err)
      call response%prepare(space, h1e, eri, vectors(:, 1), dm1, err)
      call response%respond(dh, deri, ddm1, ddm2, err)
      call check(error,.not. err%has_error(), "the response should run")
      if (allocated(error)) return
      call check(error, response%unsolved, 0, "the lowest state's response is solved")
      if (allocated(error)) return
      call check(error, maxval(abs(ddm1)) > 1.0e-3_dp, "and is not nothing")
      if (allocated(error)) return

      call response%respond(dh, deri, ddm1, ddm2, err, tolerance=1.0e-30_dp)
      call check(error, response%unsolved, 1, &
                 "a response that ran out of cycles was taken for a solved one")
      if (allocated(error)) return

      deallocate (dm1, dm2)
      call ormas_density_matrices(space, vectors(:, 4), dm1, dm2, err)
      call response%prepare(space, h1e, eri, vectors(:, 4), dm1, err)
      call check(error, response%unsolved, 0, "a new state starts a new count")
      if (allocated(error)) return
      call response%respond(dh, deri, ddm1, ddm2, err)
      call check(error,.not. err%has_error(), "the excited state's response should run")
      if (allocated(error)) return
      call check(error, response%unsolved, 1, &
                 "a response about a state with others below it was taken for a solved one")
      call response%destroy()
      call space%destroy()
   end subroutine test_unsolved_response

   subroutine test_refusals(error)
      !! Integrals that do not span the partition are refused
      type(error_type), allocatable, intent(out) :: error

      type(ormas_space_t) :: space
      type(error_t) :: err
      integer(int64), allocatable :: alpha(:), beta(:)
      real(dp), allocatable :: h1e(:, :), eri(:, :, :, :), diagonal(:)

      call model_integrals(5, h1e, eri)
      call build_ormas_space([1, 3], 4, 2, 2, [2, 0], [4, 2], space, err)
      call ormas_strings(space, alpha, beta, err)
      call ormas_diagonal(space, alpha, beta, h1e, eri, diagonal, err)
      call check(error, err%has_error(), "integrals of the wrong size were accepted")
      if (allocated(error)) return

      call space%destroy()
   end subroutine test_refusals

end module test_mqc_ormas_ci

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_ormas_ci, only: collect_mqc_ormas_ci_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_ormas_ci", collect_mqc_ormas_ci_tests)]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if
end program tester
