module test_mqc_mbe
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use mqc_mbe, only: compute_mbe, collect_unconverged, score_unconverged
   use mqc_result_types, only: SCF_CONVERGED, SCF_NOT_CONVERGED, SCF_UNKNOWN
   use mqc_result_types, only: calculation_result_t, mbe_result_t, N_CORRELATION_PARTS
   use mqc_frag_utils, only: apply_reference_closure, generate_fragment_list, &
                             create_monomer_list, get_nfrags, binomial
   use mqc_combinatorics, only: COUNTERPOISE_VMFC
   use pic_types, only: dp, int64
   use mqc_physical_fragment, only: system_geometry_t
   implicit none
   private
   public :: collect_mqc_mbe_tests

contains

   !! Collect all exported unit tests
   subroutine collect_mqc_mbe_tests(testsuite)
      !! Collection of tests
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("mbe_monomers_only", test_mbe_monomers_only), &
                  new_unittest("interaction_energy_matches_full_expansion", test_interaction_energy), &
                  new_unittest("vmfc_dipole_excludes_ghosted_rows", test_vmfc_dipole), &
                  new_unittest("vmfc3_is_valiron_mayer", test_vmfc3), &
                  new_unittest("mbe_simple_dimer", test_mbe_simple_dimer), &
                  new_unittest("mbe_sorted_order", test_mbe_sorted_order), &
                  new_unittest("mbe_reverse_order", test_mbe_reverse_order), &
                  new_unittest("mbe_random_order", test_mbe_random_order), &
                  new_unittest("unconverged_carry_their_monomers", test_unconverged_carry_their_monomers), &
                  new_unittest("unconverged_ignores_silent_methods", test_unconverged_ignores_silent_methods), &
                  new_unittest("converged_run_says_so", test_converged_run_says_so), &
                  new_unittest("failures_name_their_culprit", test_failures_name_their_culprit), &
                  new_unittest("correlation_expands_on_its_own", test_correlation_split), &
                  new_unittest("scf_only_run_has_no_split", test_no_correlation_no_split), &
                  new_unittest("checkpointed_term_withholds_split", test_checkpoint_withholds_split), &
                  new_unittest("mp2_spin_parts_add_up_by_level", test_mp2_parts), &
                  new_unittest("cc_triples_expand_on_their_own", test_cc_parts), &
                  new_unittest("shieldings_expand_atom_by_atom", test_shielding_assembly), &
                  new_unittest("raman_derivatives_expand_like_dipole_ones", test_raman_assembly), &
                  new_unittest("bond_orders_expand_pair_by_pair", test_pair_property_assembly) &
                  ]
   end subroutine collect_mqc_mbe_tests

   subroutine three_body_terms(polymers, results)
      !! Three monomers, their three pairs and the trimer, in size order, with
      !! an SCF part and an SCS-scaled MP2 part that are neither additive nor
      !! proportional to each other, so a split that mixed them would show
      integer, allocatable, intent(out) :: polymers(:, :)
      type(calculation_result_t), allocatable, intent(out) :: results(:)

      integer :: i

      allocate (polymers(7, 3), results(7))
      polymers = 0
      polymers(1, 1) = 1
      polymers(2, 1) = 2
      polymers(3, 1) = 3
      polymers(4, 1:2) = [1, 2]
      polymers(5, 1:2) = [1, 3]
      polymers(6, 1:2) = [2, 3]
      polymers(7, 1:3) = [1, 2, 3]
      do i = 1, 7
         results(i)%has_energy = .true.
         results(i)%energy%scf = -76.0_dp*count(polymers(i, :) > 0) - 0.002_dp*real(i, dp)**2
         results(i)%energy%mp2%ss = -0.05_dp*count(polymers(i, :) > 0) - 0.0007_dp*real(i, dp)
         results(i)%energy%mp2%os = -0.15_dp*count(polymers(i, :) > 0) - 0.0003_dp*real(i, dp)**3
         results(i)%energy%mp2%ss_scale = 1.0_dp/3.0_dp
         results(i)%energy%mp2%os_scale = 1.2_dp
      end do
   end subroutine three_body_terms

   subroutine test_correlation_split(error)
      !! The correlation part of each level is the expansion of the terms'
      !! correlation energies alone, and the SCF part is the expansion of their
      !! SCF energies alone
      !!
      !! Checked against two independent expansions of the same terms, one
      !! holding only the SCF energies and one only the scaled correlation, so
      !! what is tested is that the split is the expansion of each part rather
      !! than any particular arithmetic.
      type(error_type), allocatable, intent(out) :: error

      type(calculation_result_t), allocatable :: results(:), scf_only(:), corr_only(:)
      type(mbe_result_t) :: mbe_result, scf_mbe, corr_mbe
      integer, allocatable :: polymers(:, :)
      integer :: i
      real(dp) :: e1, e2, e3, e12, e13, e23, e123, three_body

      call three_body_terms(polymers, results)
      call compute_mbe(polymers, 7_int64, 3, results, mbe_result)

      call check(error, mbe_result%has_correlation, &
                 "an MP2 expansion did not report its correlation part")
      if (allocated(error)) return
      call check(error, size(mbe_result%correlation_by_level), 3, &
                 "the correlation breakdown is not one entry per level")
      if (allocated(error)) return

      allocate (scf_only(7), corr_only(7))
      do i = 1, 7
         scf_only(i)%has_energy = .true.
         scf_only(i)%energy%scf = results(i)%energy%scf
         corr_only(i)%has_energy = .true.
         corr_only(i)%energy%scf = results(i)%energy%mp2%total()
      end do
      call compute_mbe(polymers, 7_int64, 3, scf_only, scf_mbe)
      call compute_mbe(polymers, 7_int64, 3, corr_only, corr_mbe)

      call check(error, mbe_result%correlation_energy, corr_mbe%total_energy, thr=1.0e-12_dp, &
                 message="the correlation part is not the expansion of the correlation energies")
      if (allocated(error)) return
      call check(error, mbe_result%total_energy - mbe_result%correlation_energy, &
                 scf_mbe%total_energy, thr=1.0e-12_dp, &
                 message="total minus correlation is not the expansion of the SCF energies")
      if (allocated(error)) return

      ! The three-body correlation term written out, so the level a value
      ! lands in is checked as well as the sum.
      e1 = results(1)%energy%mp2%total()
      e2 = results(2)%energy%mp2%total()
      e3 = results(3)%energy%mp2%total()
      e12 = results(4)%energy%mp2%total()
      e13 = results(5)%energy%mp2%total()
      e23 = results(6)%energy%mp2%total()
      e123 = results(7)%energy%mp2%total()
      three_body = e123 - e12 - e13 - e23 + e1 + e2 + e3
      call check(error, mbe_result%correlation_by_level(1), e1 + e2 + e3, thr=1.0e-12_dp, &
                 message="the one-body correlation is not the monomers' sum")
      if (allocated(error)) return
      call check(error, mbe_result%correlation_by_level(2), &
                 (e12 - e1 - e2) + (e13 - e1 - e3) + (e23 - e2 - e3), thr=1.0e-12_dp, &
                 message="the two-body correlation is not the pair increments' sum")
      if (allocated(error)) return
      call check(error, mbe_result%correlation_by_level(3), three_body, thr=1.0e-12_dp, &
                 message="the three-body correlation is not the trimer increment")
   end subroutine test_correlation_split

   subroutine test_no_correlation_no_split(error)
      !! An expansion with no correlation energy anywhere reports no split
      type(error_type), allocatable, intent(out) :: error

      type(calculation_result_t), allocatable :: results(:)
      type(mbe_result_t) :: mbe_result
      integer, allocatable :: polymers(:, :)
      integer :: i

      call three_body_terms(polymers, results)
      do i = 1, 7
         call results(i)%energy%mp2%reset()
      end do
      call compute_mbe(polymers, 7_int64, 3, results, mbe_result)

      call check(error,.not. mbe_result%has_correlation, &
                 "a Hartree-Fock expansion reported a correlation part")
      if (allocated(error)) return
      call check(error,.not. allocated(mbe_result%correlation_by_level), &
                 "a Hartree-Fock expansion allocated a correlation breakdown")
   end subroutine test_no_correlation_no_split

   subroutine test_checkpoint_withholds_split(error)
      !! One term known only by its total withholds the split, not the total
      !!
      !! A checkpoint records each term's total in `energy%scf`. Splitting
      !! anyway would put that term's correlation in the SCF part, and the
      !! breakdown would be wrong while still adding up.
      type(error_type), allocatable, intent(out) :: error

      type(calculation_result_t), allocatable :: results(:)
      type(mbe_result_t) :: mbe_result, reference
      integer, allocatable :: polymers(:, :)
      real(dp) :: restored

      call three_body_terms(polymers, results)
      call compute_mbe(polymers, 7_int64, 3, results, reference)

      restored = results(5)%energy%total()
      call results(5)%energy%reset()
      results(5)%energy%scf = restored
      results(5)%energy_total_only = .true.
      call compute_mbe(polymers, 7_int64, 3, results, mbe_result)

      call check(error,.not. mbe_result%has_correlation, &
                 "a term known only by its total was split as if it had no correlation")
      if (allocated(error)) return
      call check(error, mbe_result%total_energy, reference%total_energy, thr=1.0e-12_dp, &
                 message="a checkpointed term changed the total")
   end subroutine test_checkpoint_withholds_split

   subroutine test_mp2_parts(error)
      !! The scaled same- and opposite-spin parts are reported, and only they,
      !! and at every level they add up to the correlation energy
      type(error_type), allocatable, intent(out) :: error

      type(calculation_result_t), allocatable :: results(:)
      type(mbe_result_t) :: mbe_result
      integer, allocatable :: polymers(:, :)
      integer :: n

      call three_body_terms(polymers, results)
      call compute_mbe(polymers, 7_int64, 3, results, mbe_result)

      call check(error, all(mbe_result%correlation_part_present .eqv. &
                            [.true., .true., .false., .false., .false., .false., .false., .false.]), &
                 "an MP2 expansion should report its two spin parts and nothing else")
      if (allocated(error)) return
      do n = 1, 3
         call check(error, sum(mbe_result%correlation_parts_by_level(n, :)), &
                    mbe_result%correlation_by_level(n), thr=1.0e-12_dp, &
                    message="the spin parts of a level do not add up to its correlation")
         if (allocated(error)) return
      end do
   end subroutine test_mp2_parts

   subroutine test_cc_parts(error)
      !! The (T) part of each level is the expansion of the terms' triples alone
      !!
      !! Checked against a separate expansion holding only the triples, so the
      !! part is shown to be its own many-body series and not a share of the
      !! total's.
      type(error_type), allocatable, intent(out) :: error

      type(calculation_result_t), allocatable :: results(:), triples_only(:)
      type(mbe_result_t) :: mbe_result, triples_mbe
      integer, allocatable :: polymers(:, :)
      integer :: i, n

      call three_body_terms(polymers, results)
      allocate (triples_only(7))
      do i = 1, 7
         call results(i)%energy%mp2%reset()
         results(i)%energy%cc%singles = 0.001_dp*real(i, dp)
         results(i)%energy%cc%doubles = -0.2_dp*count(polymers(i, :) > 0) - 0.0005_dp*real(i, dp)**2
         results(i)%energy%cc%triples = -0.01_dp*count(polymers(i, :) > 0) + 0.0002_dp*real(i, dp)**3
         triples_only(i)%has_energy = .true.
         triples_only(i)%energy%scf = results(i)%energy%cc%triples
      end do

      call compute_mbe(polymers, 7_int64, 3, results, mbe_result)
      call compute_mbe(polymers, 7_int64, 3, triples_only, triples_mbe)

      call check(error, all(mbe_result%correlation_part_present .eqv. &
                            [.false., .false., .true., .true., .true., .false., .false., .false.]), &
                 "a CCSD(T) expansion should report singles, doubles and triples")
      if (allocated(error)) return
      call check(error, size(mbe_result%correlation_parts_by_level, 2), N_CORRELATION_PARTS, &
                 "the parts are not one column each")
      if (allocated(error)) return
      call check(error, sum(mbe_result%correlation_parts_by_level(:, 5)), &
                 triples_mbe%total_energy, thr=1.0e-12_dp, &
                 message="the (T) part is not the expansion of the triples")
      if (allocated(error)) return
      do n = 1, 3
         call check(error, sum(mbe_result%correlation_parts_by_level(n, :)), &
                    mbe_result%correlation_by_level(n), thr=1.0e-12_dp, &
                    message="the CC parts of a level do not add up to its correlation")
         if (allocated(error)) return
      end do
   end subroutine test_cc_parts

   subroutine test_interaction_energy(error)
      !! The reduced expansion's interaction energy is the full expansion's,
      !! term for term
      !!
      !! Five monomers at level 3, with a made-up energy for every term that is
      !! not additive in anything, so every correction is non-zero and every
      !! subset matters. The reference's corrections are worked out here by
      !! inclusion-exclusion over the *full* list,
      !!
      !!     dE(T) = sum over subsets S of T of (-1)^(|T|-|S|) E(S)
      !!
      !! which is the closed form of the recursion `compute_mbe` runs, and
      !! compared with what `compute_mbe` gets from the reduced list alone. If
      !! the reduction dropped a subset some correction needs, the run aborts;
      !! if it kept the wrong one, the numbers disagree. Checked for every
      !! choice of reference.
      !!
      !! And the two things that must not come out of a reduced run: a total
      !! energy, and a dipole.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: N_MON = 5, LEVEL = 3
      type(calculation_result_t), allocatable :: results(:)
      type(mbe_result_t) :: mbe_result
      integer, allocatable :: polymers(:, :)
      integer(int64) :: n_terms, i
      integer :: ref, n, mask, j, k, sub(LEVEL)
      real(dp) :: expected(LEVEL), parity
      integer, allocatable :: monomers(:)

      do ref = 1, N_MON
         ! The ordinary list, then the reduction the driver applies.
         allocate (monomers(N_MON))
         call create_monomer_list(monomers)
         allocate (polymers(get_nfrags(N_MON, LEVEL), LEVEL))
         polymers = 0
         n_terms = 0
         do j = 1, N_MON
            n_terms = n_terms + 1
            polymers(n_terms, 1) = j
         end do
         call generate_fragment_list(monomers, LEVEL, polymers, n_terms)
         call apply_reference_closure(polymers, n_terms, ref, LEVEL)

         allocate (results(n_terms))
         do i = 1, n_terms
            results(i)%energy%scf = made_up_energy(polymers(i, :))
            results(i)%has_energy = .true.
            allocate (results(i)%dipole(3))
            results(i)%dipole = 1.0_dp
            results(i)%has_dipole = .true.
         end do
         call mbe_result%allocate_dipole()

         call compute_mbe(polymers, n_terms, LEVEL, results, mbe_result, reference=ref)

         ! What the full expansion says the reference's corrections are.
         expected = 0.0_dp
         do i = 1, n_terms
            n = count(polymers(i, :) /= 0)
            if (n < 2 .or. .not. any(polymers(i, 1:n) == ref)) cycle
            do mask = 1, 2**n - 1
               k = 0
               do j = 1, n
                  if (btest(mask, j - 1)) then
                     k = k + 1
                     sub(k) = polymers(i, j)
                  end if
               end do
               parity = merge(1.0_dp, -1.0_dp, mod(n - k, 2) == 0)
               expected(n) = expected(n) + parity*made_up_energy([sub(1:k), (0, j=k + 1, LEVEL)])
            end do
         end do

         call check(error, mbe_result%has_interaction, "a reference run reported no interaction energy")
         if (allocated(error)) return
         call check(error,.not. mbe_result%has_energy, &
                    "a reference run must not report a total energy: its sum is not the system's")
         if (allocated(error)) return
         call check(error,.not. mbe_result%has_dipole, &
                    "a reference run must not report the reduced list's dipole")
         if (allocated(error)) return
         call check(error, mbe_result%reference_energy, made_up_energy([ref, 0, 0]), thr=1.0e-12_dp, &
                    message="the reference energy should be the reference monomer's")
         if (allocated(error)) return
         do n = 2, LEVEL
            call check(error, mbe_result%interaction_by_level(n), expected(n), thr=1.0e-12_dp, &
                       message="a level of the interaction energy differs from the full expansion's")
            if (allocated(error)) return
            ! C(N-1, n-1) terms of size n hold the reference.
            call check(error, mbe_result%interaction_count_by_level(n) == binomial(N_MON - 1, n - 1), &
                       "the wrong number of terms was counted at a level")
            if (allocated(error)) return
         end do
         call check(error, mbe_result%interaction_energy, sum(expected), thr=1.0e-12_dp, &
                    message="the interaction energy differs from the full expansion's")
         if (allocated(error)) return

         call mbe_result%destroy()
         deallocate (results, polymers, monomers)
      end do
   end subroutine test_interaction_energy

   pure function made_up_energy(row) result(e)
      !! A term energy with a genuine many-body part at every order
      integer, intent(in) :: row(:)
      real(dp) :: e

      integer :: i, j

      e = 0.0_dp
      do i = 1, size(row)
         if (row(i) == 0) cycle
         e = e - 10.0_dp - 0.1_dp*row(i)
         do j = i + 1, size(row)
            if (row(j) == 0) cycle
            e = e + 0.01_dp*real(mod(row(i)*row(j), 7) + 1, dp)
         end do
      end do
      if (count(row /= 0) == 3) e = e + 1.0e-3_dp*real(product(row, mask=row /= 0), dp)
   end function made_up_energy

   subroutine test_vmfc3(error)
      !! VMFC(3) over three monomers is the Valiron-Mayer expression
      !!
      !! Every term's increment is the alternating sum of its subsets' energies,
      !! all in that term's basis:
      !!
      !!     E = sum_i E_i(i) + sum_ij [E_ij - E_i(ij) - E_j(ij)]
      !!       + E_123 - sum_ij E_ij(123) + sum_i E_i(123)
      !!
      !! Nineteen rows with energies that are not additive in anything. The
      !! pair-in-trimer rows such as [1,2,-3] are where the recursion used to
      !! go wrong: it subtracted monomer 1 in the pair's basis, [1,-2], rather
      !! than in the trimer's, [1,-2,-3]. That is a real row, so nothing
      !! failed; the total was just not this one. The dipole takes the same
      !! recursion and is checked against the same expression.
      type(error_type), allocatable, intent(out) :: error

      type(calculation_result_t), allocatable :: results(:)
      type(mbe_result_t) :: mbe_result
      integer, allocatable :: polymers(:, :)
      integer(int64) :: fragment_count
      integer :: i
      real(dp) :: expected

      fragment_count = 19
      allocate (polymers(fragment_count, 3), results(fragment_count))
      ! Ordered by real-monomer count, so every subset precedes its parent.
      polymers(1, :) = [1, 0, 0]
      polymers(2, :) = [2, 0, 0]
      polymers(3, :) = [3, 0, 0]
      polymers(4, :) = [1, -2, 0]
      polymers(5, :) = [2, -1, 0]
      polymers(6, :) = [1, -3, 0]
      polymers(7, :) = [3, -1, 0]
      polymers(8, :) = [2, -3, 0]
      polymers(9, :) = [3, -2, 0]
      polymers(10, :) = [1, -2, -3]
      polymers(11, :) = [2, -1, -3]
      polymers(12, :) = [3, -1, -2]
      polymers(13, :) = [1, 2, 0]
      polymers(14, :) = [1, 3, 0]
      polymers(15, :) = [2, 3, 0]
      polymers(16, :) = [1, 2, -3]
      polymers(17, :) = [1, 3, -2]
      polymers(18, :) = [2, 3, -1]
      polymers(19, :) = [1, 2, 3]

      do i = 1, int(fragment_count)
         results(i)%has_energy = .true.
         results(i)%energy%scf = -10.0_dp*count(polymers(i, :) > 0) &
                                 - 0.001_dp*real(i, dp)**2 - 0.0003_dp*real(i, dp)
         allocate (results(i)%dipole(3))
         results(i)%dipole = [results(i)%energy%scf, 0.0_dp, 0.0_dp]
         results(i)%has_dipole = .true.
      end do
      allocate (mbe_result%dipole(3))
      mbe_result%dipole = 0.0_dp

      call compute_mbe(polymers, fragment_count, 3, results, mbe_result, &
                       counterpoise_scheme=COUNTERPOISE_VMFC)

      expected = e(1) + e(2) + e(3) &
                 + (e(13) - e(4) - e(5)) + (e(14) - e(6) - e(7)) + (e(15) - e(8) - e(9)) &
                 + e(19) - e(16) - e(17) - e(18) + e(10) + e(11) + e(12)
      call check(error, mbe_result%total_energy, expected, thr=1.0e-12_dp, &
                 message="VMFC(3) is not the Valiron-Mayer expression; a ghosted row's "// &
                 "subsets were looked up outside its basis")
      if (allocated(error)) return
      call check(error, mbe_result%dipole(1), expected, thr=1.0e-12_dp, &
                 message="the VMFC(3) dipole does not follow the same expression")

   contains

      pure function e(row) result(energy)
         integer, intent(in) :: row
         real(dp) :: energy

         energy = results(row)%energy%scf
      end function e

   end subroutine test_vmfc3

   subroutine test_vmfc_dipole(error)
      !! The counterpoise dipole uses the ghosted rows without summing them
      !!
      !! An auxiliary row -- one carrying a negative entry, such as `[1,-2]` --
      !! is a monomer solved in its parent's basis. It exists so the parent has
      !! something to subtract, and the energy path says so directly: "never to
      !! be summed". The dipole path did sum it, so every ghosted monomer went
      !! back into the total.
      !!
      !! It also sliced its row to the count of *real* monomers, which drops the
      !! ghost entirely, so the subset was looked up in the AB basis rather than
      !! the parent ABC one -- the wrong number at VMFC(2), and the wrong basis
      !! recursed at VMFC(3) and above.
      !!
      !! With per-fragment dipoles set by hand, the expansion has one right
      !! answer and both faults move it:
      !!
      !!     d = d_1 + d_2 + (d_AB - d_A(b) - d_B(a))
      type(error_type), allocatable, intent(out) :: error

      type(calculation_result_t), allocatable :: results(:)
      type(mbe_result_t) :: mbe_result
      integer, allocatable :: polymers(:, :)
      integer(int64) :: fragment_count
      integer :: max_level, i
      real(dp) :: expected(3)

      fragment_count = 5
      max_level = 2
      allocate (polymers(fragment_count, max_level))
      allocate (results(fragment_count))

      ! Two monomers in their own basis, the same two in the pair's basis, and
      ! the pair. The negative entries are what mark the ghosted rows.
      polymers(1, :) = [1, 0]
      polymers(2, :) = [2, 0]
      polymers(3, :) = [1, -2]
      polymers(4, :) = [-1, 2]
      polymers(5, :) = [1, 2]

      do i = 1, int(fragment_count)
         allocate (results(i)%dipole(3))
         results(i)%has_dipole = .true.
         results(i)%has_energy = .true.
      end do

      results(1)%energy%scf = -10.0_dp; results(1)%dipole = [1.0_dp, 0.0_dp, 0.0_dp]
      results(2)%energy%scf = -15.0_dp; results(2)%dipole = [0.0_dp, 1.0_dp, 0.0_dp]
      results(3)%energy%scf = -10.1_dp; results(3)%dipole = [1.1_dp, 0.0_dp, 0.0_dp]
      results(4)%energy%scf = -15.2_dp; results(4)%dipole = [0.0_dp, 1.2_dp, 0.0_dp]
      results(5)%energy%scf = -25.5_dp; results(5)%dipole = [2.0_dp, 2.0_dp, 0.0_dp]

      allocate (mbe_result%dipole(3))
      mbe_result%dipole = 0.0_dp

      call compute_mbe(polymers, fragment_count, max_level, results, mbe_result, &
                       counterpoise_scheme=COUNTERPOISE_VMFC)

      call check(error, mbe_result%has_dipole, "the MBE dipole was not computed")
      if (allocated(error)) return

      expected = results(1)%dipole + results(2)%dipole &
                 + (results(5)%dipole - results(3)%dipole - results(4)%dipole)

      do i = 1, 3
         call check(error, mbe_result%dipole(i), expected(i), thr=1.0e-12_dp, &
                    message="the counterpoise dipole does not match the expansion; "// &
                    "a ghosted row was summed, or a subset was looked up in the wrong basis")
         if (allocated(error)) return
      end do

      ! The energy is assembled by the path this mirrors, so it pins the same
      ! two rules independently.
      call check(error, mbe_result%total_energy, &
                 -10.0_dp - 15.0_dp + (-25.5_dp + 10.1_dp + 15.2_dp), thr=1.0e-12_dp, &
                 message="the counterpoise energy changed, so the fixture is wrong "// &
                 "rather than the dipole")
   end subroutine test_vmfc_dipole

   subroutine test_mbe_monomers_only(error)
      !! Test MBE energy with monomers only (nlevel=1)
      type(error_type), allocatable, intent(out) :: error
      type(calculation_result_t), allocatable :: results(:)
      type(mbe_result_t) :: mbe_result
      integer, allocatable :: polymers(:, :)
      integer(int64) :: fragment_count
      integer :: max_level

      ! Three monomers with energies -10.0, -15.0, -20.0
      fragment_count = 3
      max_level = 1
      allocate (polymers(fragment_count, max_level))
      allocate (results(fragment_count))

      ! Monomers in order: [1], [2], [3]
      polymers(1, 1) = 1
      polymers(2, 1) = 2
      polymers(3, 1) = 3

      ! Set monomer energies
      results(1)%energy%scf = -10.0_dp
      results(1)%has_energy = .true.
      results(2)%energy%scf = -15.0_dp
      results(2)%has_energy = .true.
      results(3)%energy%scf = -20.0_dp
      results(3)%has_energy = .true.

      ! Compute MBE energy
      call compute_mbe(polymers, fragment_count, max_level, results, mbe_result)

      ! Total should be -10 + (-15) + (-20) = -45
      call check(error, mbe_result%total_energy, -45.0_dp, thr=1.0e-10_dp, &
                 message="MBE monomers only should equal sum of monomer energies")
      call mbe_result%destroy()
      if (allocated(error)) return

      if (allocated(results)) deallocate (results)
      if (allocated(polymers)) deallocate (polymers)

   end subroutine test_mbe_monomers_only

   subroutine test_mbe_simple_dimer(error)
      !! Test MBE with 2 monomers and 1 dimer (nlevel=2)
      !! E_total = E(1) + E(2) + deltaE(1,2)
      !! where deltaE(1,2) = E(1,2) - E(1) - E(2)
      type(error_type), allocatable, intent(out) :: error
      type(calculation_result_t), allocatable :: results(:)
      type(mbe_result_t) :: mbe_result
      integer, allocatable :: polymers(:, :)
      integer(int64) :: fragment_count
      integer :: max_level

      ! 2 monomers + 1 dimer
      fragment_count = 3
      max_level = 2
      allocate (polymers(fragment_count, max_level))
      allocate (results(fragment_count))
      polymers = 0

      ! Fragment 1: monomer [1]
      polymers(1, 1) = 1
      results(1)%energy%scf = -10.0_dp
      results(1)%has_energy = .true.

      ! Fragment 2: monomer [2]
      polymers(2, 1) = 2
      results(2)%energy%scf = -15.0_dp
      results(2)%has_energy = .true.

      ! Fragment 3: dimer [1, 2]
      polymers(3, 1) = 1
      polymers(3, 2) = 2
      results(3)%energy%scf = -26.0_dp  ! Slightly more stable than sum
      results(3)%has_energy = .true.

      ! Compute MBE energy
      call compute_mbe(polymers, fragment_count, max_level, results, mbe_result)

      ! deltaE(1,2) = E(1,2) - E(1) - E(2) = -26 - (-10) - (-15) = -26 + 10 + 15 = -1
      ! Total = E(1) + E(2) + deltaE(1,2) = -10 + (-15) + (-1) = -26
      call check(error, mbe_result%total_energy, -26.0_dp, thr=1.0e-10_dp, &
                 message="MBE with simple dimer")
      call mbe_result%destroy()
      if (allocated(error)) return

      if (allocated(results)) deallocate (results)
      if (allocated(polymers)) deallocate (polymers)

   end subroutine test_mbe_simple_dimer

   subroutine test_mbe_sorted_order(error)
      !! Test MBE with fragments in size order (monomers first)
      !! 3 monomers + 3 dimers + 1 trimer
      type(error_type), allocatable, intent(out) :: error
      type(calculation_result_t), allocatable :: results(:)
      type(mbe_result_t) :: mbe_result
      integer, allocatable :: polymers(:, :)
      integer(int64) :: fragment_count
      integer :: max_level

      fragment_count = 7  ! 3 monomers + 3 dimers + 1 trimer
      max_level = 3
      allocate (polymers(fragment_count, max_level))
      allocate (results(fragment_count))
      polymers = 0

      ! Monomers: [1], [2], [3]
      polymers(1, 1) = 1
      polymers(2, 1) = 2
      polymers(3, 1) = 3
      results(1)%energy%scf = -10.0_dp
      results(2)%energy%scf = -12.0_dp
      results(3)%energy%scf = -11.0_dp
      results(1:3)%has_energy = .true.

      ! Dimers: [1,2], [1,3], [2,3]
      polymers(4, 1:2) = [1, 2]
      polymers(5, 1:2) = [1, 3]
      polymers(6, 1:2) = [2, 3]
      results(4)%energy%scf = -22.5_dp  ! E(1) + E(2) = -22, so delta = -0.5
      results(5)%energy%scf = -21.3_dp  ! E(1) + E(3) = -21, so delta = -0.3
      results(6)%energy%scf = -23.4_dp  ! E(2) + E(3) = -23, so delta = -0.4
      results(4:6)%has_energy = .true.

      ! Trimer: [1,2,3]
      polymers(7, 1:3) = [1, 2, 3]
      results(7)%energy%scf = -33.5_dp
      results(7)%has_energy = .true.

      call compute_mbe(polymers, fragment_count, max_level, results, mbe_result)

      ! 1-body: -10 + -12 + -11 = -33
      ! 2-body deltas: -0.5 + -0.3 + -0.4 = -1.2
      ! 3-body delta: E(1,2,3) - E(1) - E(2) - E(3) - delta(1,2) - delta(1,3) - delta(2,3)
      !             = -33.5 - (-10) - (-12) - (-11) - (-0.5) - (-0.3) - (-0.4)
      !             = -33.5 + 10 + 12 + 11 + 0.5 + 0.3 + 0.4 = 0.7
      ! Total = -33 + (-1.2) + 0.7 = -33.5
      call check(error, mbe_result%total_energy, -33.5_dp, thr=1.0e-10_dp, &
                 message="MBE with fragments in sorted order")
      call mbe_result%destroy()
      if (allocated(error)) return

      if (allocated(results)) deallocate (results)
      if (allocated(polymers)) deallocate (polymers)

   end subroutine test_mbe_sorted_order

   subroutine test_mbe_reverse_order(error)
      !! Test MBE with fragments in REVERSE size order (trimer first, monomers last)
      !! This tests that internal sorting works correctly
      type(error_type), allocatable, intent(out) :: error
      type(calculation_result_t), allocatable :: results(:)
      type(mbe_result_t) :: mbe_result
      integer, allocatable :: polymers(:, :)
      integer(int64) :: fragment_count
      integer :: max_level

      fragment_count = 7  ! 3 monomers + 3 dimers + 1 trimer
      max_level = 3
      allocate (polymers(fragment_count, max_level))
      allocate (results(fragment_count))
      polymers = 0

      ! REVERSE ORDER: Trimer first
      polymers(1, 1:3) = [1, 2, 3]
      results(1)%energy%scf = -33.5_dp
      results(1)%has_energy = .true.

      ! Dimers: [1,2], [1,3], [2,3]
      polymers(2, 1:2) = [1, 2]
      polymers(3, 1:2) = [1, 3]
      polymers(4, 1:2) = [2, 3]
      results(2)%energy%scf = -22.5_dp
      results(3)%energy%scf = -21.3_dp
      results(4)%energy%scf = -23.4_dp
      results(2:4)%has_energy = .true.

      ! Monomers last: [1], [2], [3]
      polymers(5, 1) = 1
      polymers(6, 1) = 2
      polymers(7, 1) = 3
      results(5)%energy%scf = -10.0_dp
      results(6)%energy%scf = -12.0_dp
      results(7)%energy%scf = -11.0_dp
      results(5:7)%has_energy = .true.

      call compute_mbe(polymers, fragment_count, max_level, results, mbe_result)

      ! Should get same answer as sorted order test
      call check(error, mbe_result%total_energy, -33.5_dp, thr=1.0e-10_dp, &
                 message="MBE with fragments in reverse order (tests internal sorting)")
      call mbe_result%destroy()
      if (allocated(error)) return

      if (allocated(results)) deallocate (results)
      if (allocated(polymers)) deallocate (polymers)

   end subroutine test_mbe_reverse_order

   subroutine test_mbe_random_order(error)
      !! Test MBE with fragments in mixed/random order
      !! Order: [dimer], [monomer], [trimer], [monomer], [dimer], [dimer], [monomer]
      type(error_type), allocatable, intent(out) :: error
      type(calculation_result_t), allocatable :: results(:)
      type(mbe_result_t) :: mbe_result
      integer, allocatable :: polymers(:, :)
      integer(int64) :: fragment_count
      integer :: max_level

      fragment_count = 7
      max_level = 3
      allocate (polymers(fragment_count, max_level))
      allocate (results(fragment_count))
      polymers = 0

      ! Mixed order
      ! Fragment 1: dimer [1,2]
      polymers(1, 1:2) = [1, 2]
      results(1)%energy%scf = -22.5_dp
      results(1)%has_energy = .true.

      ! Fragment 2: monomer [1]
      polymers(2, 1) = 1
      results(2)%energy%scf = -10.0_dp
      results(2)%has_energy = .true.

      ! Fragment 3: trimer [1,2,3]
      polymers(3, 1:3) = [1, 2, 3]
      results(3)%energy%scf = -33.5_dp
      results(3)%has_energy = .true.

      ! Fragment 4: monomer [2]
      polymers(4, 1) = 2
      results(4)%energy%scf = -12.0_dp
      results(4)%has_energy = .true.

      ! Fragment 5: dimer [1,3]
      polymers(5, 1:2) = [1, 3]
      results(5)%energy%scf = -21.3_dp
      results(5)%has_energy = .true.

      ! Fragment 6: dimer [2,3]
      polymers(6, 1:2) = [2, 3]
      results(6)%energy%scf = -23.4_dp
      results(6)%has_energy = .true.

      ! Fragment 7: monomer [3]
      polymers(7, 1) = 3
      results(7)%energy%scf = -11.0_dp
      results(7)%has_energy = .true.

      call compute_mbe(polymers, fragment_count, max_level, results, mbe_result)

      ! Should get same answer regardless of input order
      call check(error, mbe_result%total_energy, -33.5_dp, thr=1.0e-10_dp, &
                 message="MBE with fragments in random/mixed order")
      call mbe_result%destroy()
      if (allocated(error)) return

      if (allocated(results)) deallocate (results)
      if (allocated(polymers)) deallocate (polymers)

   end subroutine test_mbe_random_order

   subroutine test_unconverged_carry_their_monomers(error)
      !! The failed fragments come back with what they were built from
      !!
      !! An identifier on its own cannot be re-run: a dimer is only
      !! reconstructible if you know which two monomers it was. So the pair has
      !! to survive together, and in the same order as the fragments they came
      !! from -- a follow-up job built from a list that is right in aggregate
      !! and shuffled in detail would re-run the wrong dimers and look fine.
      !!
      !! Five fragments here: three monomers and two dimers, of which the second
      !! monomer and the second dimer failed. The third monomer is left
      !! `SCF_UNKNOWN` **deliberately and in the same array as real failures**:
      !! a case built only from unknowns never reaches the selection at all,
      !! because there is nothing to collect and the routine returns early. It
      !! takes a mixture to find out whether "did not converge" and "did not
      !! say" are being told apart.
      type(error_type), allocatable, intent(out) :: error

      integer :: status(5), polymers(5, 2)
      integer(int64), allocatable :: ids(:)
      integer, allocatable :: monomers(:, :)

      polymers = 0
      polymers(1, 1) = 1
      polymers(2, 1) = 2
      polymers(3, 1) = 3
      polymers(4, :) = [1, 2]
      polymers(5, :) = [2, 3]

      status = SCF_CONVERGED
      status(2) = SCF_NOT_CONVERGED
      status(3) = SCF_UNKNOWN
      status(5) = SCF_NOT_CONVERGED

      call collect_unconverged(status, polymers, 5_int64, ids, monomers)

      call check(error, size(ids), 2, &
                 "two fragments failed; the silent one is not a third")
      if (allocated(error)) return
      call check(error, int(ids(1)), 2, "the first failure is fragment 2")
      if (allocated(error)) return
      call check(error, int(ids(2)), 5, "the second failure is fragment 5")
      if (allocated(error)) return

      ! The monomer keeps its single member and its padding; the dimer keeps
      ! both, in order.
      call check(error, monomers(1, 1), 2, "fragment 2 is monomer 2")
      if (allocated(error)) return
      call check(error, monomers(1, 2), 0, "and nothing else")
      if (allocated(error)) return
      call check(error, monomers(2, 1), 2, "fragment 5 is the dimer of 2")
      if (allocated(error)) return
      call check(error, monomers(2, 2), 3, "and 3")
   end subroutine test_unconverged_carry_their_monomers

   subroutine test_unconverged_ignores_silent_methods(error)
      !! A method that never reports convergence has not failed everywhere
      !!
      !! `SCF_UNKNOWN` is what a method that does not report leaves on every
      !! fragment. Listing those would fill the follow-up job with the entire
      !! calculation, in exactly the runs this exists to help with, so only
      !! genuine failures are collected, and nothing is allocated at all --
      !! because "nothing failed" and "nobody said" are different claims and
      !! the caller distinguishes them by allocation. An empty list is what a
      !! reporting method returns when everything converged, so returning one
      !! here too would make the two indistinguishable and the JSON section
      !! would assert success on a method that never said anything.
      type(error_type), allocatable, intent(out) :: error

      integer :: status(3), polymers(3, 1)
      integer(int64), allocatable :: ids(:)
      integer, allocatable :: monomers(:, :)

      polymers(:, 1) = [1, 2, 3]
      status = SCF_UNKNOWN

      call collect_unconverged(status, polymers, 3_int64, ids, monomers)
      call check(error,.not. allocated(ids), &
                 "a silent method has not failed everywhere, and has not said so either")
      if (allocated(error)) return
      call check(error,.not. allocated(monomers), &
                 "the composition list goes the same way as the identifiers")
   end subroutine test_unconverged_ignores_silent_methods

   subroutine test_converged_run_says_so(error)
      !! A method that reported and lost nothing returns an empty list, not nothing
      !!
      !! The other half of the silent-method case, and the reason that one
      !! cannot simply return an empty list too. Here the list is allocated and
      !! zero-length, which the writer turns into `"count": 0` -- an assertion
      !! that every fragment converged. Absence would say only that nobody
      !! asked. Both are pinned because a change to either collapses the pair,
      !! and the collapse is invisible until somebody reads the JSON.
      type(error_type), allocatable, intent(out) :: error

      integer :: status(3), polymers(3, 1)
      integer(int64), allocatable :: ids(:)
      integer, allocatable :: monomers(:, :)

      polymers(:, 1) = [1, 2, 3]
      status = SCF_CONVERGED

      call collect_unconverged(status, polymers, 3_int64, ids, monomers)
      call check(error, allocated(ids), "a reporting method returns a list")
      if (allocated(error)) return
      call check(error, size(ids), 0, "and nothing is on it")
      if (allocated(error)) return
      call check(error, allocated(monomers), "the composition list comes back too")
   end subroutine test_converged_run_says_so

   subroutine test_failures_name_their_culprit(error)
      !! The monomer that keeps turning up, and what the failures cost
      !!
      !! One bad monomer drags down every fragment it belongs to, so failures
      !! cluster on their cause. Here monomer 2 is in all three failed
      !! fragments and monomers 3 and 4 in one each -- which is one problem
      !! wearing three disguises, and the ordering is what says so. A list in
      !! fragment order would put monomer 2 first by accident, so the fixture
      !! deliberately does not: the failures are ordered such that monomer 5
      !! is seen first and must still come last.
      type(error_type), allocatable, intent(out) :: error

      integer(int64) :: ids(3)
      integer :: monomers(3, 2)
      real(dp) :: delta_energies(8)
      real(dp), allocatable :: deltas(:)
      integer, allocatable :: culprits(:)
      integer(int64), allocatable :: counts(:)
      integer :: i

      ids = [3_int64, 5_int64, 8_int64]
      monomers(1, :) = [5, 2]     ! monomer 5 appears first...
      monomers(2, :) = [2, 3]
      monomers(3, :) = [2, 4]

      do i = 1, 8
         delta_energies(i) = -0.001_dp*real(i, dp)
      end do

      call score_unconverged(ids, monomers, delta_energies, deltas, culprits, counts)

      ! The contributions are gathered by fragment index, not by position.
      call check(error, deltas(1), -0.003_dp, thr=1.0e-12_dp, &
                 more="the first failure's contribution came from the wrong fragment")
      if (allocated(error)) return
      call check(error, deltas(3), -0.008_dp, thr=1.0e-12_dp, &
                 more="the last failure's contribution came from the wrong fragment")
      if (allocated(error)) return

      call check(error, size(culprits), 4, "four distinct monomers are involved")
      if (allocated(error)) return
      call check(error, culprits(1), 2, &
                 "the monomer in every failure should be named first")
      if (allocated(error)) return
      call check(error, int(counts(1)), 3, "and it is in three of them")
      if (allocated(error)) return
      ! ...but must not be ranked first merely for having been seen first.
      call check(error, int(counts(size(counts))), 1, &
                 "the monomers in one failure each should rank last")
   end subroutine test_failures_name_their_culprit

   subroutine test_raman_assembly(error)
      !! Polarizability derivatives are assembled beside the dipole ones.
      !!
      !! Three monomers of two atoms through the pairs, with every term's
      !! Hessian, dipole derivatives and polarizability derivatives made up
      !! so that a two-body expansion is exact: a column of a term is the
      !! atom's own column plus one increment for each other monomer in the
      !! term. The assembled columns must then be the atom's own plus both
      !! neighbours' increments, for all six components, which holds only if
      !! the columns land on the right system coordinates with the right
      !! weights. And the activities must come out of the vibrational
      !! analysis, one per mode.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: N_MON = 3, PER = 2, N_TERMS = 6, N_POL = 6
      type(calculation_result_t), allocatable :: results(:)
      type(mbe_result_t) :: mbe_result, without
      type(system_geometry_t) :: sys_geom
      integer, allocatable :: polymers(:, :)
      real(dp) :: expected(N_POL)
      integer :: iterm, slot, mon, other, atom, sys_atom, local, j, n_in_term, n3, icart, k

      sys_geom%n_monomers = N_MON
      sys_geom%atoms_per_monomer = PER
      sys_geom%total_atoms = N_MON*PER
      allocate (sys_geom%element_numbers(N_MON*PER), sys_geom%coordinates(3, N_MON*PER))
      sys_geom%element_numbers = 1
      ! Six hydrogens in general position: the analysis needs a geometry to
      ! project rotations out of, and no two atoms may coincide.
      do k = 1, N_MON*PER
         sys_geom%coordinates(:, k) = [1.9_dp*k, 0.7_dp*k**2, -0.4_dp*k + 0.3_dp*mod(k, 2)]
      end do

      allocate (polymers(N_TERMS, 2), results(N_TERMS))
      polymers = 0
      polymers(1, 1) = 1
      polymers(2, 1) = 2
      polymers(3, 1) = 3
      polymers(4, 1:2) = [1, 2]
      polymers(5, 1:2) = [1, 3]
      polymers(6, 1:2) = [2, 3]
      do iterm = 1, N_TERMS
         n_in_term = count(polymers(iterm, :) > 0)
         n3 = 3*PER*n_in_term
         results(iterm)%has_energy = .true.
         results(iterm)%energy%scf = -1.0_dp*n_in_term
         allocate (results(iterm)%gradient(3, PER*n_in_term))
         results(iterm)%gradient = 0.0_dp
         results(iterm)%has_gradient = .true.
         ! A positive diagonal Hessian: every term's modes are real, and the
         ! expansion of it is a positive diagonal too.
         allocate (results(iterm)%hessian(n3, n3))
         results(iterm)%hessian = 0.0_dp
         do k = 1, n3
            results(iterm)%hessian(k, k) = 0.5_dp
         end do
         results(iterm)%has_hessian = .true.
         allocate (results(iterm)%dipole_derivatives(3, n3))
         allocate (results(iterm)%polarizability_derivatives(N_POL, n3))
         local = 0
         do slot = 1, n_in_term
            mon = polymers(iterm, slot)
            do atom = 1, PER
               local = local + 1
               sys_atom = (mon - 1)*PER + atom
               do icart = 1, 3
                  expected = own_column(sys_atom, icart)
                  do j = 1, n_in_term
                     other = polymers(iterm, j)
                     if (other /= mon) expected = expected + increment(sys_atom, icart, other)
                  end do
                  results(iterm)%polarizability_derivatives(:, 3*(local - 1) + icart) = expected
                  results(iterm)%dipole_derivatives(:, 3*(local - 1) + icart) = expected(1:3)
               end do
            end do
         end do
         results(iterm)%has_dipole_derivatives = .true.
      end do

      allocate (mbe_result%gradient(3, N_MON*PER))
      allocate (mbe_result%hessian(3*N_MON*PER, 3*N_MON*PER))
      call compute_mbe(polymers, int(N_TERMS, int64), 2, results, mbe_result, sys_geom)
      call check(error, allocated(mbe_result%polarizability_derivatives), &
                 "the polarizability derivatives were not assembled")
      if (allocated(error)) return
      call check(error, size(mbe_result%polarizability_derivatives, 1) == N_POL .and. &
                 size(mbe_result%polarizability_derivatives, 2) == 3*N_MON*PER, &
                 "the assembled polarizability derivatives have the wrong shape")
      if (allocated(error)) return
      do mon = 1, N_MON
         do atom = 1, PER
            sys_atom = (mon - 1)*PER + atom
            do icart = 1, 3
               expected = own_column(sys_atom, icart)
               do other = 1, N_MON
                  if (other /= mon) expected = expected + increment(sys_atom, icart, other)
               end do
               call check(error, maxval(abs(mbe_result%polarizability_derivatives( &
                                            :, 3*(sys_atom - 1) + icart) - expected)) < 1.0e-12_dp, &
                          "an assembled polarizability-derivative column is wrong")
               if (allocated(error)) return
               ! The dipole derivatives went through the same path with the
               ! first three components, so the two must agree there.
               call check(error, maxval(abs(mbe_result%dipole_derivatives( &
                                            :, 3*(sys_atom - 1) + icart) - expected(1:3))) &
                          < 1.0e-12_dp, "an assembled dipole-derivative column is wrong")
               if (allocated(error)) return
            end do
         end do
      end do

      ! One term without them and none are assembled, while the infrared
      ! side is untouched.
      deallocate (results(5)%polarizability_derivatives)
      allocate (without%gradient(3, N_MON*PER))
      allocate (without%hessian(3*N_MON*PER, 3*N_MON*PER))
      call compute_mbe(polymers, int(N_TERMS, int64), 2, results, without, sys_geom)
      call check(error,.not. allocated(without%polarizability_derivatives), &
                 "polarizability derivatives were assembled from an incomplete set")
      if (allocated(error)) return
      call check(error, without%has_dipole_derivatives, &
                 "losing the Raman input took the dipole derivatives with it")

   contains

      pure function own_column(sys_atom, icart) result(c)
         !! One coordinate's column for the atom alone
         integer, intent(in) :: sys_atom, icart
         real(dp) :: c(N_POL)
         integer :: comp

         do comp = 1, N_POL
            c(comp) = 2.0_dp*sys_atom + 0.31_dp*icart - 0.11_dp*comp**2
         end do
      end function own_column

      pure function increment(sys_atom, icart, monomer) result(c)
         !! What the presence of `monomer` adds to that column
         integer, intent(in) :: sys_atom, icart, monomer
         real(dp) :: c(N_POL)
         integer :: comp

         do comp = 1, N_POL
            c(comp) = 0.05_dp*sys_atom*monomer - 0.02_dp*icart*comp + 0.003_dp*monomer*comp
         end do
      end function increment
   end subroutine test_raman_assembly

   subroutine test_shielding_assembly(error)
      !! Shielding tensors are expanded per atom, over the terms that hold it.
      !!
      !! Three monomers of two atoms and every term through the pairs. Each
      !! term's tensors are made up so that the answer is known: an atom's
      !! shielding in a term is its own value plus one increment for each
      !! *other* monomer in the term. A two-body expansion of that is exact,
      !! so every atom must come out as its own value plus its increments
      !! from both neighbours -- which holds only if a pair's tensors land on
      !! the right system atoms with the right weights, and only the terms
      !! containing an atom touch it.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: N_MON = 3, PER = 2, N_TERMS = 6
      type(calculation_result_t), allocatable :: results(:)
      type(mbe_result_t) :: mbe_result, without
      type(system_geometry_t) :: sys_geom
      integer, allocatable :: polymers(:, :)
      real(dp) :: expected(3, 3)
      integer :: iterm, slot, mon, other, atom, sys_atom, local, j, n_in_term

      sys_geom%n_monomers = N_MON
      sys_geom%atoms_per_monomer = PER
      sys_geom%total_atoms = N_MON*PER
      allocate (sys_geom%element_numbers(N_MON*PER), sys_geom%coordinates(3, N_MON*PER))
      sys_geom%element_numbers = 1
      sys_geom%coordinates = 0.0_dp

      allocate (polymers(N_TERMS, 2), results(N_TERMS))
      polymers = 0
      polymers(1, 1) = 1
      polymers(2, 1) = 2
      polymers(3, 1) = 3
      polymers(4, 1:2) = [1, 2]
      polymers(5, 1:2) = [1, 3]
      polymers(6, 1:2) = [2, 3]
      do iterm = 1, N_TERMS
         n_in_term = count(polymers(iterm, :) > 0)
         results(iterm)%has_energy = .true.
         results(iterm)%energy%scf = -1.0_dp*n_in_term
         allocate (results(iterm)%nmr_shielding(3, 3, PER*n_in_term))
         local = 0
         do slot = 1, n_in_term
            mon = polymers(iterm, slot)
            do atom = 1, PER
               local = local + 1
               sys_atom = (mon - 1)*PER + atom
               results(iterm)%nmr_shielding(:, :, local) = own_value(sys_atom)
               do j = 1, n_in_term
                  other = polymers(iterm, j)
                  if (other /= mon) results(iterm)%nmr_shielding(:, :, local) = &
                     results(iterm)%nmr_shielding(:, :, local) + increment(sys_atom, other)
               end do
            end do
         end do
      end do

      call compute_mbe(polymers, int(N_TERMS, int64), 2, results, mbe_result, sys_geom)
      call check(error, allocated(mbe_result%nmr_shielding), &
                 "the shieldings were not assembled")
      if (allocated(error)) return
      do mon = 1, N_MON
         do atom = 1, PER
            sys_atom = (mon - 1)*PER + atom
            expected = own_value(sys_atom)
            do other = 1, N_MON
               if (other /= mon) expected = expected + increment(sys_atom, other)
            end do
            call check(error, maxval(abs(mbe_result%nmr_shielding(:, :, sys_atom) - expected)) &
                       < 1.0e-12_dp, "an atom's assembled shielding is wrong")
            if (allocated(error)) return
         end do
      end do
      ! Not symmetric going in, so not symmetrised coming out.
      call check(error, abs(mbe_result%nmr_shielding(1, 2, 1) &
                            - mbe_result%nmr_shielding(2, 1, 1)) > 1.0e-3_dp, &
                 "the assembled tensor was symmetrised")
      if (allocated(error)) return

      ! One term without its tensors and nothing is assembled: a partial sum
      ! would be the shielding of no system.
      deallocate (results(5)%nmr_shielding)
      call compute_mbe(polymers, int(N_TERMS, int64), 2, results, without, sys_geom)
      call check(error,.not. allocated(without%nmr_shielding), &
                 "shieldings were assembled from an incomplete set of terms")

   contains

      pure function own_value(sys_atom) result(t)
         !! An atom's shielding alone, different in every element
         integer, intent(in) :: sys_atom
         real(dp) :: t(3, 3)
         integer :: x, y

         do y = 1, 3
            do x = 1, 3
               t(x, y) = 30.0_dp*sys_atom + 1.0_dp*x - 0.37_dp*y**2
            end do
         end do
      end function own_value

      pure function increment(sys_atom, monomer) result(t)
         !! What the presence of `monomer` adds to an atom's shielding
         integer, intent(in) :: sys_atom, monomer
         real(dp) :: t(3, 3)
         integer :: x, y

         do y = 1, 3
            do x = 1, 3
               t(x, y) = 0.1_dp*sys_atom*monomer + 0.013_dp*x*monomer - 0.007_dp*y*sys_atom
            end do
         end do
      end function increment
   end subroutine test_shielding_assembly

   subroutine test_pair_property_assembly(error)
      !! Bond orders and the quasi-atomic bond index are expanded per atom pair.
      !!
      !! Three monomers of two atoms and every term through the pairs, as in
      !! the shielding test. A pair's value in a term is its own value plus one
      !! increment for each monomer in the term that holds neither atom. A
      !! pair split between two monomers is then in exactly one dimer and comes
      !! out as its own value; a pair inside a monomer comes out as its own
      !! value plus the increments from both other monomers. The own values are
      !! not symmetric, so a transposed map fails too. Both matrices go through
      !! the same path, so the bond index is given different numbers to show
      !! the two are not crossed.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: N_MON = 3, PER = 2, N_TERMS = 6, N_ATOMS = N_MON*PER
      type(calculation_result_t), allocatable :: results(:)
      type(mbe_result_t) :: mbe_result, partial, mixed
      type(system_geometry_t) :: sys_geom
      integer, allocatable :: polymers(:, :), atoms_of(:)
      real(dp) :: expected
      integer :: iterm, slot, mon, a, b, i, j, n_in_term, other, mon_a, mon_b

      sys_geom%n_monomers = N_MON
      sys_geom%atoms_per_monomer = PER
      sys_geom%total_atoms = N_ATOMS
      allocate (sys_geom%element_numbers(N_ATOMS), sys_geom%coordinates(3, N_ATOMS))
      sys_geom%element_numbers = 1
      sys_geom%coordinates = 0.0_dp

      allocate (polymers(N_TERMS, 2), results(N_TERMS))
      polymers = 0
      polymers(1, 1) = 1
      polymers(2, 1) = 2
      polymers(3, 1) = 3
      polymers(4, 1:2) = [1, 2]
      polymers(5, 1:2) = [1, 3]
      polymers(6, 1:2) = [2, 3]
      do iterm = 1, N_TERMS
         n_in_term = count(polymers(iterm, :) > 0)
         results(iterm)%has_energy = .true.
         results(iterm)%energy%scf = -1.0_dp*n_in_term
         ! The term's atoms in its own order, monomer by monomer
         allocate (atoms_of(PER*n_in_term))
         do slot = 1, n_in_term
            do a = 1, PER
               atoms_of((slot - 1)*PER + a) = (polymers(iterm, slot) - 1)*PER + a
            end do
         end do
         allocate (results(iterm)%bond_orders(PER*n_in_term, PER*n_in_term))
         allocate (results(iterm)%quao_rows%atom_bond_index(PER*n_in_term, PER*n_in_term))
         do j = 1, PER*n_in_term
            do i = 1, PER*n_in_term
               a = atoms_of(i)
               b = atoms_of(j)
               results(iterm)%bond_orders(i, j) = in_term(a, b, polymers(iterm, 1:n_in_term))
               results(iterm)%quao_rows%atom_bond_index(i, j) = &
                  2.0_dp*in_term(a, b, polymers(iterm, 1:n_in_term)) + 0.5_dp
            end do
         end do
         results(iterm)%bond_order_scheme = "mayer"
         results(iterm)%analysis_density = "scf"
         results(iterm)%has_bond_orders = .true.
         results(iterm)%has_quao_rows = .true.
         deallocate (atoms_of)
      end do

      call compute_mbe(polymers, int(N_TERMS, int64), 2, results, mbe_result, sys_geom)
      call check(error, allocated(mbe_result%bond_orders), "the bond orders were not assembled")
      if (allocated(error)) return
      call check(error, allocated(mbe_result%quao_bond_index), &
                 "the quasi-atomic bond index was not assembled")
      if (allocated(error)) return
      call check(error, trim(mbe_result%bond_order_scheme) == "mayer", &
                 "the assembled scheme is not the terms'")
      if (allocated(error)) return

      do b = 1, N_ATOMS
         do a = 1, N_ATOMS
            mon_a = (a - 1)/PER + 1
            mon_b = (b - 1)/PER + 1
            expected = own_value(a, b)
            if (mon_a == mon_b) then
               do other = 1, N_MON
                  if (other /= mon_a) expected = expected + increment(a, b, other)
               end do
            end if
            call check(error, abs(mbe_result%bond_orders(a, b) - expected) < 1.0e-12_dp, &
                       "an assembled bond order is wrong")
            if (allocated(error)) return
            ! The bond index is affine in the same value, and an affine map's
            ! constant cancels through the expansion's weights (they sum to one)
            call check(error, abs(mbe_result%quao_bond_index(a, b) - (2.0_dp*expected + 0.5_dp)) &
                       < 1.0e-12_dp, "an assembled bond index is wrong")
            if (allocated(error)) return
         end do
      end do

      ! One term without its matrix, and nothing is assembled
      deallocate (results(5)%bond_orders)
      results(5)%has_bond_orders = .false.
      call compute_mbe(polymers, int(N_TERMS, int64), 2, results, partial, sys_geom)
      call check(error,.not. allocated(partial%bond_orders), &
                 "bond orders were assembled from an incomplete set of terms")
      if (allocated(error)) return
      call check(error, allocated(partial%quao_bond_index), &
                 "a missing bond-order matrix stopped the bond index too")
      if (allocated(error)) return

      ! Every term with one, but not all of one scheme: nothing
      results(5)%bond_orders = results(4)%bond_orders
      results(5)%has_bond_orders = .true.
      results(5)%bond_order_scheme = "wiberg_lowdin"
      call compute_mbe(polymers, int(N_TERMS, int64), 2, results, mixed, sys_geom)
      call check(error,.not. allocated(mixed%bond_orders), &
                 "bond orders of two schemes were summed")

   contains

      pure function in_term(a, b, monomers) result(v)
         !! The pair's value in a term holding `monomers`
         integer, intent(in) :: a, b, monomers(:)
         real(dp) :: v
         integer :: k

         v = own_value(a, b)
         do k = 1, size(monomers)
            if (monomers(k) /= (a - 1)/PER + 1 .and. monomers(k) /= (b - 1)/PER + 1) &
               v = v + increment(a, b, monomers(k))
         end do
      end function in_term

      pure function own_value(a, b) result(v)
         !! A pair's value alone; not symmetric
         integer, intent(in) :: a, b
         real(dp) :: v

         v = 0.1_dp*a + 0.01_dp*b**2
      end function own_value

      pure function increment(a, b, monomer) result(v)
         !! What the presence of `monomer` adds to a pair
         integer, intent(in) :: a, b, monomer
         real(dp) :: v

         v = 0.003_dp*a*monomer - 0.0007_dp*b
      end function increment
   end subroutine test_pair_property_assembly

end module test_mqc_mbe

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_mbe, only: collect_mqc_mbe_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0

   testsuites = [ &
                new_testsuite("mqc_mbe", collect_mqc_mbe_tests) &
                ]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if

end program tester
