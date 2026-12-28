!! Unit tests for DIIS subspace acceleration
module test_mqc_diis
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp, int64
   use mqc_diis, only: diis_state_t, ACCEL_DIIS, ACCEL_EDIIS, ACCEL_ADIIS
   use mqc_error, only: error_t
   use mqc_ediis, only: simplex_quadratic_min, ediis_coefficients, adiis_coefficients
   implicit none

   !! How far the ring-buffer extrapolation may sit from the reference one.
   !! Not zero: see test_vs_reference. Observed rounding is 1.3e-16 relative.
   real(dp), parameter :: REFERENCE_TOL = 1.0e-12_dp
   private

   public :: collect_mqc_diis

contains

   subroutine collect_mqc_diis(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("diis_no_extrapolation_below_two", test_below_two), &
                  new_unittest("diis_zero_error_reproduces_fock", test_zero_error), &
                  new_unittest("diis_coefficients_sum_to_one", test_coeffs_sum), &
                  new_unittest("diis_ring_evicts_oldest", test_ring_evicts), &
                  new_unittest("diis_matches_reference_algorithm", test_vs_reference), &
                  new_unittest("diis_cached_overlap_matches_direct", test_overlap_cache), &
                  new_unittest("simplex_min_stays_on_the_simplex", test_simplex), &
                  new_unittest("adiis_keeps_the_newest_at_its_own_minimum", test_adiis_zero), &
                  new_unittest("energy_schemes_interpolate_where_diis_does_not", test_hull), &
                  new_unittest("adiis_matches_pyscf_coefficients", test_vs_pyscf), &
                  new_unittest("ediis_is_exact_for_a_linear_fock", test_ediis_exact), &
                  new_unittest("energy_based_push_without_a_density_is_rejected", &
                               test_push_needs_density) &
                  ]
   end subroutine collect_mqc_diis

   subroutine test_vs_pyscf(error)
      !! ADIIS against `pyscf.scf.diis`, coefficient by coefficient
      !!
      !! Not EDIIS: `ediis_minimize` has a factor of 4 too much on its correction
      !! term, see `test_ediis_exact`.
      !!
      !! The history below is synthetic and chosen for two properties a real
      !! one would not reliably have. `df` is markedly **non-symmetric**, so an
      !! implementation that mirrored one triangle onto the other -- the
      !! tempting thing, since the neighbouring DIIS overlap cache is symmetric
      !! -- gives different numbers here. And the answer puts a **zero** on the
      !! middle entry, which sits on the boundary of the simplex where the
      !! `x^2 / sum x^2` parameterisation is singular; a minimiser that cannot
      !! reach the boundary lands somewhere else.
      !!
      !! Reference values from pyscf 2.14, `adiis_minimize` on the same `df`.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: DF(3, 3) = reshape([ &
                                                0.990_dp, 0.930_dp, 0.765_dp, &
                                                0.650_dp, 0.635_dp, 0.550_dp, &
                                                0.355_dp, 0.4175_dp, 0.430_dp], [3, 3])
      real(dp), parameter :: ADIIS_REF(3) = [0.249999999908_dp, 0.0_dp, 0.750000000092_dp]
      real(dp), parameter :: TOL = 1.0e-6_dp
         !! Loose enough for two different minimisers reaching the same point.

      real(dp), allocatable :: c(:)
      logical :: ok
      integer :: i

      call adiis_coefficients(DF, 3, c, ok)
      call check(error, ok, "ADIIS should produce coefficients")
      if (allocated(error)) return
      do i = 1, 3
         call check(error, abs(c(i) - ADIIS_REF(i)) < TOL, "ADIIS coefficient disagrees with pyscf")
         if (allocated(error)) return
      end do
      deallocate (c)
   end subroutine test_vs_pyscf

   subroutine test_ediis_exact(error)
      !! For `F = h + G D`, as in Hartree-Fock, the model is the energy of the mixed
      !! density itself
      !!
      !! So no other mixture may have a lower energy, computed here without the
      !! model, and ADIIS, which is exact for the same reason, must agree.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: H(2) = [-1.0_dp, -0.4_dp]
      real(dp), parameter :: G(2, 2) = reshape([0.9_dp, 0.3_dp, 0.3_dp, 0.5_dp], [2, 2])
      real(dp), parameter :: D(2, 3) = reshape([2.0_dp, 0.1_dp, 0.3_dp, 1.6_dp, 0.1_dp, 0.2_dp], [2, 3])
      integer, parameter :: STEPS = 50

      real(dp), allocatable :: c(:), c_adiis(:)
      real(dp) :: df(3, 3), energies(3), lowest
      logical :: ok
      integer :: i, j

      do j = 1, 3
         energies(j) = mixed_energy(real([merge(1, 0, j == 1), merge(1, 0, j == 2), merge(1, 0, j == 3)], dp))
         do i = 1, 3
            df(i, j) = dot_product(D(:, i), H + matmul(G, D(:, j)))
         end do
      end do
      lowest = huge(1.0_dp)
      do i = 0, STEPS
         do j = 0, STEPS - i
            lowest = min(lowest, mixed_energy(real([i, j, STEPS - i - j], dp)/STEPS))
         end do
      end do

      call ediis_coefficients(energies, df, 3, c, ok)
      call check(error, ok, "EDIIS should produce coefficients")
      if (allocated(error)) return
      call check(error, count(c > 1.0e-3_dp) > 1, "the test needs a mixture as the answer")
      if (allocated(error)) return
      call check(error, mixed_energy(c) < lowest + 1.0e-10_dp, "EDIIS missed the lowest energy")
      if (allocated(error)) return
      call adiis_coefficients(df, 3, c_adiis, ok)
      call check(error, maxval(abs(c - c_adiis)) < 1.0e-5_dp, "EDIIS and ADIIS should agree")

   contains

      pure real(dp) function mixed_energy(c) result(energy)
         real(dp), intent(in) :: c(3)
         real(dp) :: mix(2)

         mix = matmul(D, c)
         energy = dot_product(mix, H + 0.5_dp*matmul(G, mix))
      end function mixed_energy

   end subroutine test_ediis_exact

   subroutine test_push_needs_density(error)
      !! An energy-based push with no density is refused, and changes nothing
      !!
      !! The history is a ring that overwrites in place, so a push that simply
      !! skipped the density would leave the *evicted* entry's density in the
      !! slot -- and the `df` update contracts that slot against every stored
      !! Fock immediately, feeding a stale density to both EDIIS and ADIIS.
      !!
      !! The rejection is therefore transactional: it happens before any state
      !! is written, so the subspace must be exactly as it was. Both halves are
      !! asserted here, because an error that still half-applied the push would
      !! be the worse failure of the two.
      type(error_type), allocatable, intent(out) :: error

      type(diis_state_t) :: acc
      type(error_t) :: err
      real(dp) :: f(2), d(2)
      integer :: before

      call acc%init(6, 2, 2, energy_based=.true.)
      f = [1.0_dp, 0.0_dp]; d = [0.8_dp, 0.1_dp]
      call acc%push(f, [0.9_dp, 0.1_dp], density=d, energy=-1.0_dp)
      before = acc%count()

      call acc%push([0.6_dp, 0.1_dp], [0.4_dp, 0.2_dp], energy=-1.2_dp, error=err)
      call check(error, err%has_error(), &
                 "an energy-based push with no density should set an error")
      if (allocated(error)) return
      call check(error, acc%count() == before, &
                 "the rejected push still changed the subspace, so it was half-applied")
      if (allocated(error)) return
      call err%clear()

      ! And the same state still accepts a well-formed push afterwards.
      call acc%push([0.2_dp, 0.3_dp], [0.1_dp, 0.3_dp], density=[0.5_dp, 0.4_dp], &
                    energy=-1.25_dp, error=err)
      call check(error,.not. err%has_error(), "a complete push should still be accepted")
      if (allocated(error)) return
      call check(error, acc%count() == before + 1, "the accepted push was not stored")
   end subroutine test_push_needs_density

   subroutine test_simplex(error)
      !! The parameterised minimisation returns a point on the simplex
      !!
      !! Non-negative and summing to one is not a property the minimiser checks
      !! for -- it is what `c_i = x_i^2 / sum x_j^2` makes unavoidable. So this
      !! is really a test that the parameterisation is the one in use, which is
      !! the thing that would silently stop being true if someone replaced the
      !! inner loop with an unconstrained solve.
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: a(3, 3), b(3)
      real(dp), allocatable :: c(:)
      integer :: i

      ! Deliberately indefinite: EDIIS's quadratic form is not positive
      ! definite either, and a solver that assumed it were would run away here.
      a = reshape([2.0_dp, -1.0_dp, 0.3_dp, &
                   -1.0_dp, -3.0_dp, 0.5_dp, &
                   0.3_dp, 0.5_dp, 1.0_dp], [3, 3])
      b = [0.5_dp, -2.0_dp, 1.0_dp]

      call simplex_quadratic_min(a, b, 3, c)
      call check(error, abs(sum(c) - 1.0_dp) < 1.0e-12_dp, "coefficients must sum to one")
      if (allocated(error)) return
      do i = 1, 3
         call check(error, c(i) >= -1.0e-14_dp, "coefficients must be non-negative")
         if (allocated(error)) return
      end do
   end subroutine test_simplex

   subroutine test_adiis_zero(error)
      !! ADIIS at its own zero puts everything on the newest entry
      !!
      !! Both the linear and quadratic parts of the ADIIS model vanish at
      !! `c = (0, ..., 1)`, so when no mixture can lower it the answer must be
      !! "keep what was just built". That is the sign convention's only
      !! observable consequence, and getting it backwards -- which is easy,
      !! since the model is written as a difference against the newest -- gives
      !! a scheme that runs away from the current point every iteration.
      type(error_type), allocatable, intent(out) :: error
      type(diis_state_t) :: acc
      real(dp) :: f(4), d(4)
      real(dp), allocatable :: probe(:)
      logical :: ok
      integer :: i

      call acc%init(6, 4, 4, energy_based=.true.)
      ! Two entries whose densities and Focks are identical: no mixture can
      ! improve on the newest, because every entry is the newest.
      f = [1.0_dp, 0.2_dp, 0.2_dp, 1.5_dp]
      d = [0.9_dp, 0.1_dp, 0.1_dp, 0.4_dp]
      do i = 1, 2
         call acc%push(f, f, density=d, energy=-1.0_dp)
      end do

      allocate (probe(4))
      probe = 0.0_dp
      call acc%extrapolate_with(ACCEL_ADIIS, probe, ok)
      call check(error, ok, "ADIIS should produce coefficients")
      if (allocated(error)) then
         call acc%destroy(); return
      end if
      ! Every stored Fock is the same, so any simplex point reproduces it --
      ! what is being checked is that the result is that Fock and not a
      ! runaway multiple of it.
      call check(error, maxval(abs(probe - f)) < 1.0e-10_dp, &
                 "ADIIS should return the Fock it was given")
      call acc%destroy()
      deallocate (probe)
   end subroutine test_adiis_zero

   subroutine test_hull(error)
      !! The energy schemes stay inside the hull; DIIS need not
      !!
      !! This is the property the pair exists for. DIIS coefficients are only
      !! constrained to sum to one, so the extrapolate can land outside the
      !! range of the Fock matrices it was built from -- which is what makes it
      !! fast at the end and dangerous at the start. EDIIS and ADIIS are convex
      !! combinations and cannot.
      type(error_type), allocatable, intent(out) :: error
      type(diis_state_t) :: acc
      real(dp) :: f1(2), f2(2), f3(2), d1(2), d2(2), d3(2), lo, hi
      real(dp), allocatable :: p(:)
      logical :: ok

      call acc%init(6, 2, 2, energy_based=.true.)
      f1 = [1.0_dp, 0.0_dp]; d1 = [0.8_dp, 0.1_dp]
      f2 = [0.6_dp, 0.1_dp]; d2 = [0.7_dp, 0.2_dp]
      f3 = [0.2_dp, 0.3_dp]; d3 = [0.5_dp, 0.4_dp]
      call acc%push(f1, [0.9_dp, 0.1_dp], density=d1, energy=-1.00_dp)
      call acc%push(f2, [0.4_dp, 0.2_dp], density=d2, energy=-1.20_dp)
      call acc%push(f3, [0.1_dp, 0.3_dp], density=d3, energy=-1.25_dp)

      lo = min(f1(1), f2(1), f3(1))
      hi = max(f1(1), f2(1), f3(1))

      allocate (p(2))
      p = 0.0_dp
      call acc%extrapolate_with(ACCEL_EDIIS, p, ok)
      call check(error, ok, "EDIIS should produce coefficients")
      if (.not. allocated(error)) &
         call check(error, p(1) >= lo - 1.0e-12_dp .and. p(1) <= hi + 1.0e-12_dp, &
                    "EDIIS must interpolate, not extrapolate")
      if (.not. allocated(error)) then
         p = 0.0_dp
         call acc%extrapolate_with(ACCEL_ADIIS, p, ok)
         call check(error, ok, "ADIIS should produce coefficients")
      end if
      if (.not. allocated(error)) &
         call check(error, p(1) >= lo - 1.0e-12_dp .and. p(1) <= hi + 1.0e-12_dp, &
                    "ADIIS must interpolate, not extrapolate")
      call acc%destroy()
      deallocate (p)
   end subroutine test_hull

   subroutine test_below_two(error)
      !! A single stored vector cannot be extrapolated; fock must be untouched
      type(error_type), allocatable, intent(out) :: error
      type(diis_state_t) :: diis
      real(dp) :: fock(4), before(4)
      logical :: ok

      call diis%init(max_vectors=4, n_fock=4, n_error=4)
      fock = [1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp]
      before = fock

      call diis%extrapolate(fock, ok)
      call check(error,.not. ok, "extrapolated with an empty subspace")
      if (allocated(error)) return
      call check(error, all(fock == before), "fock modified with an empty subspace")
      if (allocated(error)) return

      call diis%push(fock, [1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp])
      call diis%extrapolate(fock, ok)
      call check(error,.not. ok, "extrapolated with one stored vector")
      if (allocated(error)) return
      call check(error, all(fock == before), "fock modified with one stored vector")

      call diis%destroy()
   end subroutine test_below_two

   subroutine test_zero_error(error)
      !! With one exactly-converged entry among others, DIIS should land on it
      type(error_type), allocatable, intent(out) :: error
      type(diis_state_t) :: diis
      real(dp) :: fock(3), target_fock(3)
      logical :: ok

      call diis%init(max_vectors=4, n_fock=3, n_error=3)

      call diis%push([1.0_dp, 1.0_dp, 1.0_dp], [1.0_dp, 0.0_dp, 0.0_dp])
      call diis%push([2.0_dp, 2.0_dp, 2.0_dp], [0.0_dp, 1.0_dp, 0.0_dp])
      target_fock = [7.0_dp, 8.0_dp, 9.0_dp]
      call diis%push(target_fock, [1.0e-12_dp, 0.0_dp, 0.0_dp])

      fock = 0.0_dp
      call diis%extrapolate(fock, ok)
      call check(error, ok, "extrapolation failed")
      if (allocated(error)) return
      call check(error, maxval(abs(fock - target_fock)) < 1.0e-6_dp, &
                 "did not converge onto the near-zero-error entry")

      call diis%destroy()
   end subroutine test_zero_error

   subroutine test_coeffs_sum(error)
      !! The DIIS constraint is sum(c) = 1, so extrapolating a constant history
      !! must return that constant
      type(error_type), allocatable, intent(out) :: error
      type(diis_state_t) :: diis
      integer, parameter :: NF = 5, NPUSH = 4
      real(dp) :: fock(NF), e_in(NF, NPUSH)
      real(dp), parameter :: CONSTANT = 3.25_dp
      logical :: ok
      integer :: i

      ! Errors must be linearly independent or B is singular by construction --
      ! a fixed pattern like [i, 1/i, c, -i, c] spans only three dimensions no
      ! matter how many vectors you push.
      call fill_pseudorandom(e_in, 7)

      call diis%init(max_vectors=6, n_fock=NF, n_error=NF)
      do i = 1, NPUSH
         call diis%push(spread(CONSTANT, 1, NF), e_in(:, i))
      end do

      fock = 0.0_dp
      call diis%extrapolate(fock, ok)
      call check(error, ok, "extrapolation failed")
      if (allocated(error)) return
      call check(error, maxval(abs(fock - CONSTANT)) < 1.0e-10_dp, &
                 "coefficients do not sum to one")

      call diis%destroy()
   end subroutine test_coeffs_sum

   subroutine test_ring_evicts(error)
      !! Pushing past capacity must drop the oldest entry, not corrupt the ring
      !!
      !! Checked by equivalence rather than by bounding the result: DIIS
      !! coefficients are not convex, so an extrapolation may legitimately fall
      !! outside the range of the surviving entries. A history wrapped many
      !! times must instead be indistinguishable from one holding only the last
      !! max_vectors entries.
      type(error_type), allocatable, intent(out) :: error
      type(diis_state_t) :: wrapped, fresh
      integer, parameter :: NF = 6, NMAX = 3, NPUSH = 10
      real(dp) :: f_in(NF, NPUSH), e_in(NF, NPUSH)
      real(dp) :: fock_wrapped(NF), fock_fresh(NF)
      logical :: ok_wrapped, ok_fresh
      integer :: i

      call fill_pseudorandom(f_in, 17)
      call fill_pseudorandom(e_in, 23)

      call wrapped%init(max_vectors=NMAX, n_fock=NF, n_error=NF)
      do i = 1, NPUSH
         call wrapped%push(f_in(:, i), e_in(:, i))
      end do

      call fresh%init(max_vectors=NMAX, n_fock=NF, n_error=NF)
      do i = NPUSH - NMAX + 1, NPUSH
         call fresh%push(f_in(:, i), e_in(:, i))
      end do

      call check(error, wrapped%count() == NMAX, "subspace grew past max_vectors")
      if (allocated(error)) return

      fock_wrapped = 0.0_dp
      fock_fresh = 0.0_dp
      call wrapped%extrapolate(fock_wrapped, ok_wrapped)
      call fresh%extrapolate(fock_fresh, ok_fresh)

      call check(error, ok_wrapped .and. ok_fresh, "extrapolation failed")
      if (allocated(error)) return
      call check(error, all(fock_wrapped == fock_fresh), &
                 "wrapped history differs from the last max_vectors entries")

      call wrapped%destroy()
      call fresh%destroy()
   end subroutine test_ring_evicts

   subroutine test_vs_reference(error)
      !! Against the shift-the-history, rebuild-B implementation the SCF driver
      !! used before the ring buffer and cached overlaps.
      !!
      !! Agreement is to a tolerance, not bit-for-bit. It was written as
      !! `all(fock == fock_ref)`, which is not a property any compiler
      !! guarantees: the two solves are the same algorithm compiled separately,
      !! so a pivot comparison or a vectorised inner loop can round differently.
      !! The deviation is one ulp -- 2.8e-17 on a Fock element of 0.21 -- and
      !! whether it appears depends on the optimisation level. Release and Debug
      !! failed, RelWithDebInfo passed, which is why this reproduced in CI and
      !! not on a developer's machine.
      !!
      !! The B matrix itself *is* compared bit-for-bit, in
      !! diis_cached_overlap_matches_direct, and that is legitimate: the cached
      !! and direct overlaps are the same expression over the same data. It is
      !! only the solve that cannot be held to it.
      type(error_type), allocatable, intent(out) :: error
      type(diis_state_t) :: diis
      integer, parameter :: NF = 12, NE = 12, NMAX = 4, NPUSH = 9
      real(dp) :: fock(NF), fock_ref(NF)
      real(dp) :: f_in(NF, NPUSH), e_in(NE, NPUSH)
      real(dp) :: hist_f(NF, NMAX), hist_e(NE, NMAX)
      integer :: n_stored, step, i
      logical :: ok, ok_ref
      real(dp) :: deviation, scale

      call fill_pseudorandom(f_in, 11)
      call fill_pseudorandom(e_in, 29)

      call diis%init(max_vectors=NMAX, n_fock=NF, n_error=NE)
      n_stored = 0

      do step = 1, NPUSH
         call diis%push(f_in(:, step), e_in(:, step))

         ! Reference: shift down when full, append at the end
         if (n_stored < NMAX) then
            n_stored = n_stored + 1
         else
            hist_f(:, 1:NMAX - 1) = hist_f(:, 2:NMAX)
            hist_e(:, 1:NMAX - 1) = hist_e(:, 2:NMAX)
         end if
         hist_f(:, n_stored) = f_in(:, step)
         hist_e(:, n_stored) = e_in(:, step)

         fock = 0.0_dp
         call diis%extrapolate(fock, ok)
         call reference_extrapolate(hist_f, hist_e, n_stored, fock_ref, ok_ref)

         call check(error, ok .eqv. ok_ref, "solvability disagrees at step "//itoa(step))
         if (allocated(error)) return
         if (ok) then
            deviation = maxval(abs(fock - fock_ref))
            scale = max(1.0_dp, maxval(abs(fock_ref)))
            ! Tight enough that a real change in the extrapolation is caught --
            ! four orders above the observed rounding, four below anything that
            ! would move an SCF.
            call check(error, deviation <= REFERENCE_TOL*scale, &
                       "extrapolated Fock differs from reference at step "// &
                       itoa(step)//" by "//dtoa(deviation))
            if (allocated(error)) return
         end if
      end do

      call diis%destroy()
   end subroutine test_vs_reference

   subroutine test_overlap_cache(error)
      !! The incrementally maintained overlap must equal a direct recomputation
      type(error_type), allocatable, intent(out) :: error
      type(diis_state_t) :: diis
      integer, parameter :: NE = 7, NMAX = 3, NPUSH = 8
      real(dp) :: e_in(NE, NPUSH), f_in(NE, NPUSH)
      real(dp) :: direct
      integer :: step, i, j, si, sj

      call fill_pseudorandom(e_in, 5)
      call fill_pseudorandom(f_in, 13)

      call diis%init(max_vectors=NMAX, n_fock=NE, n_error=NE)
      do step = 1, NPUSH
         call diis%push(f_in(:, step), e_in(:, step))
      end do

      do i = 1, diis%count()
         do j = 1, diis%count()
            si = modulo(diis%newest - diis%count() + i - 1, diis%max_vectors) + 1
            sj = modulo(diis%newest - diis%count() + j - 1, diis%max_vectors) + 1
            direct = sum(diis%error_history(:, si)*diis%error_history(:, sj))
            call check(error, diis%overlap(si, sj) == direct, &
                       "cached overlap differs from direct recomputation")
            if (allocated(error)) return
         end do
      end do

      call diis%destroy()
   end subroutine test_overlap_cache

   subroutine reference_extrapolate(hist_f, hist_e, n_stored, fock, ok)
      !! The pre-refactor algorithm, kept verbatim as the comparison target
      real(dp), intent(in) :: hist_f(:, :), hist_e(:, :)
      integer, intent(in) :: n_stored
      real(dp), intent(out) :: fock(:)
      logical, intent(out) :: ok

      real(dp), allocatable :: b_matrix(:, :), augmented(:, :), coefficients(:)
      integer :: n, i, j, pivot_row
      real(dp) :: pivot, factor

      ok = .false.
      fock = 0.0_dp
      if (n_stored < 2) return

      allocate (b_matrix(n_stored + 1, n_stored + 1))
      b_matrix = -1.0_dp
      b_matrix(n_stored + 1, n_stored + 1) = 0.0_dp
      do i = 1, n_stored
         do j = 1, n_stored
            b_matrix(i, j) = sum(hist_e(:, i)*hist_e(:, j))
         end do
      end do

      n = size(b_matrix, 1)
      allocate (augmented(n, n + 1), coefficients(n))
      augmented(:, 1:n) = b_matrix
      augmented(:, n + 1) = 0.0_dp
      augmented(n, n + 1) = -1.0_dp
      ok = .true.

      do i = 1, n
         pivot_row = i
         do j = i + 1, n
            if (abs(augmented(j, i)) > abs(augmented(pivot_row, i))) pivot_row = j
         end do
         if (pivot_row /= i) augmented([i, pivot_row], :) = augmented([pivot_row, i], :)
         pivot = augmented(i, i)
         if (abs(pivot) < 1.0e-14_dp) then
            ok = .false.
            return
         end if
         do j = i + 1, n
            factor = augmented(j, i)/pivot
            augmented(j, i:n + 1) = augmented(j, i:n + 1) - factor*augmented(i, i:n + 1)
         end do
      end do

      do i = n, 1, -1
         coefficients(i) = (augmented(i, n + 1) - &
                            sum(augmented(i, i + 1:n)*coefficients(i + 1:n)))/augmented(i, i)
      end do

      do i = 1, n_stored
         fock = fock + coefficients(i)*hist_f(:, i)
      end do
   end subroutine reference_extrapolate

   subroutine fill_pseudorandom(a, seed)
      !! Deterministic filler; a fixed stream keeps the reference comparison
      !! reproducible without depending on random_number's implementation
      real(dp), intent(out) :: a(:, :)
      integer, intent(in) :: seed
      integer :: i, j
      integer(int64) :: state
      integer(int64), parameter :: MULTIPLIER = 1103515245_int64
      integer(int64), parameter :: INCREMENT = 12345_int64
      integer(int64), parameter :: MODULUS = 2147483648_int64

      state = int(seed, int64)
      do j = 1, size(a, 2)
         do i = 1, size(a, 1)
            state = modulo(MULTIPLIER*state + INCREMENT, MODULUS)
            a(i, j) = real(state, dp)/real(MODULUS, dp) - 0.5_dp
         end do
      end do
   end subroutine fill_pseudorandom

   pure function itoa(i) result(s)
      integer, intent(in) :: i
      character(len=12) :: s
      write (s, "(i0)") i
   end function itoa

   pure function dtoa(x) result(s)
      !! So a failure reports how far off it was, not merely that it was
      real(dp), intent(in) :: x
      character(len=12) :: s
      write (s, "(es12.4)") x
   end function dtoa

end module test_mqc_diis

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_diis, only: collect_mqc_diis
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0

   testsuites = [ &
                new_testsuite("mqc_diis", collect_mqc_diis) &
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
