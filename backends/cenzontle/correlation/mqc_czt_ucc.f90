!! Unrestricted, density-fitted coupled cluster in spatial orbitals
module mqc_czt_ucc
   !! RI-CCSD and RI-CCSD(T) over an unrestricted Hartree-Fock reference.
   !!
   !! `mqc_czt_rcc` with the spin adaptation taken out: alpha and beta orbitals
   !! differ, so the doubles come in three blocks, alpha-alpha, alpha-beta and
   !! beta-beta, and every integral is one of a pair of spins. `mqc_czt_cc` does
   !! the same physics in spin orbitals at sixteen times the storage, and is
   !! where conventional integrals over an open shell still go.
   !!
   !! **Equations.** Stanton, Gauss, Watts and Bartlett, JCP 94, 4334 (1991), the
   !! ones `mqc_czt_cc` follows, with the singles absorbed into the integrals as
   !! Koch, Christiansen, Kobayashi, Jorgensen and Helgaker do, CPL 228, 233
   !! (1994), and DePrince and Sherrill for fitted integrals, JCTC 9, 2687
   !! (2013): an occupied ket index and a virtual bra index each pick up a
   !! singles term,
   !!
   !!     i~ = i + sum_c t(c,i) c        a~ = a - sum_k t(a,k) k
   !!
   !! and what is left is the CCD equations over those. With a fitted tensor the
   !! substitution is three small products an auxiliary function. The spin
   !! integration is this module's own; `ucc_iteration` and what it calls state
   !! each term as it was integrated.
   !!
   !! **Notation.** As `mqc_czt_ucc_blocks`: spin 1 is alpha and spin 2 beta,
   !! integrals are chemists', amplitudes run `t2(a, i, b, j)`. In a mixed block
   !! lower case is alpha and upper beta. `S(ai,P)` and the like are matrices
   !! over a pair and an auxiliary function.
   !!
   !! **Canonical orbitals are assumed** in each spin: the Fock matrix is the
   !! orbital energies, and `f_ov` vanishes. An ROHF reference breaks that.
   !!
   !! **What is not held.** `(vv|vv)`: the ladder assembles it for a few virtuals at
   !! a time, `LADDER_ROWS` pairs or one virtual's.
   use pic_types, only: dp, int64
   use pic_blas_interfaces, only: pic_dgemm_x
   use mqc_timing, only: timing_report_t
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_diis, only: diis_state_t
   use mqc_tensor_contract, only: contract
   use mqc_czt_integrals, only: czt_molecule_t
   use mqc_czt_gemm_threads, only: gemm_tiled
   use mqc_czt_rcc, only: copy_flat
   use mqc_czt_ucc_blocks, only: ucc_spin_t, ucc_integrals_t, build_ucc_spin, &
                                 build_ucc_integrals, ucc_megabytes, full_pair, &
                                 strict_pair, unpack_symmetric
   use mqc_czt_ucc_triples, only: ucc_triples
   use pic_logger, only: logger => global_logger
   use mqc_convergence_report, only: convergence_header, convergence_footer
   use mqc_program_limits, only: MAX_LINE_LENGTH
   implicit none
   private

   public :: ucc_result_t
   public :: run_czt_uccsd
   public :: ucc_ladder_prefers_direct   !! Exported so a test can assert which ladder ran

   integer, parameter :: AUX_CHUNKS = 32
      !! Pieces the sums over auxiliary functions are cut into. Fixed, and not
      !! the thread count, so those sums do not depend on it.

   integer, parameter :: LADDER_ROWS = 256
      !! Fewest rows a batch of a ladder forms at once, when that many are left.
      !! Every batch is a few parallel regions, and one virtual at a time gave the
      !! BLAS blocks too thin to be worth them.

   real(dp), parameter :: ASSEMBLED_COST = 1.3_dp
      !! Time of a multiplication in the ladder that assembles (ac|bd), over one
      !! in `direct_ladder`
   ! Measured at 1.2 to 1.4 on one thread of a Xeon with OpenBLAS, 45 to 100
   ! virtuals and 3 to 7 occupied orbitals of a spin.

   integer, parameter :: DEFAULT_DIIS = 8

   character(len=*), parameter :: STAGE_LADDER = "particle ladder"
   character(len=*), parameter :: STAGE_LADDER_T1 = "ladder, singles part"
   character(len=*), parameter :: STAGE_RINGS = "ring terms"
   character(len=*), parameter :: STAGE_REST = "dressing and the rest"
   character(len=*), parameter :: STAGE_DIIS = "DIIS and energy"

   type :: ucc_result_t
      !! What a converged calculation leaves behind, named as `rcc_result_t`'s are
      real(dp) :: e_singles = 0.0_dp
      real(dp) :: e_doubles = 0.0_dp
      real(dp) :: e_triples = 0.0_dp   !! (T), zero unless it was asked for
      real(dp) :: e_mp2 = 0.0_dp       !! From these same integrals, the starting amplitudes'
      real(dp) :: e_correlation = 0.0_dp
      integer :: iterations = 0
      logical :: converged = .false.
   end type ucc_result_t

   type :: spin_amplitudes_t
      !! One spin's singles and same-spin doubles
      real(dp), allocatable :: t1(:, :)           !! (a, i)
      real(dp), allocatable :: t2(:, :, :, :)     !! (a, i, b, j), antisymmetric in each pair
      real(dp), allocatable :: pairs(:, :)        !! The same over (ab, ij), a > b and i > j
   end type spin_amplitudes_t

   type :: spin_work_t
      !! One spin's intermediates, allocated once for the whole calculation
      real(dp), allocatable :: q(:, :)      !! (ai, P), sum_ck t2(a,i,c,k) B(ck,P), both spins of ck
      real(dp), allocatable :: bt_oo(:, :)  !! (ki, P), B with i dressed
      real(dp), allocatable :: s(:, :)      !! (ai, P), B with a and i dressed, plus `q`
      real(dp), allocatable :: fov(:, :)    !! (c, k)
      real(dp), allocatable :: foo(:, :)    !! (k, i), orbital energies left out
      real(dp), allocatable :: fvv(:, :)    !! (a, c), orbital energies left out
      real(dp), allocatable :: r1(:, :)     !! (a, i), the singles residual
      real(dp), allocatable :: h(:, :, :, :)   !! The doubles residual before antisymmetrising
      real(dp), allocatable :: x(:, :, :, :)   !! (c, k, b, j), exchange ring intermediate
      real(dp), allocatable :: vt(:, :, :, :)  !! (c, k, b, j), sum_dl (kd|lc) t2(d,l,b,j)
      real(dp), allocatable :: y(:, :)      !! (ab, ij), the ladders
      real(dp), allocatable :: z(:, :)      !! (b k, ij), the ladder's singles part
      real(dp), allocatable :: hole(:, :)   !! (kl, ij), sum_{c>d} <kl||cd> t2
   end type spin_work_t

   type :: ucc_work_t
      !! Intermediates of the mixed-spin doubles, and both spins' own
      !!
      !! Kept between iterations for the reason `rcc_scratch_t` is.
      type(spin_work_t) :: spin(2)
      real(dp), allocatable :: r(:, :, :, :)    !! (a, i, B, J), the residual
      real(dp), allocatable :: x(:, :)          !! (B a, i J), the amplitudes as the ladder takes them
      real(dp), allocatable :: y(:, :)          !! (B a, i J), the ladders
      real(dp), allocatable :: hole(:, :)       !! (k L, i J), sum_cD (kc|LD) t2(c,i,D,J)
      real(dp), allocatable :: z_a(:, :)        !! (B k, i J)
      real(dp), allocatable :: z_b(:, :)        !! (L a, i J)
      real(dp), allocatable :: cross_t(:, :, :, :)   !! (a, J, B, i), t2(a,i,B,J)
      real(dp), allocatable :: cross_x(:, :, :, :)   !! (C, k, B, i)
      real(dp), allocatable :: cross_k(:, :, :, :)   !! (c, K, a, J)
      real(dp), allocatable :: cross_r(:, :, :, :)   !! (a, J, B, i)
   end type ucc_work_t

contains

   !===========================================================================
   ! Driver
   !===========================================================================

   subroutine run_czt_uccsd(mol, aux, coeff_a, coeff_b, energies_a, energies_b, &
                            n_occ_a, n_occ_b, frozen, max_iter, energy_tol, want_triples, &
                            verbose, result, error, diis_vectors)
      !! Drive unrestricted RI-CCSD, and optionally (T), to convergence
      !!
      !! Either spin may have no active occupied orbitals, or no virtual ones:
      !! its blocks are then empty and contribute nothing.
      type(czt_molecule_t), intent(in) :: mol
      type(czt_molecule_t), intent(in) :: aux                 !! Every integral is fitted in it
      real(dp), intent(in) :: coeff_a(:, :), coeff_b(:, :)    !! (n_ao, n_mo), canonical UHF
      real(dp), intent(in) :: energies_a(:), energies_b(:)    !! (n_mo), hartree
      integer, intent(in) :: n_occ_a, n_occ_b                 !! Occupied counts, core included
      integer, intent(in) :: frozen                           !! Core orbitals left out of each spin
      integer, intent(in) :: max_iter
      real(dp), intent(in) :: energy_tol
      logical, intent(in) :: want_triples
      logical, intent(in) :: verbose
      type(ucc_result_t), intent(out) :: result
      type(error_t), intent(inout) :: error
      integer, intent(in), optional :: diis_vectors

      type(ucc_spin_t) :: sp(2)
      type(ucc_integrals_t) :: ints
      type(spin_amplitudes_t) :: amp(2)
      type(ucc_work_t) :: work
      type(diis_state_t) :: diis
      type(timing_report_t) :: clk, parts
      real(dp), allocatable :: t2ab(:, :, :, :), flat(:), step(:)
      real(dp) :: e_corr, e_old, de, t_iter
      character(len=MAX_LINE_LENGTH) :: line
      character(len=*), parameter :: STAGE_ITER = "UCCSD iterations"
      logical :: extrapolated
      integer :: iter, diis_size, n_flat

      call check_arguments(coeff_a, coeff_b, energies_a, energies_b, n_occ_a, n_occ_b, &
                           frozen, error)
      if (error%has_error()) return
      diis_size = DEFAULT_DIIS
      if (present(diis_vectors)) diis_size = diis_vectors

      call clk%start()
      call clk%begin("B tensors (3c/2c fit)")
      call build_ucc_spin(mol, aux, coeff_a, energies_a, frozen, n_occ_a, sp(1), error)
      if (error%has_error()) return
      call build_ucc_spin(mol, aux, coeff_b, energies_b, frozen, n_occ_b, sp(2), error)
      if (error%has_error()) return
      call clk%lap()
      if (verbose) then
         write (line, "(4(a,i0),a)") "  unrestricted coupled cluster: alpha ", sp(1)%no, &
            " occupied, ", sp(1)%nv, " virtual; beta ", sp(2)%no, " occupied, ", sp(2)%nv, &
            " virtual"
         call logger%large_info(trim(line))
         if (frozen > 0) then
            write (line, "(a,i0,a)") "  frozen core: ", frozen, " orbitals of each spin"
            call logger%large_info(trim(line))
         end if
         write (line, "(a,f0.1,a)") "  integrals: ", ucc_megabytes(sp), " MB in blocks"
         call logger%large_info(trim(line))
      end if
      call clk%begin("four-index blocks")
      call build_ucc_integrals(sp, ints)
      call clk%lap()

      call clk%begin("MP2 amplitudes")
      call allocate_work(sp, work)
      call mp2_guess(sp, ints, amp, t2ab)
      call aux_doubles(sp, amp, t2ab, work)
      call correlation_energy(sp, amp, work, result%e_singles, result%e_mp2)
      call clk%lap()
      if (verbose) then
         write (line, "(a,f20.12)") "  MP2 (unrestricted) = ", result%e_mp2
         call logger%large_info(trim(line))
      end if

      n_flat = size(amp(1)%t1) + size(amp(2)%t1) + size(amp(1)%pairs) + size(amp(2)%pairs) &
               + size(t2ab)
      allocate (flat(n_flat), step(n_flat))
      ! Nothing to excite into leaves nothing to iterate, and no vectors.
      if (n_flat > 0) call diis%init(diis_size, n_flat, n_flat)
      e_old = 0.0_dp
      call convergence_header(verbose, STAGE_ITER, &
                              "    iter                 E_corr          dE   diis       time", 60)
      call parts%start()
      do iter = 1, max_iter
         t_iter = clk%seconds_of(STAGE_ITER)
         call flatten(amp, t2ab, step)
         call ucc_iteration(sp, ints, work, amp, t2ab, parts)
         call flatten(amp, t2ab, flat)
         call negative_step(flat, step)
         if (n_flat > 0) then
            call diis%push(flat, step)
            call diis%extrapolate(flat, extrapolated)
            if (extrapolated) call unflatten(flat, amp, t2ab)
         end if
         call expand_same_spin(sp(1), amp(1))
         call expand_same_spin(sp(2), amp(2))
         call aux_doubles(sp, amp, t2ab, work)
         call correlation_energy(sp, amp, work, result%e_singles, result%e_doubles)
         call parts%lap(STAGE_DIIS)
         call clk%lap(STAGE_ITER)
         t_iter = clk%seconds_of(STAGE_ITER) - t_iter

         e_corr = result%e_singles + result%e_doubles
         de = abs(e_corr - e_old)
         if (verbose) then
            write (line, "(i8,f23.12,es12.3,i7,f9.2,a)") iter, e_corr, de, diis%count(), t_iter, " s"
            call logger%info(trim(line))
         end if
         e_old = e_corr
         result%iterations = iter
         if (iter > 1 .and. de < energy_tol) then
            result%converged = .true.
            exit
         end if
      end do
      call parts%finish()
      if (n_flat > 0) call diis%destroy()
      call convergence_footer(verbose, result%converged, result%iterations, "iterations", 50)
      if (.not. result%converged) then
         call error%set(ERROR_VALIDATION, "UCCSD did not converge")
         return
      end if

      ! (T) only on a converged reference, for the reason `run_czt_rccsd` gives.
      if (want_triples) then
         call clk%begin("(T) correction")
         ! They are the larger part of the memory, and the triples want room.
         call release_work(work)
         call ucc_triples(sp, ints, amp(1)%t1, amp(2)%t1, amp(1)%t2, amp(2)%t2, t2ab, &
                          result%e_triples)
         call clk%lap()
         if (verbose) then
            write (line, "(a,f20.12)") "  (T)                = ", result%e_triples
            call logger%large_info(trim(line))
         end if
      end if
      result%e_correlation = result%e_singles + result%e_doubles + result%e_triples

      call clk%finish()
      call clk%report("UCCSD")
      call parts%report("UCCSD iterations")
      call ints%destroy()
      call sp(1)%destroy()
      call sp(2)%destroy()
   end subroutine run_czt_uccsd

   subroutine check_arguments(coeff_a, coeff_b, energies_a, energies_b, n_occ_a, n_occ_b, &
                              frozen, error)
      !! Refuse counts and shapes the blocks could not be cut from
      real(dp), intent(in) :: coeff_a(:, :), coeff_b(:, :)
      real(dp), intent(in) :: energies_a(:), energies_b(:)
      integer, intent(in) :: n_occ_a, n_occ_b, frozen
      type(error_t), intent(inout) :: error

      integer :: n_mo

      n_mo = size(coeff_a, 2)
      if (any(shape(coeff_b) /= shape(coeff_a)) .or. size(energies_a) /= n_mo &
          .or. size(energies_b) /= n_mo) then
         call error%set(ERROR_VALIDATION, "UCCSD: the alpha and beta orbitals and their "// &
                        "energies must cover the same basis, one energy an orbital")
      else if (min(n_occ_a, n_occ_b) < 0 .or. max(n_occ_a, n_occ_b) > n_mo) then
         call error%set(ERROR_VALIDATION, "UCCSD: an occupied count is outside the "// &
                        "orbital space")
      else if (frozen < 0 .or. frozen >= max(n_occ_a, n_occ_b)) then
         call error%set(ERROR_VALIDATION, "UCCSD: the frozen core count must leave at "// &
                        "least one occupied orbital")
      else if (frozen > min(n_occ_a, n_occ_b)) then
         ! Equal is a calculation: frozen-core lithium has no beta electron left.
         call error%set(ERROR_VALIDATION, "UCCSD: the frozen core takes more orbitals "// &
                        "than one spin has occupied. It is the same count in both. Reduce "// &
                        "keywords.correlation.n_frozen_core, or turn freeze_core off.")
      else if (min(n_occ_a, n_occ_b) == n_mo) then
         call error%set(ERROR_VALIDATION, "UCCSD: no virtual orbitals -- the basis is "// &
                        "saturated by the occupied space and there is nothing to excite into")
      end if
   end subroutine check_arguments

   subroutine release_work(work)
      !! Release every intermediate, both spins' included
      ! Not bound to the type as `destroy`: gfortran 13 then writes a module file
      ! that it cannot read back into the bridge or the test.
      type(ucc_work_t), intent(inout) :: work

      integer :: s

      do s = 1, 2
         associate (w => work%spin(s))
            deallocate (w%q, w%bt_oo, w%s, w%fov, w%foo, w%fvv, w%r1, w%h, w%x, w%vt, w%y, w%z, &
                        w%hole)
         end associate
      end do
      deallocate (work%r, work%x, work%y, work%hole, work%z_a, work%z_b, work%cross_t, &
                  work%cross_x, work%cross_k, work%cross_r)
   end subroutine release_work

   subroutine allocate_work(sp, work)
      !! Every intermediate, at the size it keeps
      type(ucc_spin_t), intent(in) :: sp(2)
      type(ucc_work_t), intent(out) :: work

      integer :: s

      do s = 1, 2
         associate (w => work%spin(s), no => sp(s)%no, nv => sp(s)%nv, naux => sp(s)%naux)
            allocate (w%q(nv*no, naux), w%s(nv*no, naux), w%bt_oo(no*no, naux))
            allocate (w%fov(nv, no), w%foo(no, no), w%fvv(nv, nv), w%r1(nv, no))
            allocate (w%h(nv, no, nv, no), w%x(nv, no, nv, no), w%vt(nv, no, nv, no))
            allocate (w%y(sp(s)%n_ab, sp(s)%n_ij), w%z(nv*no, sp(s)%n_ij))
            allocate (w%hole(sp(s)%n_ij, sp(s)%n_ij))
         end associate
      end do
      associate (oa => sp(1)%no, va => sp(1)%nv, ob => sp(2)%no, vb => sp(2)%nv)
         allocate (work%r(va, oa, vb, ob), work%x(vb*va, oa*ob), work%y(vb*va, oa*ob))
         allocate (work%hole(oa*ob, oa*ob), work%z_a(vb*oa, oa*ob), work%z_b(ob*va, oa*ob))
         allocate (work%cross_t(va, ob, vb, oa), work%cross_r(va, ob, vb, oa))
         allocate (work%cross_x(vb, oa, vb, oa), work%cross_k(va, ob, va, ob))
      end associate
   end subroutine allocate_work

   !===========================================================================
   ! Amplitudes: the guess, the vector DIIS sees, the energy
   !===========================================================================

   subroutine mp2_guess(sp, ints, amp, t2ab)
      !! First-order doubles and zero singles
      type(ucc_spin_t), intent(in) :: sp(2)
      type(ucc_integrals_t), intent(in) :: ints
      type(spin_amplitudes_t), intent(inout) :: amp(2)
      real(dp), allocatable, intent(out) :: t2ab(:, :, :, :)

      integer :: s, i, j, a, b

      do s = 1, 2
         allocate (amp(s)%t1(sp(s)%nv, sp(s)%no), source=0.0_dp)
         allocate (amp(s)%t2(sp(s)%nv, sp(s)%no, sp(s)%nv, sp(s)%no))
      end do
      amp(1)%pairs = ints%oovv_aa
      amp(2)%pairs = ints%oovv_bb
      do s = 1, 2
         call divide_same_spin(sp(s), amp(s)%pairs)
         call expand_same_spin(sp(s), amp(s))
      end do

      allocate (t2ab(sp(1)%nv, sp(1)%no, sp(2)%nv, sp(2)%no))
      !$omp parallel do default(none) shared(t2ab, ints, sp) private(j, b, i, a) &
      !$omp    collapse(2) schedule(static)
      do j = 1, sp(2)%no
         do b = 1, sp(2)%nv
            do i = 1, sp(1)%no
               do a = 1, sp(1)%nv
                  t2ab(a, i, b, j) = ints%oovv_ab(b, a, i, j) &
                                     /(sp(1)%eps_o(i) + sp(2)%eps_o(j) - sp(1)%eps_v(a) &
                                       - sp(2)%eps_v(b))
               end do
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine mp2_guess

   subroutine divide_same_spin(sp, pairs)
      !! Divide a residual over (ab, ij) by its orbital energy denominators
      type(ucc_spin_t), intent(in) :: sp
      real(dp), intent(inout) :: pairs(:, :)

      integer :: a, b, i, j, ij, first

      !$omp parallel do default(none) shared(sp, pairs) private(i, j, ij, a, b, first) &
      !$omp    schedule(dynamic)
      do i = 2, sp%no
         do j = 1, i - 1
            ij = strict_pair(i, j)
            do a = 2, sp%nv
               first = strict_pair(a, 1) - 1
               do b = 1, a - 1
                  pairs(first + b, ij) = pairs(first + b, ij) &
                                         /(sp%eps_o(i) + sp%eps_o(j) - sp%eps_v(a) - sp%eps_v(b))
               end do
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine divide_same_spin

   subroutine expand_same_spin(sp, amp)
      !! `amp%t2` from `amp%pairs`
      type(ucc_spin_t), intent(in) :: sp
      type(spin_amplitudes_t), intent(inout) :: amp

      real(dp) :: sign_ij
      integer :: i, j, c, d, ij, cd

      ! Each (d, j) column is one thread's.
      !$omp parallel do default(none) shared(sp, amp) private(j, d, i, c, ij, cd, sign_ij) &
      !$omp    collapse(2) schedule(static)
      do j = 1, sp%no
         do d = 1, sp%nv
            do i = 1, sp%no
               if (i == j) then
                  amp%t2(:, i, d, j) = 0.0_dp
                  cycle
               end if
               ij = strict_pair(max(i, j), min(i, j))
               sign_ij = merge(1.0_dp, -1.0_dp, i > j)
               cd = strict_pair(d, 1) - 1
               do c = 1, d - 1
                  amp%t2(c, i, d, j) = -sign_ij*amp%pairs(cd + c, ij)
               end do
               amp%t2(d, i, d, j) = 0.0_dp
               do c = d + 1, sp%nv
                  amp%t2(c, i, d, j) = sign_ij*amp%pairs(strict_pair(c, d), ij)
               end do
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine expand_same_spin

   subroutine flatten(amp, t2ab, flat)
      !! Every independent amplitude in one vector
      type(spin_amplitudes_t), intent(in) :: amp(2)
      real(dp), intent(in) :: t2ab(:, :, :, :)
      real(dp), intent(inout) :: flat(:)

      integer :: s, at

      at = 0
      do s = 1, 2
         call put(size(amp(s)%t1), amp(s)%t1, flat, at)
         call put(size(amp(s)%pairs), amp(s)%pairs, flat, at)
      end do
      call put(size(t2ab), t2ab, flat, at)
   end subroutine flatten

   subroutine put(n, x, flat, at)
      !! Copy `n` numbers to `flat` past `at`, and advance it
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(inout) :: flat(:)
      integer, intent(inout) :: at

      if (n > 0) call copy_flat(int(n, int64), x, flat(at + 1:at + n))
      at = at + n
   end subroutine put

   subroutine unflatten(flat, amp, t2ab)
      !! The inverse of `flatten`. `amp%t2` is left stale.
      real(dp), intent(in) :: flat(:)
      type(spin_amplitudes_t), intent(inout) :: amp(2)
      real(dp), intent(inout) :: t2ab(:, :, :, :)

      integer :: s, at

      at = 0
      do s = 1, 2
         call take(size(amp(s)%t1), flat, at, amp(s)%t1)
         call take(size(amp(s)%pairs), flat, at, amp(s)%pairs)
      end do
      call take(size(t2ab), flat, at, t2ab)
   end subroutine unflatten

   subroutine take(n, flat, at, x)
      !! Copy `n` numbers from `flat` past `at`, and advance it
      integer, intent(in) :: n
      real(dp), intent(in) :: flat(:)
      integer, intent(inout) :: at
      real(dp), intent(inout) :: x(n)

      if (n > 0) call copy_flat(int(n, int64), flat(at + 1:at + n), x)
      at = at + n
   end subroutine take

   subroutine negative_step(flat, step)
      !! `step = flat - step`: the change DIIS drives to zero, over the old vector
      real(dp), intent(in) :: flat(:)
      real(dp), intent(inout) :: step(:)

      integer :: p

      !$omp parallel do default(none) shared(flat, step) private(p) schedule(static)
      do p = 1, size(flat)
         step(p) = flat(p) - step(p)
      end do
      !$omp end parallel do
   end subroutine negative_step

   subroutine aux_doubles(sp, amp, t2ab, work)
      !! Q(ai,P) = sum_ck t2(a,i,c,k) B(ck,P), c and k of both spins
      type(ucc_spin_t), intent(in) :: sp(2)
      type(spin_amplitudes_t), intent(in) :: amp(2)
      real(dp), intent(in) :: t2ab(:, :, :, :)
      type(ucc_work_t), intent(inout) :: work

      integer :: na, nb, naux

      na = sp(1)%nv*sp(1)%no
      nb = sp(2)%nv*sp(2)%no
      naux = sp(1)%naux
      call gemm_tiled("N", "N", na, naux, na, 1.0_dp, amp(1)%t2, max(1, na), sp(1)%b_vo, &
                      max(1, na), 0.0_dp, work%spin(1)%q, max(1, na))
      call gemm_tiled("N", "N", na, naux, nb, 1.0_dp, t2ab, max(1, na), sp(2)%b_vo, &
                      max(1, nb), 1.0_dp, work%spin(1)%q, max(1, na))
      call gemm_tiled("N", "N", nb, naux, nb, 1.0_dp, amp(2)%t2, max(1, nb), sp(2)%b_vo, &
                      max(1, nb), 0.0_dp, work%spin(2)%q, max(1, nb))
      call gemm_tiled("T", "N", nb, naux, na, 1.0_dp, t2ab, max(1, na), sp(1)%b_vo, &
                      max(1, na), 1.0_dp, work%spin(2)%q, max(1, nb))
   end subroutine aux_doubles

   subroutine correlation_energy(sp, amp, work, e_singles, e_doubles)
      !! 1/4 sum <ij||ab> t2 and 1/2 sum <ij||ab> t1 t1, over spin orbitals
      !!
      !! Through the fitted tensor: the doubles are half of B against the `q`
      !! `aux_doubles` left, and the singles
      !! 1/2 sum_P [J_P^2 - sum_kl E_P(k,l) E_P(l,k)], with J the contraction of B
      !! with t1 over both indices and E the one over the virtual.
      type(ucc_spin_t), intent(in) :: sp(2)
      type(spin_amplitudes_t), intent(in) :: amp(2)
      type(ucc_work_t), intent(in) :: work
      real(dp), intent(out) :: e_singles, e_doubles

      real(dp), allocatable :: j_aux(:), exchange(:), doubles(:), e(:, :)
      integer :: s, p, no, nv, k

      allocate (j_aux(sp(1)%naux), exchange(sp(1)%naux), doubles(sp(1)%naux))
      call singles_density(sp, amp, j_aux)
      exchange = 0.0_dp
      doubles = 0.0_dp
      do s = 1, 2
         no = sp(s)%no
         nv = sp(s)%nv
         if (no < 1 .or. nv < 1) cycle
         !$omp parallel default(none) shared(sp, amp, work, exchange, doubles, s, no, nv) &
         !$omp    private(p, k, e)
         allocate (e(no, no))
         !$omp do schedule(static)
         do p = 1, sp(s)%naux
            call pic_dgemm_x("T", "N", no, no, nv, 1.0_dp, sp(s)%b_vo(1, p), nv, &
                             amp(s)%t1(1, 1), nv, 0.0_dp, e(1, 1), no)
            do k = 1, no
               exchange(p) = exchange(p) + dot_product(e(:, k), e(k, :))
            end do
            doubles(p) = doubles(p) + dot_product(sp(s)%b_vo(:, p), work%spin(s)%q(:, p))
         end do
         !$omp end do
         deallocate (e)
         !$omp end parallel
      end do
      e_singles = 0.5_dp*(dot_product(j_aux, j_aux) - sum(exchange))
      e_doubles = 0.5_dp*sum(doubles)
   end subroutine correlation_energy

   subroutine singles_density(sp, amp, j_aux)
      !! J_P = sum_ck B(ck,P) t1(c,k), both spins
      type(ucc_spin_t), intent(in) :: sp(2)
      type(spin_amplitudes_t), intent(in) :: amp(2)
      real(dp), intent(out) :: j_aux(:)

      integer :: s, p, k, nv

      j_aux = 0.0_dp
      do s = 1, 2
         nv = sp(s)%nv
         !$omp parallel do default(none) shared(sp, amp, j_aux, s, nv) private(p, k) &
         !$omp    schedule(static)
         do p = 1, sp(s)%naux
            do k = 1, sp(s)%no
               j_aux(p) = j_aux(p) + dot_product(sp(s)%b_vo((k - 1)*nv + 1:k*nv, p), &
                                                 amp(s)%t1(:, k))
            end do
         end do
         !$omp end parallel do
      end do
   end subroutine singles_density

   !===========================================================================
   ! One amplitude update
   !===========================================================================

   subroutine ucc_iteration(sp, ints, work, amp, t2ab, clk)
      !! New amplitudes over the old ones. `work%spin%q` has to belong to the old.
      type(ucc_spin_t), intent(in) :: sp(2)
      type(ucc_integrals_t), intent(in) :: ints
      type(ucc_work_t), intent(inout) :: work
      type(spin_amplitudes_t), intent(inout) :: amp(2)
      real(dp), intent(inout) :: t2ab(:, :, :, :)
      type(timing_report_t), intent(inout) :: clk

      real(dp), allocatable :: j_aux(:)
      integer :: s

      allocate (j_aux(sp(1)%naux))
      call singles_density(sp, amp, j_aux)
      do s = 1, 2
         call dress(sp(s), amp(s)%t1, j_aux, work%spin(s))
      end do
      ! t2 against the occupied-virtual block, the one singles term that mixes
      ! the two spins.
      call contract("aick,ck->ai", amp(1)%t2, work%spin(1)%fov, work%spin(1)%r1, 1.0_dp)
      call contract("aick,ck->ai", t2ab, work%spin(2)%fov, work%spin(1)%r1, 1.0_dp)
      call contract("bjck,ck->bj", amp(2)%t2, work%spin(2)%fov, work%spin(2)%r1, 1.0_dp)
      call contract("ckbj,ck->bj", t2ab, work%spin(1)%fov, work%spin(2)%r1, 1.0_dp)
      call clk%lap(STAGE_REST)

      call same_spin_rings(sp(1), sp(2), amp(1), t2ab, "N", ints%exch_a, ints%exch_b, &
                           work%spin(1))
      call same_spin_rings(sp(2), sp(1), amp(2), t2ab, "T", ints%exch_b, ints%exch_a, &
                           work%spin(2))
      call opposite_spin_rings(sp, amp, t2ab, ints%exch_ab, work)
      call clk%lap(STAGE_RINGS)
      call fock_terms(amp, t2ab, work)
      call clk%lap(STAGE_REST)

      call same_spin_ladders(sp(1), amp(1), ints%oovv_aa, ints%vvov(1, 1)%v, work%spin(1), clk)
      call same_spin_ladders(sp(2), amp(2), ints%oovv_bb, ints%vvov(2, 2)%v, work%spin(2), clk)
      call opposite_spin_ladders(sp, amp, t2ab, ints, work, clk)

      call finish_same_spin(sp(1), work%spin(1), amp(1))
      call finish_same_spin(sp(2), work%spin(2), amp(2))
      call finish_opposite_spin(sp, work, t2ab)
      call clk%lap(STAGE_REST)
   end subroutine ucc_iteration

   subroutine dress(sp, t1, j_aux, w)
      !! The singles-dressed three-index blocks and the one-electron intermediates
      !!
      !! With `E(k,l) = sum_c B(ck) t1(c,l)`, for each auxiliary function,
      !!
      !!     Bt(k,i) = B(ki) + E(k,i)
      !!     Bt(a,i) = B(ai) + sum_c B(ac) t1(c,i) - sum_k t1(a,k) Bt(k,i)
      !!     A(a,k)  = sum_c B(ac) t1(c,k) - sum_l t1(a,l) E(l,k)
      !!
      !! and, J being `j_aux` and Q the doubles against B,
      !!
      !!     fov(c,k) = sum_P J B(ck) - sum_l E(k,l) B(cl)
      !!     foo(k,i) = sum_P J Bt(ki) - sum_l E(k,l) Bt(l,i) + sum_c B(ck) Q(ci)
      !!     fvv(a,c) = sum_P J [B(ac) - sum_l t1(a,l) B(cl)] - sum_l [A + Q](al) B(cl)
      !!     r1(a,i)  = sum_P J Bt(ai) - sum_l [A + Q](al) Bt(l,i)
      !!                      + sum_c [B(ac) - sum_l t1(a,l) B(cl)] Q(ci)
      !!
      !! `w%s` leaves as Bt(a,i) + Q, whose square holds the driving integral
      !! and every ring term with a Coulomb integral in it, linear and quadratic.
      type(ucc_spin_t), intent(in) :: sp
      real(dp), intent(in) :: t1(:, :)
      real(dp), intent(in) :: j_aux(:)
      type(spin_work_t), intent(inout) :: w

      real(dp), allocatable :: fov(:, :, :), foo(:, :, :), fvv(:, :, :), r1(:, :, :)
      real(dp), allocatable :: jov(:, :, :), qoo(:, :, :)
      integer :: chunk, no, nv

      no = sp%no
      nv = sp%nv
      if (no < 1) then
         w%fvv = 0.0_dp
         return
      end if
      allocate (fov(nv, no, AUX_CHUNKS), foo(no, no, AUX_CHUNKS), fvv(nv, nv, AUX_CHUNKS))
      allocate (r1(nv, no, AUX_CHUNKS), jov(nv, no, AUX_CHUNKS), qoo(no, no, AUX_CHUNKS))

      !$omp parallel do default(none) &
      !$omp    shared(sp, t1, j_aux, w, fov, foo, fvv, r1, jov, qoo) private(chunk) &
      !$omp    schedule(dynamic)
      do chunk = 1, AUX_CHUNKS
         call dress_chunk(sp, t1, j_aux, chunk, w, fov(:, :, chunk), foo(:, :, chunk), &
                          fvv(:, :, chunk), r1(:, :, chunk), jov(:, :, chunk), qoo(:, :, chunk))
      end do
      !$omp end parallel do

      ! `jov` is the Coulomb part of fov, and `qoo` the part of foo with Q in it.
      w%fov = sum(fov, dim=3)
      w%foo = sum(foo, dim=3)
      w%fvv = sum(fvv, dim=3)
      w%r1 = sum(r1, dim=3)
      call contract("al,cl->ac", t1, sum(jov, dim=3), w%fvv, -1.0_dp)
      call contract("al,li->ai", t1, sum(qoo, dim=3), w%r1, -1.0_dp)
   end subroutine dress

   subroutine dress_chunk(sp, t1, j_aux, chunk, w, fov, foo, fvv, r1, jov, qoo)
      !! The part of `dress` one range of auxiliary functions gives
      type(ucc_spin_t), intent(in) :: sp
      real(dp), intent(in) :: t1(sp%nv, sp%no)
      real(dp), intent(in) :: j_aux(:)
      integer, intent(in) :: chunk
      type(spin_work_t), intent(inout) :: w   !! Its columns `bt_oo` and `s` for this range
      real(dp), intent(out) :: fov(sp%nv, sp%no), foo(sp%no, sp%no), fvv(sp%nv, sp%nv)
      real(dp), intent(out) :: r1(sp%nv, sp%no), jov(sp%nv, sp%no), qoo(sp%no, sp%no)

      real(dp), allocatable :: b_oo(:, :), b_vo(:, :), b_vv(:, :), q(:, :)
      real(dp), allocatable :: e(:, :), bt_oo(:, :), bt_vo(:, :), half(:, :), aq(:, :)
      integer :: p, no, nv

      no = sp%no
      nv = sp%nv
      allocate (b_oo(no, no), b_vo(nv, no), b_vv(nv, nv), q(nv, no))
      allocate (e(no, no), bt_oo(no, no), bt_vo(nv, no), half(nv, no), aq(nv, no))
      fov = 0.0_dp
      foo = 0.0_dp
      fvv = 0.0_dp
      r1 = 0.0_dp
      jov = 0.0_dp
      qoo = 0.0_dp
      do p = (chunk - 1)*sp%naux/AUX_CHUNKS + 1, chunk*sp%naux/AUX_CHUNKS
         b_oo = reshape(sp%b_oo(:, p), [no, no])
         b_vo = reshape(sp%b_vo(:, p), [nv, no])
         call unpack_symmetric(nv, sp%b_vv(:, p), b_vv)
         q = reshape(w%q(:, p), [nv, no])

         call small_gemm("T", "N", 1.0_dp, b_vo, t1, 0.0_dp, e)
         bt_oo = b_oo + e
         call small_gemm("N", "N", 1.0_dp, b_vv, t1, 0.0_dp, half)
         bt_vo = b_vo + half
         call small_gemm("N", "N", -1.0_dp, t1, bt_oo, 1.0_dp, bt_vo)
         aq = half + q
         call small_gemm("N", "N", -1.0_dp, t1, e, 1.0_dp, aq)

         jov = jov + j_aux(p)*b_vo
         call small_gemm("N", "T", -1.0_dp, b_vo, e, 1.0_dp, fov)
         foo = foo + j_aux(p)*bt_oo
         call small_gemm("N", "N", -1.0_dp, e, bt_oo, 1.0_dp, foo)
         call small_gemm("T", "N", 1.0_dp, b_vo, q, 1.0_dp, qoo)
         fvv = fvv + j_aux(p)*b_vv
         call small_gemm("N", "T", -1.0_dp, aq, b_vo, 1.0_dp, fvv)
         r1 = r1 + j_aux(p)*bt_vo
         call small_gemm("N", "N", -1.0_dp, aq, bt_oo, 1.0_dp, r1)
         call small_gemm("N", "N", 1.0_dp, b_vv, q, 1.0_dp, r1)

         w%bt_oo(:, p) = reshape(bt_oo, [no*no])
         w%s(:, p) = reshape(bt_vo + q, [nv*no])
      end do
      fov = fov + jov
      foo = foo + qoo
   end subroutine dress_chunk

   subroutine small_gemm(transa, transb, alpha, lhs, rhs, beta, res)
      !! res = alpha op(lhs) op(rhs) + beta res on one thread, for whole matrices
      character(len=1), intent(in) :: transa, transb
      real(dp), intent(in) :: alpha, beta
      real(dp), intent(in), contiguous :: lhs(:, :), rhs(:, :)
      real(dp), intent(inout), contiguous :: res(:, :)

      integer :: inner

      inner = size(lhs, merge(2, 1, transa == "N"))
      if (size(res) == 0) return
      if (inner == 0) then
         if (beta == 0.0_dp) res = 0.0_dp
         return
      end if
      call pic_dgemm_x(transa, transb, size(res, 1), size(res, 2), inner, alpha, lhs, size(lhs, 1), &
                       rhs, size(rhs, 1), beta, res, size(res, 1))
   end subroutine small_gemm

   subroutine exchange_integrals(sp, t1, n_o, bt_oo, k_block)
      !! K(c,k,b,j) = (kj~|b~c), b and c of `sp`'s spin and k and j of `bt_oo`'s
      !!
      !!     sum_P Bt(kj) [B(bc) - sum_l t1(b,l) B(cl)]
      type(ucc_spin_t), intent(in) :: sp
      real(dp), intent(in) :: t1(:, :)
      integer, intent(in) :: n_o                   !! Occupied orbitals of `bt_oo`
      real(dp), intent(in) :: bt_oo(:, :)          !! (kj, P), j dressed
      real(dp), intent(out) :: k_block(:, :, :, :)

      real(dp), allocatable :: vv(:, :), vo(:, :, :), square(:, :)
      integer :: j, k, kj, b, nv, n_kj

      nv = sp%nv
      n_kj = n_o*n_o
      if (size(k_block) == 0) return
      allocate (vv(sp%n_full, n_kj), vo(nv, sp%no, n_kj))
      call gemm_tiled("N", "T", sp%n_full, n_kj, sp%naux, 1.0_dp, sp%b_vv, sp%n_full, &
                      bt_oo, n_kj, 0.0_dp, vv, sp%n_full)
      call gemm_tiled("N", "T", nv*sp%no, n_kj, sp%naux, 1.0_dp, sp%b_vo, max(1, nv*sp%no), &
                      bt_oo, n_kj, 0.0_dp, vo, max(1, nv*sp%no))
      !$omp parallel default(none) shared(sp, t1, n_o, k_block, vv, vo, nv) &
      !$omp    private(j, k, kj, b, square)
      allocate (square(nv, nv))
      !$omp do collapse(2) schedule(static)
      do j = 1, n_o
         do k = 1, n_o
            kj = (j - 1)*n_o + k
            call unpack_symmetric(nv, vv(:, kj), square)
            call small_gemm("N", "T", -1.0_dp, vo(:, :, kj), t1, 1.0_dp, square)
            do b = 1, nv
               k_block(:, k, b, j) = square(:, b)
            end do
         end do
      end do
      !$omp end do
      deallocate (square)
      !$omp end parallel
   end subroutine exchange_integrals

   subroutine same_spin_rings(sp, other, amp, t2ab, side, exch, exch_other, w)
      !! `w%h`: the driving term and the rings of one spin's doubles
      !!
      !! What `finish_same_spin` antisymmetrises in both pairs:
      !!
      !!     1/2 sum_P S(ai) S(bj)
      !!     - sum_ck t2(a,i,c,k) [(kj~|b~c) + 1/2 sum_dl (kd|lc) t2(d,l,b,j)]
      !!     - 1/2 sum_CK,DL t2(a,i,C,K) (KD|LC) t2(b,j,D,L)
      !!
      !! the last with C, K, D and L of the other spin. `w%x` leaves as the
      !! bracket of the second line without its half, for `opposite_spin_rings`,
      !! which has to come after.
      type(ucc_spin_t), intent(in) :: sp, other
      type(spin_amplitudes_t), intent(in) :: amp
      real(dp), intent(in) :: t2ab(:, :, :, :)
      character(len=1), intent(in) :: side
         !! "N" when this spin is the first of `t2ab`, "T" when it is the second
      real(dp), intent(in) :: exch(:, :, :, :), exch_other(:, :, :, :)
      type(spin_work_t), intent(inout) :: w

      real(dp), allocatable :: mixed(:, :)
      character(len=1) :: turned
      integer :: n, m, first, last

      n = sp%nv*sp%no
      m = other%nv*other%no
      if (n < 1) return
      turned = merge("T", "N", side == "N")
      first = size(t2ab, 1)*size(t2ab, 2)
      call gemm_tiled("N", "T", n, n, sp%naux, 0.5_dp, w%s, n, w%s, n, 0.0_dp, w%h, n)
      call exchange_integrals(sp, amp%t1, sp%no, w%bt_oo, w%x)
      call gemm_tiled("N", "N", n, n, n, 1.0_dp, exch, n, amp%t2, n, 0.0_dp, w%vt, n)
      call add_scaled_block(0.5_dp, w%vt, w%x)
      call gemm_tiled("N", "N", n, n, n, -1.0_dp, amp%t2, n, w%x, n, 1.0_dp, w%h, n)
      ! The mixed block takes the inner sum whole.
      call add_scaled_block(0.5_dp, w%vt, w%x)
      if (m < 1) return
      last = max(1, first)
      allocate (mixed(m, n))
      call gemm_tiled("N", turned, m, n, m, 1.0_dp, exch_other, m, t2ab, last, 0.0_dp, mixed, m)
      call gemm_tiled(side, "N", n, n, m, -0.5_dp, t2ab, last, mixed, m, 1.0_dp, w%h, n)
   end subroutine same_spin_rings

   subroutine add_scaled_block(scale, x, y)
      !! y = y + scale x
      real(dp), intent(in) :: scale
      real(dp), intent(in) :: x(:, :, :, :)
      real(dp), intent(inout) :: y(:, :, :, :)

      integer :: j, b

      !$omp parallel do default(none) shared(x, y, scale) private(j, b) collapse(2) &
      !$omp    schedule(static)
      do j = 1, size(y, 4)
         do b = 1, size(y, 3)
            y(:, :, b, j) = y(:, :, b, j) + scale*x(:, :, b, j)
         end do
      end do
      !$omp end parallel do
   end subroutine add_scaled_block

   subroutine opposite_spin_rings(sp, amp, t2ab, exch_ab, work)
      !! `work%r`: the driving term and the rings of the mixed doubles
      !!
      !!     sum_P S(ai) S(BJ)
      !!     - sum_ck [(ki~|a~c) + sum_dl (kd|lc) t2(d,l,a,i)] t2(c,k,B,J)
      !!     - sum_CK t2(a,i,C,K) [(KJ~|B~C) + sum_DL (KD|LC) t2(D,L,B,J)]
      !!     + sum_kC t2(a,k,C,J) [sum_dL (kd|LC) t2(d,i,B,L) - (ki~|B~C)]
      !!     - sum_cK (KJ~|a~c) t2(c,i,B,K)
      !!
      !! The quadratic terms of the spin-orbital equations come in pairs that
      !! are equal here, which is why the inner sums carry no half.
      type(ucc_spin_t), intent(in) :: sp(2)
      type(spin_amplitudes_t), intent(in) :: amp(2)
      real(dp), intent(in) :: t2ab(:, :, :, :)
      real(dp), intent(in) :: exch_ab(:, :, :, :)
      type(ucc_work_t), intent(inout) :: work

      integer :: na, nb, cross_ab, cross_ba, i, j, a, b

      na = sp(1)%nv*sp(1)%no
      nb = sp(2)%nv*sp(2)%no
      if (na < 1 .or. nb < 1) return
      call gemm_tiled("N", "T", na, nb, sp(1)%naux, 1.0_dp, work%spin(1)%s, na, &
                      work%spin(2)%s, nb, 0.0_dp, work%r, na)
      call gemm_tiled("T", "N", na, nb, na, -1.0_dp, work%spin(1)%x, na, t2ab, na, 1.0_dp, &
                      work%r, na)
      call gemm_tiled("N", "N", na, nb, nb, -1.0_dp, t2ab, na, work%spin(2)%x, nb, 1.0_dp, &
                      work%r, na)

      ! The crossed rings pair a with J: `cross_t(a,J,B,i) = t2(a,i,B,J)`.
      cross_ab = sp(1)%nv*sp(2)%no
      cross_ba = sp(2)%nv*sp(1)%no
      !$omp parallel do default(none) shared(work, t2ab, sp) private(i, b, j, a) collapse(2) &
      !$omp    schedule(static)
      do i = 1, sp(1)%no
         do b = 1, sp(2)%nv
            do j = 1, sp(2)%no
               do a = 1, sp(1)%nv
                  work%cross_t(a, j, b, i) = t2ab(a, i, b, j)
               end do
            end do
         end do
      end do
      !$omp end parallel do
      call exchange_integrals(sp(2), amp(2)%t1, sp(1)%no, work%spin(1)%bt_oo, work%cross_x)
      call gemm_tiled("N", "N", cross_ba, cross_ba, cross_ab, 1.0_dp, exch_ab, cross_ba, &
                      work%cross_t, cross_ab, -1.0_dp, work%cross_x, cross_ba)
      call gemm_tiled("N", "N", cross_ab, cross_ba, cross_ba, 1.0_dp, work%cross_t, cross_ab, &
                      work%cross_x, cross_ba, 0.0_dp, work%cross_r, cross_ab)
      call exchange_integrals(sp(1), amp(1)%t1, sp(2)%no, work%spin(2)%bt_oo, work%cross_k)
      call gemm_tiled("T", "N", cross_ab, cross_ba, cross_ab, -1.0_dp, work%cross_k, cross_ab, &
                      work%cross_t, cross_ab, 1.0_dp, work%cross_r, cross_ab)
      !$omp parallel do default(none) shared(work, sp) private(j, b, i, a) collapse(2) &
      !$omp    schedule(static)
      do j = 1, sp(2)%no
         do b = 1, sp(2)%nv
            do i = 1, sp(1)%no
               do a = 1, sp(1)%nv
                  work%r(a, i, b, j) = work%r(a, i, b, j) + work%cross_r(a, j, b, i)
               end do
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine opposite_spin_rings

   subroutine fock_terms(amp, t2ab, work)
      !! The doubles against `fvv` and `foo`
      !!
      !!     sum_c fvv(b,c) t2(a,i,c,j) - sum_k t2(a,i,b,k) foo(k,j)
      !!
      !! on the second pair, and the like on the first of the mixed block. The
      !! same-spin block takes half, for the same reason `same_spin_rings` halves
      !! its driving term: antisymmetrising in both pairs counts it twice.
      type(spin_amplitudes_t), intent(in) :: amp(2)
      real(dp), intent(in) :: t2ab(:, :, :, :)
      type(ucc_work_t), intent(inout) :: work

      integer :: s

      do s = 1, 2
         associate (w => work%spin(s))
            call second_pair(size(amp(s)%t2, 1)*size(amp(s)%t2, 2), amp(s)%t2, w%fvv, w%foo, &
                             0.5_dp, w%h)
         end associate
      end do
      call second_pair(size(t2ab, 1)*size(t2ab, 2), t2ab, work%spin(2)%fvv, work%spin(2)%foo, &
                       1.0_dp, work%r)
      call contract("ac,cibj->aibj", work%spin(1)%fvv, t2ab, work%r, 1.0_dp)
      call contract("akbj,ki->aibj", t2ab, work%spin(1)%foo, work%r, -1.0_dp)
   end subroutine fock_terms

   subroutine second_pair(n, t, fvv, foo, scale, r)
      !! r(x,b,j) += scale [sum_c t(x,c,j) fvv(b,c) - sum_k t(x,b,k) foo(k,j)]
      integer, intent(in) :: n   !! Rows: the first pair's
      real(dp), intent(in) :: fvv(:, :), foo(:, :)
      real(dp), intent(in) :: t(n, size(fvv, 1), size(foo, 1))
      real(dp), intent(in) :: scale
      real(dp), intent(inout) :: r(n, size(fvv, 1), size(foo, 1))

      integer :: nv, no, j

      nv = size(fvv, 1)
      no = size(foo, 1)
      if (n < 1 .or. nv < 1) return
      do j = 1, no
         call gemm_tiled("N", "T", n, nv, nv, scale, t(1, 1, j), n, fvv, nv, 1.0_dp, r(1, 1, j), n)
      end do
      call gemm_tiled("N", "N", n*nv, no, no, -scale, t, n*nv, foo, max(1, no), 1.0_dp, r, n*nv)
   end subroutine second_pair

   !===========================================================================
   ! Ladders
   !===========================================================================

   subroutine same_spin_ladders(sp, amp, oovv, vvov, w, clk)
      !! `w%y`: every term with both particles or both holes contracted, one spin
      !!
      !! Over pairs a > b and i > j throughout,
      !!
      !!     sum_{c>d} <a~b~||cd> t2(cd,ij) + sum_{k>l} t2(ab,kl) W(kl,ij)
      !!     W(kl,ij) = (ki~|lj~) - (kj~|li~) + sum_{c>d} <kl||cd> t2(cd,ij)
      !!
      !! The singles in the first are left outside the sum over (c,d):
      !!
      !!     Z(b,k,ij) = sum_{c>d} [(kc|bd) - (kd|bc)] t2(cd,ij)
      !!
      !! enters as -t1(a,k) Z(b,k) + t1(b,k) Z(a,k), at n_occ^3 n_vir^3 rather
      !! than in an integral no longer symmetric.
      type(ucc_spin_t), intent(in) :: sp
      type(spin_amplitudes_t), intent(in) :: amp
      real(dp), intent(in) :: oovv(:, :)       !! <kl||cd> as (cd, kl)
      real(dp), intent(in) :: vvov(:, :, :)    !! (bd|kc) as (bd, k, c)
      type(spin_work_t), intent(inout) :: w
      type(timing_report_t), intent(inout) :: clk

      real(dp), allocatable :: bare(:, :, :, :), full(:, :)
      integer :: no, i, j, k, l, ij, kl

      if (sp%n_ab < 1 .or. sp%n_ij < 1) return
      no = sp%no
      w%y = 0.0_dp
      if (ucc_ladder_prefers_direct(sp%nv, sp%nv, sp%n_ij, sp%naux, .true.)) then
         call same_spin_direct_ladder(sp, amp%pairs, w%y)
      else
         call same_spin_particle_ladder(sp, amp%pairs, w%y)
      end if
      call clk%lap(STAGE_LADDER)

      call gemm_tiled("T", "N", sp%n_ij, sp%n_ij, sp%n_ab, 1.0_dp, oovv, sp%n_ab, amp%pairs, &
                      sp%n_ab, 0.0_dp, w%hole, sp%n_ij)
      call same_spin_singles_ladder(sp, amp, vvov, w)
      call clk%lap(STAGE_LADDER_T1)

      allocate (bare(no, no, no, no), full(sp%n_ij, sp%n_ij))
      call gemm_tiled("N", "T", no*no, no*no, sp%naux, 1.0_dp, w%bt_oo, no*no, w%bt_oo, no*no, &
                      0.0_dp, bare, no*no)
      do i = 2, no
         do j = 1, i - 1
            ij = strict_pair(i, j)
            do k = 2, no
               do l = 1, k - 1
                  kl = strict_pair(k, l)
                  full(kl, ij) = w%hole(kl, ij) + bare(k, i, l, j) - bare(k, j, l, i)
               end do
            end do
         end do
      end do
      call gemm_tiled("N", "N", sp%n_ab, sp%n_ij, sp%n_ij, 1.0_dp, amp%pairs, sp%n_ab, full, &
                      sp%n_ij, 1.0_dp, w%y, sp%n_ab)
      call clk%lap(STAGE_REST)
   end subroutine same_spin_ladders

   pure function ucc_ladder_prefers_direct(n_a, n_b, n_ij, naux, same_spin) result(direct)
      !! Whether a particle ladder is cheaper without forming (ac|bd)
      !!
      !! Multiplications, and the weight of an assembling one against another, as
      !! `ri_ladder_prefers_direct` compares them. Per pair of virtuals to the
      !! fourth power the integrals cost n_aux/4 for unlike spins and n_aux/8 for
      !! like ones, and `direct_ladder` 2 n_aux n_ij/n_vir. So this is for few
      !! electrons in a large basis.
      integer, intent(in) :: n_a, n_b      !! Virtuals of the two electrons' spins
      integer, intent(in) :: n_ij          !! Occupied pairs, i > j when `same_spin`
      integer, intent(in) :: naux
      logical, intent(in) :: same_spin
      logical :: direct

      real(dp) :: assembled, direct_ops, va, vb

      va = real(n_a, dp)
      vb = real(n_b, dp)
      if (same_spin) then
         assembled = real(naux, dp)*va**4/8.0_dp + real(n_ij, dp)*va**4/4.0_dp
      else
         assembled = real(naux, dp)*(va*vb)**2/4.0_dp + real(n_ij, dp)*(va*vb)**2
      end if
      direct_ops = real(naux, dp)*real(n_ij, dp)*va*vb*(va + vb)
      direct = direct_ops < ASSEMBLED_COST*assembled
   end function ucc_ladder_prefers_direct

   subroutine direct_ladder(one, two, n, x, y)
      !! y_k += sum_P B1_P x_k B2_P, `n` matrices over virtuals of `one` and `two`
      !!
      !! Threaded over the matrices, so threads beyond `n` have nothing to do.
      type(ucc_spin_t), intent(in) :: one, two
      integer, intent(in) :: n
      real(dp), intent(in) :: x(one%nv, two%nv, n)
      real(dp), intent(inout) :: y(one%nv, two%nv, n)

      real(dp), allocatable :: b_one(:, :), b_two(:, :), half(:, :)
      integer :: k, p

      !$omp parallel default(none) shared(one, two, n, x, y) private(k, p, b_one, b_two, half)
      allocate (b_one(one%nv, one%nv), b_two(two%nv, two%nv), half(one%nv, two%nv))
      !$omp do schedule(dynamic)
      do k = 1, n
         do p = 1, one%naux
            call unpack_symmetric(one%nv, one%b_vv(:, p), b_one)
            call unpack_symmetric(two%nv, two%b_vv(:, p), b_two)
            call small_gemm("N", "N", 1.0_dp, b_one, x(:, :, k), 0.0_dp, half)
            call small_gemm("N", "N", 1.0_dp, half, b_two, 1.0_dp, y(:, :, k))
         end do
      end do
      !$omp end do
      deallocate (b_one, b_two, half)
      !$omp end parallel
   end subroutine direct_ladder

   subroutine same_spin_direct_ladder(sp, x, y)
      !! What `same_spin_particle_ladder` adds, by `direct_ladder`
      !!
      !! Over an antisymmetric x the two halves of <ab||cd> give the same, so
      !! c > d of both is every (c,d) of (ac|bd) alone.
      type(ucc_spin_t), intent(in) :: sp
      real(dp), intent(in) :: x(sp%n_ab, sp%n_ij)
      real(dp), intent(inout) :: y(sp%n_ab, sp%n_ij)

      real(dp), allocatable :: square(:, :, :), ladder(:, :, :)
      integer :: a, b, ab, ij

      allocate (square(sp%nv, sp%nv, sp%n_ij), ladder(sp%nv, sp%nv, sp%n_ij), source=0.0_dp)
      do ij = 1, sp%n_ij
         ab = 0
         do a = 2, sp%nv
            do b = 1, a - 1
               ab = ab + 1
               square(a, b, ij) = x(ab, ij)
               square(b, a, ij) = -x(ab, ij)
            end do
         end do
      end do
      call direct_ladder(sp, sp, sp%n_ij, square, ladder)
      do ij = 1, sp%n_ij
         ab = 0
         do a = 2, sp%nv
            do b = 1, a - 1
               ab = ab + 1
               y(ab, ij) = y(ab, ij) + ladder(a, b, ij)
            end do
         end do
      end do
   end subroutine same_spin_direct_ladder

   subroutine same_spin_particle_ladder(sp, x, y)
      !! y(ab,ij) += sum_{c>d} [(ac|bd) - (ad|bc)] x(cd,ij), a batch of `a` at a time
      !!
      !! The matrix is symmetric in its two pairs, so for a batch of rows only the
      !! pairs (cd) up to the batch's own last are formed. No virtual in it is
      !! then above the batch's last `a`, and the packed pairs (bd) wanted are the
      !! leading rows of `b_vv`: one product over contiguous rows, about
      !! n_aux n_vir^4/8 multiplications in all. The pairs (cd) that come before
      !! the batch are used a second time, for the other triangle.
      type(ucc_spin_t), intent(in) :: sp
      real(dp), intent(in) :: x(sp%n_ab, sp%n_ij)
      real(dp), intent(inout) :: y(sp%n_ab, sp%n_ij)

      real(dp), allocatable :: g(:, :), m(:, :)
      integer :: first, last, n_bd, n_ac, ac0, before, n_cd, n_rows

      first = 2
      do while (first <= sp%nv)
         ! Whole values of `a`, `strict_pair(first + 1, 1)` starting the next.
         last = first
         do while (last < sp%nv .and. &
                   strict_pair(last + 1, 1) - strict_pair(first, 1) < LADDER_ROWS)
            last = last + 1
         end do
         n_bd = full_pair(last, last)
         ac0 = full_pair(first, 1) - 1
         n_ac = n_bd - ac0
         before = strict_pair(first, 1) - 1
         n_cd = strict_pair(last, last - 1)
         n_rows = n_cd - before

         ! g(bd, ac) = (bd|ac)
         allocate (g(n_bd, n_ac), m(n_rows, n_cd))
         call gemm_tiled("N", "T", n_bd, n_ac, sp%naux, 1.0_dp, sp%b_vv, sp%n_full, &
                         sp%b_vv(ac0 + 1, 1), sp%n_full, 0.0_dp, g, n_bd)
         call antisymmetric_ladder_rows(first, last, g, m)
         call gemm_tiled("N", "N", n_rows, sp%n_ij, n_cd, 1.0_dp, m, n_rows, x, sp%n_ab, &
                         1.0_dp, y(before + 1, 1), sp%n_ab)
         call gemm_tiled("T", "N", before, sp%n_ij, n_rows, 1.0_dp, m, n_rows, x(before + 1, 1), &
                         sp%n_ab, 1.0_dp, y, sp%n_ab)
         deallocate (g, m)
         first = last + 1
      end do
   end subroutine same_spin_particle_ladder

   subroutine antisymmetric_ladder_rows(first, last, g, m)
      !! m(ab, cd) = (ac|bd) - (ad|bc), for `a` from `first` to `last` and c <= `last`
      integer, intent(in) :: first, last
      real(dp), intent(in) :: g(:, :)
         !! (bd|ac) over packed pairs, the second counted from (first, 1)
      real(dp), intent(out) :: m(:, :)   !! Rows counted from (first, 1)

      integer :: a, b, c, d, cd, ac, ad, bc, ac0, row

      ac0 = full_pair(first, 1) - 1
      !$omp parallel do default(none) shared(first, last, g, m, ac0) &
      !$omp    private(a, b, c, d, cd, ac, ad, bc, row) schedule(dynamic)
      do c = last, 2, -1
         bc = c*(c - 1)/2
         do d = 1, c - 1
            cd = strict_pair(c, d)
            do a = first, last
               row = strict_pair(a, 1) - strict_pair(first, 1)
               ! (ac) is in the batch whichever of the two is larger when c is as
               ! well, and `a` is the larger when it is not. The same of d.
               ac = full_pair(a, c) - ac0
               ad = full_pair(a, d) - ac0
               do b = 1, min(d, a - 1)
                  m(row + b, cd) = g(d*(d - 1)/2 + b, ac) - g(bc + b, ad)
               end do
               do b = d + 1, min(c, a - 1)
                  m(row + b, cd) = g(b*(b - 1)/2 + d, ac) - g(bc + b, ad)
               end do
               do b = c + 1, a - 1
                  m(row + b, cd) = g(b*(b - 1)/2 + d, ac) - g(b*(b - 1)/2 + c, ad)
               end do
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine antisymmetric_ladder_rows

   subroutine antisymmetric_rows(nv, g, k0, m)
      !! m(b k, cd) = (kc|bd) - (kd|bc), over the occupied `k` the third index holds
      integer, intent(in) :: nv
      real(dp), intent(in) :: g(:, :, :)   !! (bd|kc) as (bd, k, c), `bd` packed
      integer, intent(in) :: k0            !! Occupied orbitals before the first wanted
      real(dp), intent(out) :: m(:, :, :)  !! (b, k, cd), c > d

      integer :: b, c, d, k, cd, bd, bc

      !$omp parallel do default(none) shared(nv, g, k0, m) private(c, d, k, b, cd, bd, bc) &
      !$omp    schedule(dynamic)
      do c = nv, 2, -1
         bc = c*(c - 1)/2
         do d = 1, c - 1
            cd = strict_pair(c, d)
            bd = d*(d - 1)/2
            do k = 1, size(m, 2)
               do b = 1, d
                  m(b, k, cd) = g(bd + b, k0 + k, c) - g(bc + b, k0 + k, d)
               end do
               do b = d + 1, c
                  m(b, k, cd) = g(b*(b - 1)/2 + d, k0 + k, c) - g(bc + b, k0 + k, d)
               end do
               do b = c + 1, nv
                  m(b, k, cd) = g(b*(b - 1)/2 + d, k0 + k, c) - g(b*(b - 1)/2 + c, k0 + k, d)
               end do
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine antisymmetric_rows

   subroutine same_spin_singles_ladder(sp, amp, vvov, w)
      !! The singles part `same_spin_ladders` describes, added to `w%y`
      type(ucc_spin_t), intent(in) :: sp
      type(spin_amplitudes_t), intent(in) :: amp
      real(dp), intent(in) :: vvov(:, :, :)
      type(spin_work_t), intent(inout) :: w

      real(dp), allocatable :: m(:, :, :), z(:, :), tz(:, :)
      integer :: no, nv, k, l, a, b, ij, ab, kl, n_ij, batch, k0, n_k

      no = sp%no
      nv = sp%nv
      n_ij = sp%n_ij
      batch = (LADDER_ROWS + nv - 1)/nv
      do k0 = 0, no - 1, batch
         n_k = min(batch, no - k0)
         allocate (m(nv, n_k, sp%n_ab))
         call antisymmetric_rows(nv, vvov, k0, m)
         call gemm_tiled("N", "N", nv*n_k, n_ij, sp%n_ab, 1.0_dp, m, nv*n_k, amp%pairs, &
                         sp%n_ab, 0.0_dp, w%z(k0*nv + 1, 1), nv*no)
         deallocate (m)
      end do

      !$omp parallel default(none) shared(sp, amp, w, no, nv, n_ij) &
      !$omp    private(ij, k, l, kl, a, b, ab, z, tz)
      allocate (z(nv, no), tz(nv, nv))
      !$omp do schedule(static)
      do ij = 1, n_ij
         z = reshape(w%z(:, ij), [nv, no])
         ! Half of the term with two singles, the other half coming from the
         ! antisymmetrisation: Z(b,k) - 1/2 sum_l t1(b,l) hole(kl,ij).
         do k = 2, no
            do l = 1, k - 1
               kl = strict_pair(k, l)
               z(:, k) = z(:, k) - 0.5_dp*amp%t1(:, l)*w%hole(kl, ij)
               z(:, l) = z(:, l) + 0.5_dp*amp%t1(:, k)*w%hole(kl, ij)
            end do
         end do
         call small_gemm("N", "T", 1.0_dp, amp%t1, z, 0.0_dp, tz)
         ab = 0
         do a = 2, nv
            do b = 1, a - 1
               ab = ab + 1
               w%y(ab, ij) = w%y(ab, ij) - tz(a, b) + tz(b, a)
            end do
         end do
      end do
      !$omp end do
      deallocate (z, tz)
      !$omp end parallel
   end subroutine same_spin_singles_ladder

   subroutine opposite_spin_ladders(sp, amp, t2ab, ints, work, clk)
      !! `work%y`: the ladders of the mixed doubles, as (B a, i J)
      !!
      !!     sum_cD (a~c|B~D) t2(c,i,D,J) + sum_kL t2(a,k,B,L) W(kL,iJ)
      !!     W(kL,iJ) = (ki~|LJ~) + sum_cD (kc|LD) t2(c,i,D,J)
      !!
      !! with the singles of the first taken outside as in `same_spin_ladders`:
      !! -sum_k t1(a,k) Z(B,k) - sum_L t1(B,L) Z(L,a), where
      !!
      !!     Z(B,k,iJ) = sum_cD (kc|BD) t2(c,i,D,J) - sum_L t1(B,L) hole(kL,iJ)
      !!     Z(L,a,iJ) = sum_cD (ac|LD) t2(c,i,D,J)
      type(ucc_spin_t), intent(in) :: sp(2)
      type(spin_amplitudes_t), intent(in) :: amp(2)
      real(dp), intent(in) :: t2ab(:, :, :, :)
      type(ucc_integrals_t), intent(in) :: ints
      type(ucc_work_t), intent(inout) :: work
      type(timing_report_t), intent(inout) :: clk

      real(dp), allocatable :: w(:, :), bare(:, :, :, :)
      integer :: oa, ob, va, vb, n_ij, n_ab, i, j, a, b, k, l

      oa = sp(1)%no
      ob = sp(2)%no
      va = sp(1)%nv
      vb = sp(2)%nv
      n_ij = oa*ob
      n_ab = va*vb
      if (n_ij < 1 .or. n_ab < 1) return

      !$omp parallel do default(none) shared(work, t2ab, oa, ob, va, vb) private(j, i, a, b) &
      !$omp    collapse(2) schedule(static)
      do j = 1, ob
         do i = 1, oa
            do a = 1, va
               do b = 1, vb
                  work%x((a - 1)*vb + b, (j - 1)*oa + i) = t2ab(a, i, b, j)
               end do
            end do
         end do
      end do
      !$omp end parallel do

      work%y = 0.0_dp
      if (ucc_ladder_prefers_direct(va, vb, n_ij, sp(1)%naux, .false.)) then
         call direct_ladder(sp(2), sp(1), n_ij, work%x, work%y)
      else
         call opposite_spin_particle_ladder(sp, work%x, work%y)
      end if
      call clk%lap(STAGE_LADDER)

      call gemm_tiled("T", "N", n_ij, n_ij, n_ab, 1.0_dp, ints%oovv_ab, n_ab, work%x, n_ab, &
                      0.0_dp, work%hole, n_ij)
      call opposite_spin_singles_ladder(sp, amp, ints, work)
      call clk%lap(STAGE_LADDER_T1)

      allocate (bare(oa, oa, ob, ob), w(n_ij, n_ij))
      call gemm_tiled("N", "T", oa*oa, ob*ob, sp(1)%naux, 1.0_dp, work%spin(1)%bt_oo, oa*oa, &
                      work%spin(2)%bt_oo, ob*ob, 0.0_dp, bare, oa*oa)
      do j = 1, ob
         do i = 1, oa
            do l = 1, ob
               do k = 1, oa
                  w((l - 1)*oa + k, (j - 1)*oa + i) = work%hole((l - 1)*oa + k, (j - 1)*oa + i) &
                                                      + bare(k, i, l, j)
               end do
            end do
         end do
      end do
      call gemm_tiled("N", "N", n_ab, n_ij, n_ij, 1.0_dp, work%x, n_ab, w, n_ij, 1.0_dp, &
                      work%y, n_ab)
      call clk%lap(STAGE_REST)
   end subroutine opposite_spin_ladders

   subroutine opposite_spin_particle_ladder(sp, x, y)
      !! y(Ba,iJ) += sum_cD (ac|BD) x(Dc,iJ), a batch of alpha virtuals at a time
      !!
      !! `(ac|BD)` is symmetric within each pair. For a batch of `a` it is formed
      !! over packed (BD) and the c up to the batch's last, about n_aux n_vir^4/4
      !! multiplications in all, and the part with c before the batch is used
      !! again with a and c exchanged.
      type(ucc_spin_t), intent(in) :: sp(2)
      real(dp), intent(in) :: x(sp(1)%nv*sp(2)%nv, sp(1)%no*sp(2)%no)
      real(dp), intent(inout) :: y(sp(1)%nv*sp(2)%nv, sp(1)%no*sp(2)%no)

      real(dp), allocatable :: g(:, :), m(:, :, :, :)
      integer :: a, c, va, vb, n_ab, n_ij, batch, a0, n_a, last, ac0, n_ac, n_bd, rows

      va = sp(1)%nv
      vb = sp(2)%nv
      n_bd = sp(2)%n_full
      n_ab = va*vb
      n_ij = size(x, 2)
      batch = (LADDER_ROWS + vb - 1)/vb
      do a0 = 0, va - 1, batch
         n_a = min(batch, va - a0)
         last = a0 + n_a
         rows = vb*n_a
         ac0 = full_pair(a0 + 1, 1) - 1
         n_ac = full_pair(last, last) - ac0
         ! g(BD, ac) = (BD|ac)
         allocate (g(n_bd, n_ac), m(vb, n_a, vb, last))
         call gemm_tiled("N", "T", n_bd, n_ac, sp(1)%naux, 1.0_dp, sp(2)%b_vv, n_bd, &
                         sp(1)%b_vv(ac0 + 1, 1), sp(1)%n_full, 0.0_dp, g, n_bd)
         !$omp parallel do default(none) shared(a0, n_a, ac0, last, vb, g, m) private(c, a) &
         !$omp    schedule(static)
         do c = 1, last
            do a = 1, n_a
               call unpack_symmetric(vb, g(:, full_pair(a0 + a, c) - ac0), m(:, a, :, c))
            end do
         end do
         !$omp end parallel do
         call gemm_tiled("N", "N", rows, n_ij, vb*last, 1.0_dp, m, rows, x, n_ab, 1.0_dp, &
                         y(a0*vb + 1, 1), n_ab)
         call gemm_tiled("T", "N", vb*a0, n_ij, rows, 1.0_dp, m, rows, x(a0*vb + 1, 1), n_ab, &
                         1.0_dp, y, n_ab)
         deallocate (g, m)
      end do
   end subroutine opposite_spin_particle_ladder

   subroutine opposite_spin_singles_ladder(sp, amp, ints, work)
      !! The singles part `opposite_spin_ladders` describes, added to `work%y`
      type(ucc_spin_t), intent(in) :: sp(2)
      type(spin_amplitudes_t), intent(in) :: amp(2)
      type(ucc_integrals_t), intent(in) :: ints
      type(ucc_work_t), intent(inout) :: work

      real(dp), allocatable :: m(:, :, :, :), y(:, :), z_a(:, :), z_b(:, :), hole(:, :)
      integer :: oa, ob, va, vb, n_ab, n_ij, batch, k0, n_k, a0, n_a, k, a, c, d, ij

      oa = sp(1)%no
      ob = sp(2)%no
      va = sp(1)%nv
      vb = sp(2)%nv
      n_ab = va*vb
      n_ij = oa*ob

      batch = (LADDER_ROWS + vb - 1)/vb
      do k0 = 0, oa - 1, batch
         n_k = min(batch, oa - k0)
         allocate (m(vb, n_k, vb, va))
         !$omp parallel do default(none) shared(ints, m, k0, n_k, va, vb) private(c, k) &
         !$omp    schedule(static)
         do c = 1, va
            do k = 1, n_k
               call unpack_symmetric(vb, ints%vvov(2, 1)%v(:, k0 + k, c), m(:, k, :, c))
            end do
         end do
         !$omp end parallel do
         call gemm_tiled("N", "N", vb*n_k, n_ij, n_ab, 1.0_dp, m, vb*n_k, work%x, n_ab, 0.0_dp, &
                         work%z_a(k0*vb + 1, 1), vb*oa)
         deallocate (m)
      end do

      batch = (LADDER_ROWS + ob - 1)/ob
      do a0 = 0, va - 1, batch
         n_a = min(batch, va - a0)
         allocate (m(ob, n_a, vb, va))
         !$omp parallel do default(none) shared(ints, m, a0, n_a, va, vb) private(c, d, a) &
         !$omp    schedule(static)
         do c = 1, va
            do d = 1, vb
               do a = 1, n_a
                  m(:, a, d, c) = ints%vvov(1, 2)%v(full_pair(a0 + a, c), :, d)
               end do
            end do
         end do
         !$omp end parallel do
         call gemm_tiled("N", "N", ob*n_a, n_ij, n_ab, 1.0_dp, m, ob*n_a, work%x, n_ab, 0.0_dp, &
                         work%z_b(a0*ob + 1, 1), ob*va)
         deallocate (m)
      end do

      !$omp parallel default(none) shared(amp, work, oa, ob, va, vb, n_ij) &
      !$omp    private(ij, y, z_a, z_b, hole)
      allocate (y(vb, va), z_a(vb, oa), z_b(ob, va), hole(oa, ob))
      !$omp do schedule(static)
      do ij = 1, n_ij
         z_a = reshape(work%z_a(:, ij), [vb, oa])
         hole = reshape(work%hole(:, ij), [oa, ob])
         call small_gemm("N", "T", -1.0_dp, amp(2)%t1, hole, 1.0_dp, z_a)
         call small_gemm("N", "T", -1.0_dp, z_a, amp(1)%t1, 0.0_dp, y)
         z_b = reshape(work%z_b(:, ij), [ob, va])
         call small_gemm("N", "N", -1.0_dp, amp(2)%t1, z_b, 1.0_dp, y)
         work%y(:, ij) = work%y(:, ij) + reshape(y, [vb*va])
      end do
      !$omp end do
      deallocate (y, z_a, z_b, hole)
      !$omp end parallel
   end subroutine opposite_spin_singles_ladder

   !===========================================================================
   ! The residuals, put together and divided
   !===========================================================================

   subroutine finish_same_spin(sp, w, amp)
      !! New singles, and new doubles over pairs, from one spin's residuals
      !!
      !! `w%h` antisymmetrised in both pairs, and `w%y` already over them.
      type(ucc_spin_t), intent(in) :: sp
      type(spin_work_t), intent(in) :: w
      type(spin_amplitudes_t), intent(inout) :: amp

      integer :: i, j, a, b, ij, ab

      do i = 1, sp%no
         do a = 1, sp%nv
            amp%t1(a, i) = w%r1(a, i)/(sp%eps_o(i) - sp%eps_v(a))
         end do
      end do
      !$omp parallel do default(none) shared(sp, w, amp) private(i, j, a, b, ij, ab) &
      !$omp    schedule(dynamic)
      do i = 2, sp%no
         do j = 1, i - 1
            ij = strict_pair(i, j)
            ab = 0
            do a = 2, sp%nv
               do b = 1, a - 1
                  ab = ab + 1
                  amp%pairs(ab, ij) = w%y(ab, ij) + w%h(a, i, b, j) - w%h(a, j, b, i) &
                                      - w%h(b, i, a, j) + w%h(b, j, a, i)
               end do
            end do
         end do
      end do
      !$omp end parallel do
      call divide_same_spin(sp, amp%pairs)
   end subroutine finish_same_spin

   subroutine finish_opposite_spin(sp, work, t2ab)
      !! New mixed doubles from their residual
      type(ucc_spin_t), intent(in) :: sp(2)
      type(ucc_work_t), intent(in) :: work
      real(dp), intent(inout) :: t2ab(:, :, :, :)

      integer :: i, j, a, b, ij, vb

      vb = sp(2)%nv
      !$omp parallel do default(none) shared(sp, work, t2ab, vb) private(j, b, i, a, ij) &
      !$omp    collapse(2) schedule(static)
      do j = 1, sp(2)%no
         do b = 1, sp(2)%nv
            do i = 1, sp(1)%no
               ij = (j - 1)*sp(1)%no + i
               do a = 1, sp(1)%nv
                  t2ab(a, i, b, j) = (work%r(a, i, b, j) + work%y((a - 1)*vb + b, ij)) &
                                     /(sp(1)%eps_o(i) + sp(2)%eps_o(j) - sp(1)%eps_v(a) &
                                       - sp(2)%eps_v(b))
               end do
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine finish_opposite_spin

end module mqc_czt_ucc
