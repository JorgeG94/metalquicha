!! The (T) correction over an unrestricted reference
module mqc_czt_ucc_triples
   !! Perturbative triples from the fitted integrals of `mqc_czt_ucc_blocks`.
   !!
   !! **Equations.** Raghavachari, Trucks, Pople and Head-Gordon, CPL 157, 479
   !! (1989), as Watts, Gauss and Bartlett write them in spin orbitals, JCP 98,
   !! 8718 (1993):
   !!
   !!     E = 1/36 sum W (W + V)/D
   !!     W = P(i/jk) P(a/bc) [sum_e t2(ae,jk) <ei||bc> - sum_m t2(bc,im) <ma||jk>]
   !!     V = P(i/jk) P(a/bc) t1(a,i) <jk||bc>
   !!
   !! W and V here are the connected and disconnected triples times D. Four spin
   !! cases survive: three electrons of one spin, summed over a > b > c and
   !! i > j > k, and two of one with one of the other, over a > b, i > j and
   !! every C and K. The spin integration is this module's own.
   !!
   !! **One pair of virtuals at a time.** For a pair (a,b) of one spin, W for
   !! every third virtual at once is a handful of matrix products, and is
   !! dropped when its energy has been taken. A thread holds three arrays of
   !! n_occ^3 n_vir and the integrals of a tile of virtuals on either side.
   !! Those integrals are n_occ n_vir^2 a virtual, so on many threads they are
   !! the memory of the calculation, and `share_memory` bounds them.
   use pic_types, only: dp
   use mqc_memory, only: memory_budget
   use pic_blas_interfaces, only: pic_dgemm_x
   use omp_lib, only: omp_get_max_threads
   use mqc_czt_gemm_threads, only: gemm_tiled
   use mqc_czt_ucc_blocks, only: ucc_spin_t, ucc_integrals_t, strict_pair, &
                                 unpack_symmetric
   implicit none
   private

   public :: ucc_triples

   integer, parameter :: LARGEST_TILE = 6
      !! Virtuals on each side of a tile of pairs. Gathering a virtual's integrals
      !! costs n_occ n_vir^2 out of cache, so a tile gathers them for two sides
      !! and uses them for a product of the sides.

   integer, parameter :: TASKS_PER_THREAD = 4

   real(dp), parameter :: SCRATCH_BUDGET_SHARE = 0.5_dp
      !! Part of the free memory all threads' scratch may take together
   real(dp), parameter :: SCRATCH_BLIND_BYTES = 4.0e9_dp
      !! The same where the machine does not say what is free

   type :: slot_t
      !! What the triples need of one virtual `a` of the majority spin
      integer :: virtual = 0   !! Which one is held; zero before any is
      real(dp), allocatable :: anti(:, :, :)    !! (ia|cf) - (ic|af) as (i, c, f)
      real(dp), allocatable :: other(:, :, :)   !! (ia|CF) as (i, C, F)
      real(dp), allocatable :: pair(:, :, :)    !! (KC|af) as (f, C, K)
      real(dp), allocatable :: t_same(:, :, :)  !! t2(a,m,c,i) as (m, i, c)
      real(dp), allocatable :: t_mixed(:, :, :)  !! t2(a,j,C,K) as (j, C, K)
      real(dp), allocatable :: t_turned(:, :, :)  !! The same as (C, j, K)
   end type slot_t

   type :: majority_t
      !! Integrals and amplitudes shared by every pair of one majority spin
      real(dp), allocatable :: t_pair(:, :, :)     !! t2(f,j,c,k) as (f, jk, c), j > k
      real(dp), allocatable :: hole_same(:, :, :)  !! (jc|km) - (kc|jm) as (m, jk, c), j > k
      real(dp), allocatable :: hole_mixed(:, :, :, :)  !! (ja|KM) as (j, K, M, a)
      real(dp), allocatable :: hole_other(:, :, :, :)  !! (KC|im) as (m, i, C, K)
      real(dp), allocatable :: direct(:, :, :, :)  !! (jb|KC) as (b, j, C, K)
   end type majority_t

contains

   subroutine ucc_triples(sp, ints, t1a, t1b, t2aa, t2bb, t2ab, e_triples)
      !! The whole correction: each spin in turn as the majority
      type(ucc_spin_t), intent(in) :: sp(2)
      type(ucc_integrals_t), intent(in) :: ints
      real(dp), intent(in) :: t1a(:, :), t1b(:, :)               !! (a, i)
      real(dp), intent(in) :: t2aa(:, :, :, :), t2bb(:, :, :, :)   !! (a, i, b, j)
      real(dp), intent(in) :: t2ab(:, :, :, :)                   !! Alpha pair first
      real(dp), intent(out) :: e_triples

      real(dp) :: e_alpha, e_beta
      real(dp), allocatable :: t2ba(:, :, :, :)
      integer :: i, j, a, b

      call majority_triples(sp(1), sp(2), ints%vvov(1, 1)%v, ints%vvov(2, 1)%v, &
                            ints%vvov(1, 2)%v, ints%oovv_aa, t1a, t1b, t2aa, t2ab, e_alpha)
      allocate (t2ba(size(t2ab, 3), size(t2ab, 4), size(t2ab, 1), size(t2ab, 2)))
      !$omp parallel do default(none) shared(t2ba, t2ab) private(i, a, j, b) collapse(2) &
      !$omp    schedule(static)
      do i = 1, size(t2ab, 2)
         do a = 1, size(t2ab, 1)
            do j = 1, size(t2ab, 4)
               do b = 1, size(t2ab, 3)
                  t2ba(b, j, a, i) = t2ab(a, i, b, j)
               end do
            end do
         end do
      end do
      !$omp end parallel do
      call majority_triples(sp(2), sp(1), ints%vvov(2, 2)%v, ints%vvov(1, 2)%v, &
                            ints%vvov(2, 1)%v, ints%oovv_bb, t1b, t1a, t2bb, t2ba, e_beta)
      e_triples = e_alpha + e_beta
   end subroutine ucc_triples

   subroutine majority_triples(sp, other, vvov_same, vvov_other, vvov_pair, oovv, &
                               t1, t1_other, t2, t2_mixed, energy)
      !! The triples with all three electrons, or exactly two, of spin `sp`
      type(ucc_spin_t), intent(in) :: sp, other
      real(dp), intent(in) :: vvov_same(:, :, :)    !! (bd|kc) as (bd, k, c), all of `sp`'s spin
      real(dp), intent(in) :: vvov_other(:, :, :)   !! `bd` of the other spin
      real(dp), intent(in) :: vvov_pair(:, :, :)    !! `k` and `c` of the other spin
      real(dp), intent(in) :: oovv(:, :)            !! <ij||ab> as (ab, ij)
      real(dp), intent(in) :: t1(:, :), t1_other(:, :)
      real(dp), intent(in) :: t2(:, :, :, :), t2_mixed(:, :, :, :)   !! `sp`'s pair first
      real(dp), intent(out) :: energy

      type(majority_t) :: maj
      real(dp), allocatable :: e_pair(:)
      integer, allocatable :: tasks(:, :)
      integer :: tile, threads, n_tiles, task, ta, tb
      logical :: mixed

      energy = 0.0_dp
      if (sp%n_ij < 1 .or. sp%n_ab < 1) return
      mixed = other%no > 0 .and. other%nv > 0
      call gather_majority(sp, other, mixed, t2, maj)

      call share_memory(sp, other, mixed, threads, tile)
      ! Largest virtuals first: the same-spin work of a pair grows with its
      ! smaller member.
      n_tiles = (sp%nv + tile - 1)/tile
      allocate (tasks(2, n_tiles*(n_tiles + 1)/2), e_pair(sp%n_ab))
      task = 0
      do ta = n_tiles, 1, -1
         do tb = ta, 1, -1
            task = task + 1
            tasks(:, task) = [ta, tb]
         end do
      end do

      !$omp parallel default(none) &
      !$omp    shared(sp, other, vvov_same, vvov_other, vvov_pair, oovv, t1, t1_other, &
      !$omp           t2, t2_mixed, maj, mixed, tile, tasks, e_pair) num_threads(threads)
      call run_tasks(sp, other, vvov_same, vvov_other, vvov_pair, oovv, t1, t1_other, t2, &
                     t2_mixed, maj, mixed, tile, tasks, e_pair)
      !$omp end parallel

      ! Added in pair order, so the sum does not depend on the thread count.
      energy = sum(e_pair)
   end subroutine majority_triples

   subroutine share_memory(sp, other, mixed, threads, tile)
      !! How many threads to run, and how large a tile, within the memory budget
      !!
      !! The tile gives way first, since a smaller one only gathers integrals
      !! more often, and threads are left out once it is a single virtual. One
      !! thread with that is the least there is, and runs whatever the budget.
      type(ucc_spin_t), intent(in) :: sp, other
      logical, intent(in) :: mixed
      integer, intent(out) :: threads
      integer, intent(out) :: tile   !! Virtuals on a side

      real(dp) :: no, nv, mo, mv, slot, products, room

      no = real(sp%no, dp)
      nv = real(sp%nv, dp)
      ! In numbers: one `slot_t`, and what one pair's products hold.
      slot = no*nv**2 + no**2*nv
      products = 2.0_dp*no*sp%n_ij*nv
      if (mixed) then
         mo = real(other%no, dp)
         mv = real(other%nv, dp)
         slot = slot + no*mv**2 + nv*mv*mo + 2.0_dp*no*mv*mo
         products = max(products, 2.5_dp*no**2*mv*mo)
      end if
      room = memory_budget(SCRATCH_BLIND_BYTES, SCRATCH_BUDGET_SHARE)/8.0_dp

      threads = omp_get_max_threads()
      threads = max(1, int(min(real(threads, dp), room/(2.0_dp*slot + products))))
      ! Smaller tiles, too, where there are too few pairs for the threads:
      ! (n_vir/tile)^2/2 tasks, and at least `TASKS_PER_THREAD` for each.
      tile = int(sp%nv/sqrt(2.0_dp*TASKS_PER_THREAD*threads))
      tile = max(1, min(tile, LARGEST_TILE))
      do while (tile > 1 .and. threads*(2.0_dp*tile*slot + products) > room)
         tile = tile - 1
      end do
   end subroutine share_memory

   subroutine run_tasks(sp, other, vvov_same, vvov_other, vvov_pair, oovv, t1, t1_other, &
                        t2, t2_mixed, maj, mixed, tile, tasks, e_pair)
      !! One thread's share of the tiles, called from inside a parallel region
      type(ucc_spin_t), intent(in) :: sp, other
      real(dp), intent(in) :: vvov_same(:, :, :), vvov_other(:, :, :), vvov_pair(:, :, :)
      real(dp), intent(in) :: oovv(:, :), t1(:, :), t1_other(:, :)
      real(dp), intent(in) :: t2(:, :, :, :), t2_mixed(:, :, :, :)
      type(majority_t), intent(in) :: maj
      logical, intent(in) :: mixed
      integer, intent(in) :: tile          !! Virtuals on a side of a tile
      integer, intent(in) :: tasks(:, :)   !! The two tiles of each task
      real(dp), intent(inout) :: e_pair(:)  !! (ab), each pair written by one thread

      type(slot_t), allocatable :: slots(:, :)
      integer :: first(2), last(2)
      integer :: task, side, a, b

      allocate (slots(tile, 2))
      call allocate_slots(sp, other, mixed, slots)
      !$omp do schedule(dynamic)
      do task = 1, size(tasks, 2)
         first = (tasks(:, task) - 1)*tile + 1
         last = min(tasks(:, task)*tile, sp%nv)
         do side = 1, 2
            do a = first(side), last(side)
               call fill_slot(sp, other, vvov_same, vvov_other, vvov_pair, t2, t2_mixed, &
                              mixed, a, slots(a - first(side) + 1, side))
            end do
         end do
         do a = first(1), last(1)
            do b = first(2), min(last(2), a - 1)
               associate (sa => slots(a - first(1) + 1, 1), sb => slots(b - first(2) + 1, 2), &
                          e => e_pair(strict_pair(a, b)))
                  e = same_spin_energy(sp, maj, sa, sb, a, b, oovv, t1, t2)
                  if (mixed) e = e + mixed_energy(sp, other, maj, sa, sb, a, b, oovv, t1, &
                                                  t1_other, t2, t2_mixed)
               end associate
            end do
         end do
      end do
      !$omp end do
   end subroutine run_tasks

   subroutine gather_majority(sp, other, mixed, t2, maj)
      !! What every pair of one majority spin reads
      type(ucc_spin_t), intent(in) :: sp, other
      logical, intent(in) :: mixed
      real(dp), intent(in) :: t2(:, :, :, :)
      type(majority_t), intent(out) :: maj

      real(dp), allocatable :: g(:, :, :, :)
      integer :: no, nv, mo, mv, j, k, m, c, jk

      no = sp%no
      nv = sp%nv
      allocate (maj%t_pair(nv, sp%n_ij, nv), maj%hole_same(no, sp%n_ij, nv))
      ! g(c,j,k,m) = (jc|km)
      allocate (g(nv, no, no, no))
      call gemm_tiled("N", "T", nv*no, no*no, sp%naux, 1.0_dp, sp%b_vo, nv*no, sp%b_oo, &
                      no*no, 0.0_dp, g, nv*no)
      !$omp parallel do default(none) shared(maj, t2, g, no, nv) private(c, j, k, jk, m) &
      !$omp    schedule(static)
      do c = 1, nv
         do j = 2, no
            do k = 1, j - 1
               jk = strict_pair(j, k)
               maj%t_pair(:, jk, c) = t2(:, j, c, k)
               do m = 1, no
                  maj%hole_same(m, jk, c) = g(c, j, k, m) - g(c, k, j, m)
               end do
            end do
         end do
      end do
      !$omp end parallel do
      deallocate (g)
      if (.not. mixed) return

      mo = other%no
      mv = other%nv
      allocate (g(nv, no, mo, mo), maj%hole_mixed(no, mo, mo, nv))
      call gemm_tiled("N", "T", nv*no, mo*mo, sp%naux, 1.0_dp, sp%b_vo, nv*no, other%b_oo, &
                      mo*mo, 0.0_dp, g, nv*no)
      !$omp parallel do default(none) shared(maj, g, nv, mo) private(c, k, m) schedule(static)
      do c = 1, nv
         do m = 1, mo
            do k = 1, mo
               maj%hole_mixed(:, k, m, c) = g(c, :, k, m)
            end do
         end do
      end do
      !$omp end parallel do
      allocate (maj%hole_other(no, no, mv, mo), maj%direct(nv, no, mv, mo))
      call gemm_tiled("N", "T", no*no, mv*mo, sp%naux, 1.0_dp, sp%b_oo, no*no, other%b_vo, &
                      mv*mo, 0.0_dp, maj%hole_other, no*no)
      call gemm_tiled("N", "T", nv*no, mv*mo, sp%naux, 1.0_dp, sp%b_vo, nv*no, other%b_vo, &
                      mv*mo, 0.0_dp, maj%direct, nv*no)
   end subroutine gather_majority

   subroutine allocate_slots(sp, other, mixed, slots)
      !! Room for a block's virtuals, for one thread
      type(ucc_spin_t), intent(in) :: sp, other
      logical, intent(in) :: mixed
      type(slot_t), intent(inout) :: slots(:, :)   !! (virtual, side)

      integer :: i, side

      do side = 1, 2
         do i = 1, size(slots, 1)
            associate (slot => slots(i, side))
               allocate (slot%anti(sp%no, sp%nv, sp%nv), slot%t_same(sp%no, sp%no, sp%nv))
               if (.not. mixed) cycle
               allocate (slot%other(sp%no, other%nv, other%nv), slot%pair(sp%nv, other%nv, other%no))
               allocate (slot%t_mixed(sp%no, other%nv, other%no))
               allocate (slot%t_turned(other%nv, sp%no, other%no))
            end associate
         end do
      end do
   end subroutine allocate_slots

   subroutine fill_slot(sp, other, vvov_same, vvov_other, vvov_pair, t2, t2_mixed, mixed, &
                        a, slot)
      !! Gather one virtual's integrals and amplitudes, unless they are held already
      type(ucc_spin_t), intent(in) :: sp, other
      real(dp), intent(in) :: vvov_same(:, :, :), vvov_other(:, :, :), vvov_pair(:, :, :)
      real(dp), intent(in) :: t2(:, :, :, :), t2_mixed(:, :, :, :)
      logical, intent(in) :: mixed
      integer, intent(in) :: a
      type(slot_t), intent(inout) :: slot

      real(dp), allocatable :: square(:, :), row(:)
      integer :: i, c, f, k

      if (slot%virtual == a) return
      slot%virtual = a

      allocate (square(sp%nv, sp%nv))
      do i = 1, sp%no
         call unpack_symmetric(sp%nv, vvov_same(:, i, a), square)
         do f = 1, sp%nv
            slot%anti(i, :, f) = square(:, f)
         end do
      end do
      allocate (row(sp%nv))
      do c = 1, sp%nv
         do i = 1, sp%no
            call pair_row(a, vvov_same(:, i, c), row)
            slot%anti(i, c, :) = slot%anti(i, c, :) - row
         end do
      end do
      do c = 1, sp%nv
         do i = 1, sp%no
            slot%t_same(:, i, c) = t2(a, :, c, i)
         end do
      end do
      if (.not. mixed) return

      deallocate (square)
      allocate (square(other%nv, other%nv))
      do i = 1, sp%no
         call unpack_symmetric(other%nv, vvov_other(:, i, a), square)
         do f = 1, other%nv
            slot%other(i, :, f) = square(:, f)
         end do
      end do
      do k = 1, other%no
         do c = 1, other%nv
            call pair_row(a, vvov_pair(:, k, c), slot%pair(:, c, k))
            slot%t_mixed(:, c, k) = t2_mixed(a, :, c, k)
            slot%t_turned(c, :, k) = t2_mixed(a, :, c, k)
         end do
      end do
   end subroutine fill_slot

   pure subroutine pair_row(a, packed, row)
      !! Row `a` of the symmetric matrix `packed` holds
      integer, intent(in) :: a
      real(dp), intent(in) :: packed(:)
      real(dp), intent(out) :: row(:)

      integer :: f

      row(1:a) = packed(a*(a - 1)/2 + 1:a*(a - 1)/2 + a)
      do f = a + 1, size(row)
         row(f) = packed(f*(f - 1)/2 + a)
      end do
   end subroutine pair_row

   function same_spin_energy(sp, maj, sa, sb, a, b, oovv, t1, t2) result(energy)
      !! sum over c < b and i > j > k of W (W + V)/D, three electrons of one spin
      !!
      !! With `anti(xy) = (ix|yf) - (iy|xf)` and G the hole integrals of `maj`,
      !! W is P(i/jk) of
      !!
      !!     sum_f [anti(ab) t2(f,j,c,k) - anti(ac) t2(f,j,b,k) + anti(bc) t2(f,j,a,k)]
      !!     - sum_m [G(m,jk,a) t2(b,m,c,i) - G(m,jk,b) t2(a,m,c,i) + G(m,jk,c) t2(a,m,b,i)]
      type(ucc_spin_t), intent(in) :: sp
      type(majority_t), intent(in) :: maj
      type(slot_t), intent(in) :: sa, sb   !! Of `a` and `b`
      integer, intent(in) :: a, b          !! a > b
      real(dp), intent(in) :: oovv(:, :)
      real(dp), intent(in) :: t1(:, :), t2(:, :, :, :)
      real(dp) :: energy

      real(dp), allocatable :: x(:, :, :), y(:, :, :), w(:, :), v(:, :), k_ab(:, :), t_ab(:, :)
      real(dp) :: d, w_ijk, v_ijk
      integer :: no, nv, n_jk, nc, c, i, j, k, jk, ab, ac, bc

      energy = 0.0_dp
      no = sp%no
      nv = sp%nv
      n_jk = sp%n_ij
      nc = b - 1
      if (nc < 1 .or. no < 3) return
      allocate (x(no, n_jk, nc), y(no, nc, n_jk), w(no, n_jk), v(no, n_jk))
      k_ab = sa%anti(:, b, :)
      t_ab = t2(a, :, b, :)

      call pic_dgemm_x("N", "N", no, n_jk*nc, nv, 1.0_dp, k_ab, no, maj%t_pair, nv, 0.0_dp, x, no)
      call pic_dgemm_x("T", "N", no, n_jk*nc, no, -1.0_dp, t_ab, no, maj%hole_same, no, &
                       1.0_dp, x, no)
      call pic_dgemm_x("N", "N", no*nc, n_jk, nv, -1.0_dp, sa%anti, no*nv, maj%t_pair(1, 1, b), &
                       nv, 0.0_dp, y, no*nc)
      call pic_dgemm_x("N", "N", no*nc, n_jk, nv, 1.0_dp, sb%anti, no*nv, maj%t_pair(1, 1, a), &
                       nv, 1.0_dp, y, no*nc)
      call pic_dgemm_x("T", "N", no*nc, n_jk, no, -1.0_dp, sb%t_same, no, &
                       maj%hole_same(1, 1, a), no, 1.0_dp, y, no*nc)
      call pic_dgemm_x("T", "N", no*nc, n_jk, no, 1.0_dp, sa%t_same, no, &
                       maj%hole_same(1, 1, b), no, 1.0_dp, y, no*nc)

      ab = strict_pair(a, b)
      do c = 1, nc
         ac = strict_pair(a, c)
         bc = strict_pair(b, c)
         do jk = 1, n_jk
            do i = 1, no
               w(i, jk) = x(i, jk, c) + y(i, c, jk)
               v(i, jk) = t1(a, i)*oovv(bc, jk) - t1(b, i)*oovv(ac, jk) + t1(c, i)*oovv(ab, jk)
            end do
         end do
         do i = 3, no
            do j = 2, i - 1
               do k = 1, j - 1
                  w_ijk = w(i, strict_pair(j, k)) - w(j, strict_pair(i, k)) + w(k, strict_pair(i, j))
                  v_ijk = v(i, strict_pair(j, k)) - v(j, strict_pair(i, k)) + v(k, strict_pair(i, j))
                  d = sp%eps_o(i) + sp%eps_o(j) + sp%eps_o(k) - sp%eps_v(a) - sp%eps_v(b) - sp%eps_v(c)
                  energy = energy + w_ijk*(w_ijk + v_ijk)/d
               end do
            end do
         end do
      end do
   end function same_spin_energy

   function mixed_energy(sp, other, maj, sa, sb, a, b, oovv, t1, t1_other, t2, t2_mixed) &
      result(energy)
      !! sum over C, K and i > j of W (W + V)/D, two electrons of `sp`'s spin
      !!
      !! W(ij,C,K) is the sum of
      !!
      !!     sum_f [(KC|af) t2(f,i,b,j) - (KC|bf) t2(f,i,a,j)]
      !!     - sum_m [G(m,ij,a) t2(b,m,C,K) - G(m,ij,b) t2(a,m,C,K)]
      !!     + P(ij) { sum_f [(ia|bf) - (ib|af)] t2(f,j,C,K) - sum_m (KC|im) t2(a,m,b,j) }
      !!     + P(ij) P(ab) { sum_F (ia|CF) t2(b,j,F,K) - sum_M (ia|KM) t2(b,j,C,M) }
      type(ucc_spin_t), intent(in) :: sp, other
      type(majority_t), intent(in) :: maj
      type(slot_t), intent(in) :: sa, sb   !! Of `a` and `b`
      integer, intent(in) :: a, b          !! a > b
      real(dp), intent(in) :: oovv(:, :)
      real(dp), intent(in) :: t1(:, :), t1_other(:, :)
      real(dp), intent(in) :: t2(:, :, :, :), t2_mixed(:, :, :, :)
      real(dp) :: energy

      real(dp), allocatable :: u(:, :, :), x(:, :, :, :), y(:, :, :, :), k_ab(:, :), t_ab(:, :)
      real(dp) :: w, v, d, d_ck
      integer :: no, nv, mo, mv, n_ij, i, j, ij, c, k, ab

      no = sp%no
      nv = sp%nv
      mo = other%no
      mv = other%nv
      n_ij = sp%n_ij
      allocate (u(n_ij, mv, mo), x(no, no, mv, mo), y(no, mv, no, mo))
      k_ab = sa%anti(:, b, :)
      t_ab = t2(a, :, b, :)

      ! u(ij, C, K), already antisymmetric in i and j.
      call pic_dgemm_x("T", "N", n_ij, mv*mo, nv, 1.0_dp, maj%t_pair(1, 1, b), nv, sa%pair, nv, &
                       0.0_dp, u, n_ij)
      call pic_dgemm_x("T", "N", n_ij, mv*mo, nv, -1.0_dp, maj%t_pair(1, 1, a), nv, sb%pair, nv, &
                       1.0_dp, u, n_ij)
      call pic_dgemm_x("T", "N", n_ij, mv*mo, no, -1.0_dp, maj%hole_same(1, 1, a), no, &
                       sb%t_mixed, no, 1.0_dp, u, n_ij)
      call pic_dgemm_x("T", "N", n_ij, mv*mo, no, 1.0_dp, maj%hole_same(1, 1, b), no, &
                       sa%t_mixed, no, 1.0_dp, u, n_ij)

      ! x(i, j, C, K) and y(i, C, j, K), to be antisymmetrised in i and j. The
      ! hole terms are put in with i and j exchanged and so with the other sign.
      call pic_dgemm_x("N", "N", no, no*mv*mo, nv, 1.0_dp, k_ab, no, t2_mixed, nv, 0.0_dp, x, no)
      call pic_dgemm_x("T", "N", no, no*mv*mo, no, 1.0_dp, t_ab, no, maj%hole_other, no, &
                       1.0_dp, x, no)
      call pic_dgemm_x("N", "N", no*mv, no*mo, mv, 1.0_dp, sa%other, no*mv, sb%t_turned, mv, &
                       0.0_dp, y, no*mv)
      call pic_dgemm_x("N", "N", no*mv, no*mo, mv, -1.0_dp, sb%other, no*mv, sa%t_turned, mv, &
                       1.0_dp, y, no*mv)
      call pic_dgemm_x("N", "T", no*mv, no*mo, mo, 1.0_dp, sb%t_mixed, no*mv, &
                       maj%hole_mixed(1, 1, 1, a), no*mo, 1.0_dp, y, no*mv)
      call pic_dgemm_x("N", "T", no*mv, no*mo, mo, -1.0_dp, sa%t_mixed, no*mv, &
                       maj%hole_mixed(1, 1, 1, b), no*mo, 1.0_dp, y, no*mv)

      energy = 0.0_dp
      ab = strict_pair(a, b)
      do k = 1, mo
         do c = 1, mv
            d_ck = other%eps_o(k) - other%eps_v(c) - sp%eps_v(a) - sp%eps_v(b)
            do i = 2, no
               do j = 1, i - 1
                  ij = strict_pair(i, j)
                  w = u(ij, c, k) + x(i, j, c, k) - x(j, i, c, k) + y(i, c, j, k) - y(j, c, i, k)
                  v = t1_other(c, k)*oovv(ab, ij) &
                      + t1(a, i)*maj%direct(b, j, c, k) - t1(a, j)*maj%direct(b, i, c, k) &
                      - t1(b, i)*maj%direct(a, j, c, k) + t1(b, j)*maj%direct(a, i, c, k)
                  d = d_ck + sp%eps_o(i) + sp%eps_o(j)
                  energy = energy + w*(w + v)/d
               end do
            end do
         end do
      end do
   end function mixed_energy

end module mqc_czt_ucc_triples
