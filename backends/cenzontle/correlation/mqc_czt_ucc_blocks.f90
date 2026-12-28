!! Spin-blocked fitted integrals for unrestricted coupled cluster
module mqc_czt_ucc_blocks
   !! The integrals `mqc_czt_ucc` and `mqc_czt_ucc_triples` read, by spin.
   !!
   !! Everything is spatial and carries a spin label: 1 is alpha, 2 is beta. An
   !! orbital pair is always of one spin, so the fitted tensor has one set of
   !! blocks per spin and a four-index integral one per pair of spins,
   !!
   !!     (pq|rs) = sum_P B^P_pq B^P_rs
   !!
   !! with `pq` of the first spin and `rs` of the second.
   !!
   !! **Notation.** Chemists', real orbitals, and the array index order is the
   !! order of the name: `vvov(bd, k, c)` is `(bd|kc)`. Amplitudes and the
   !! blocks they meet run virtual first, `t2(a, i, b, j)`, so that a pair
   !! (a,i) is one contiguous matrix index.
   !!
   !! **Packed pairs.** `full_pair` numbers `hi >= lo` and `strict_pair` numbers
   !! `hi > lo`, both with `lo` fastest, so every pair whose larger member is at
   !! most `n` comes before every other one. The ladder leans on that.
   use pic_types, only: dp
   use mqc_error, only: error_t
   use mqc_czt_integrals, only: czt_molecule_t, build_df_mo_block
   use mqc_czt_gemm_threads, only: gemm_tiled
   implicit none
   private

   public :: ucc_spin_t
   public :: ucc_block_t
   public :: ucc_integrals_t
   public :: build_ucc_spin
   public :: build_ucc_integrals
   public :: ucc_megabytes
   public :: full_pair
   public :: strict_pair
   public :: unpack_symmetric

   type :: ucc_spin_t
      !! One spin's active orbitals and its fitted three-index blocks
      integer :: no = 0       !! Occupied, the frozen core taken out
      integer :: nv = 0       !! Virtual
      integer :: naux = 0     !! Auxiliary functions
      integer :: n_full = 0   !! Virtual pairs a >= b
      integer :: n_ab = 0     !! Virtual pairs a > b
      integer :: n_ij = 0     !! Occupied pairs i > j
      real(dp), allocatable :: eps_o(:), eps_v(:)   !! Orbital energies, hartree
      real(dp), allocatable :: b_oo(:, :)   !! (ij, P), i fastest, square
      real(dp), allocatable :: b_vo(:, :)   !! (ai, P), a fastest
      real(dp), allocatable :: b_vv(:, :)   !! (ab, P), over a >= b as `full_pair` numbers them
   contains
      procedure :: destroy => ucc_spin_destroy
   end type ucc_spin_t

   type :: ucc_block_t
      !! One array of an array of them, whose shapes differ by spin
      real(dp), allocatable :: v(:, :, :)
   end type ucc_block_t

   type :: ucc_integrals_t
      !! The four-index blocks, every one with at least two occupied indices or
      !! one occupied and a packed virtual pair
      type(ucc_block_t) :: vvov(2, 2)
         !! (bd|kc) as (bd, k, c), the packed pair of the first spin and (k,c)
         !! of the second
      real(dp), allocatable :: oovv_aa(:, :), oovv_bb(:, :)
         !! <kl||cd> as (cd, kl), c > d and k > l
      real(dp), allocatable :: oovv_ab(:, :, :, :)
         !! (kc|LD) as (D, c, k, L), lower case alpha and upper beta
      real(dp), allocatable :: exch_a(:, :, :, :), exch_b(:, :, :, :)
         !! (kd|lc) as (c, k, d, l), one spin throughout
      real(dp), allocatable :: exch_ab(:, :, :, :)
         !! (kd|LC) as (C, k, d, L)
   contains
      procedure :: destroy => ucc_integrals_destroy
   end type ucc_integrals_t

contains

   pure subroutine ucc_spin_destroy(this)
      !! Release the tensors
      class(ucc_spin_t), intent(inout) :: this

      if (allocated(this%eps_o)) deallocate (this%eps_o)
      if (allocated(this%eps_v)) deallocate (this%eps_v)
      if (allocated(this%b_oo)) deallocate (this%b_oo)
      if (allocated(this%b_vo)) deallocate (this%b_vo)
      if (allocated(this%b_vv)) deallocate (this%b_vv)
   end subroutine ucc_spin_destroy

   pure subroutine ucc_integrals_destroy(this)
      !! Release every block
      class(ucc_integrals_t), intent(inout) :: this

      integer :: s, t

      do t = 1, 2
         do s = 1, 2
            if (allocated(this%vvov(s, t)%v)) deallocate (this%vvov(s, t)%v)
         end do
      end do
      if (allocated(this%oovv_aa)) deallocate (this%oovv_aa)
      if (allocated(this%oovv_bb)) deallocate (this%oovv_bb)
      if (allocated(this%oovv_ab)) deallocate (this%oovv_ab)
      if (allocated(this%exch_a)) deallocate (this%exch_a)
      if (allocated(this%exch_b)) deallocate (this%exch_b)
      if (allocated(this%exch_ab)) deallocate (this%exch_ab)
   end subroutine ucc_integrals_destroy

   pure function full_pair(p, q) result(pq)
      !! The number of an unordered pair, equal members included
      integer, intent(in) :: p, q
      integer :: pq

      integer :: hi

      hi = max(p, q)
      pq = hi*(hi - 1)/2 + min(p, q)
   end function full_pair

   pure function strict_pair(hi, lo) result(pq)
      !! The number of the pair `hi > lo`
      integer, intent(in) :: hi, lo
      integer :: pq

      pq = (hi - 1)*(hi - 2)/2 + lo
   end function strict_pair

   pure subroutine unpack_symmetric(n, packed, square)
      !! The symmetric matrix whose pairs `full_pair` numbered
      integer, intent(in) :: n
      real(dp), intent(in) :: packed(n*(n + 1)/2)
      real(dp), intent(out) :: square(n, n)

      integer :: hi, first

      do hi = 1, n
         first = hi*(hi - 1)/2
         square(1:hi, hi) = packed(first + 1:first + hi)
         square(hi, 1:hi) = packed(first + 1:first + hi)
      end do
   end subroutine unpack_symmetric

   subroutine build_ucc_spin(mol, aux, coeff, energies, frozen, n_occ, sp, error)
      !! One spin's fitted blocks over its active orbitals
      !!
      !! The integrals are transformed once, over all the active orbitals, and
      !! cut into blocks: the three blocks separately would each evaluate the
      !! three-centre integrals again.
      type(czt_molecule_t), intent(in) :: mol, aux
      real(dp), intent(in) :: coeff(:, :)      !! (n_ao, n_mo), this spin's
      real(dp), intent(in) :: energies(:)      !! (n_mo)
      integer, intent(in) :: frozen            !! Core orbitals left out
      integer, intent(in) :: n_occ             !! Occupied orbitals, the core included
      type(ucc_spin_t), intent(out) :: sp
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: b(:, :)
      integer :: no, nv, n_act, p, i, a, col

      sp%no = n_occ - frozen
      sp%nv = size(coeff, 2) - n_occ
      sp%naux = aux%nao
      sp%n_full = sp%nv*(sp%nv + 1)/2
      sp%n_ab = sp%nv*(sp%nv - 1)/2
      sp%n_ij = sp%no*(sp%no - 1)/2
      sp%eps_o = energies(frozen + 1:n_occ)
      sp%eps_v = energies(n_occ + 1:)

      ! Every block is consumed as `B B^T`, so the cheap factor is safe.
      call build_df_mo_block(mol, aux, coeff(:, frozen + 1:), coeff(:, frozen + 1:), b, &
                             error, fast_factor=.true.)
      if (error%has_error()) return

      no = sp%no
      nv = sp%nv
      n_act = no + nv
      allocate (sp%b_oo(no*no, sp%naux), sp%b_vo(nv*no, sp%naux), sp%b_vv(sp%n_full, sp%naux))
      !$omp parallel do default(none) shared(sp, b, no, nv, n_act) private(p, i, a, col) &
      !$omp    schedule(static)
      do p = 1, sp%naux
         do i = 1, no
            col = (i - 1)*n_act
            sp%b_oo((i - 1)*no + 1:i*no, p) = b(col + 1:col + no, p)
            sp%b_vo((i - 1)*nv + 1:i*nv, p) = b(col + no + 1:col + n_act, p)
         end do
         do a = 1, nv
            col = (no + a - 1)*n_act + no
            sp%b_vv(a*(a - 1)/2 + 1:a*(a + 1)/2, p) = b(col + 1:col + a, p)
         end do
      end do
      !$omp end parallel do
   end subroutine build_ucc_spin

   subroutine build_ucc_integrals(sp, ints)
      !! Every four-index block, from the fitted ones
      type(ucc_spin_t), intent(in) :: sp(2)
      type(ucc_integrals_t), intent(out) :: ints

      real(dp), allocatable :: vovo(:, :, :, :)
      integer :: s, t, c, d, k, l

      do t = 1, 2
         do s = 1, 2
            call build_vvov(sp(s), sp(t), ints%vvov(s, t)%v)
         end do
      end do

      call direct_block(sp(1), sp(1), vovo)
      call pack_antisymmetric(sp(1), vovo, ints%oovv_aa)
      call exchange_order(vovo, ints%exch_a)
      deallocate (vovo)
      call direct_block(sp(2), sp(2), vovo)
      call pack_antisymmetric(sp(2), vovo, ints%oovv_bb)
      call exchange_order(vovo, ints%exch_b)
      deallocate (vovo)

      call direct_block(sp(1), sp(2), vovo)
      call exchange_order(vovo, ints%exch_ab)
      allocate (ints%oovv_ab(sp(2)%nv, sp(1)%nv, sp(1)%no, sp(2)%no))
      !$omp parallel do default(none) shared(ints, vovo, sp) private(l, k, c, d) &
      !$omp    collapse(2) schedule(static)
      do l = 1, sp(2)%no
         do k = 1, sp(1)%no
            do c = 1, sp(1)%nv
               do d = 1, sp(2)%nv
                  ints%oovv_ab(d, c, k, l) = vovo(c, k, d, l)
               end do
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine build_ucc_integrals

   subroutine build_vvov(vv, ov, block)
      !! (bd|kc) as (bd, k, c), `bd` packed and of spin `vv`
      type(ucc_spin_t), intent(in) :: vv, ov
      real(dp), allocatable, intent(out) :: block(:, :, :)

      real(dp), allocatable :: b_ov(:, :)
      integer :: p, k, c

      ! The pair runs occupied-fastest here and virtual-fastest in `b_vo`.
      allocate (b_ov(ov%no*ov%nv, ov%naux))
      !$omp parallel do default(none) shared(b_ov, ov) private(p, c, k) schedule(static)
      do p = 1, ov%naux
         do c = 1, ov%nv
            do k = 1, ov%no
               b_ov((c - 1)*ov%no + k, p) = ov%b_vo((k - 1)*ov%nv + c, p)
            end do
         end do
      end do
      !$omp end parallel do
      allocate (block(vv%n_full, ov%no, ov%nv))
      call gemm_tiled("N", "T", vv%n_full, ov%no*ov%nv, vv%naux, 1.0_dp, vv%b_vv, &
                      max(1, vv%n_full), b_ov, max(1, ov%no*ov%nv), 0.0_dp, block, &
                      max(1, vv%n_full))
   end subroutine build_vvov

   subroutine direct_block(one, two, vovo)
      !! (ck|dl) as (c, k, d, l), the first pair of spin `one`
      type(ucc_spin_t), intent(in) :: one, two
      real(dp), allocatable, intent(out) :: vovo(:, :, :, :)

      integer :: n1, n2

      n1 = one%nv*one%no
      n2 = two%nv*two%no
      allocate (vovo(one%nv, one%no, two%nv, two%no))
      call gemm_tiled("N", "T", n1, n2, one%naux, 1.0_dp, one%b_vo, max(1, n1), &
                      two%b_vo, max(1, n2), 0.0_dp, vovo, max(1, n1))
   end subroutine direct_block

   subroutine pack_antisymmetric(sp, vovo, packed)
      !! <kl||cd> = (ck|dl) - (dk|cl) as (cd, kl), c > d and k > l
      type(ucc_spin_t), intent(in) :: sp
      real(dp), intent(in) :: vovo(:, :, :, :)
      real(dp), allocatable, intent(out) :: packed(:, :)

      integer :: c, d, k, l, cd, kl

      allocate (packed(sp%n_ab, sp%n_ij))
      !$omp parallel do default(none) shared(packed, vovo, sp) private(k, l, kl, c, d, cd) &
      !$omp    schedule(dynamic)
      do k = 2, sp%no
         do l = 1, k - 1
            kl = strict_pair(k, l)
            cd = 0
            do c = 2, sp%nv
               do d = 1, c - 1
                  cd = cd + 1
                  packed(cd, kl) = vovo(c, k, d, l) - vovo(d, k, c, l)
               end do
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine pack_antisymmetric

   subroutine exchange_order(vovo, exch)
      !! (dk|cl) as (c, k, d, l), from the same integrals as (d, k, c, l)
      real(dp), intent(in) :: vovo(:, :, :, :)
      real(dp), allocatable, intent(out) :: exch(:, :, :, :)

      integer :: c, d, k, l

      allocate (exch(size(vovo, 3), size(vovo, 2), size(vovo, 1), size(vovo, 4)))
      !$omp parallel do default(none) shared(exch, vovo) private(l, d, k, c) &
      !$omp    collapse(2) schedule(static)
      do l = 1, size(vovo, 4)
         do d = 1, size(vovo, 1)
            do k = 1, size(vovo, 2)
               do c = 1, size(vovo, 3)
                  exch(c, k, d, l) = vovo(d, k, c, l)
               end do
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine exchange_order

   pure function ucc_megabytes(sp) result(mb)
      !! What the fitted tensors and the four-index blocks hold, in MB
      type(ucc_spin_t), intent(in) :: sp(2)
      real(dp) :: mb

      real(dp) :: ov(2)
      real(dp) :: elements
      integer :: s, t

      ov = real(sp%no, dp)*real(sp%nv, dp)
      elements = 0.0_dp
      do s = 1, 2
         elements = elements + real(sp(s)%naux, dp) &
                    *(real(sp(s)%no, dp)**2 + ov(s) + real(sp(s)%n_full, dp)) &
                    + ov(s)**2 + real(sp(s)%n_ab, dp)*real(sp(s)%n_ij, dp)
         do t = 1, 2
            elements = elements + real(sp(s)%n_full, dp)*ov(t)
         end do
      end do
      elements = elements + 2.0_dp*ov(1)*ov(2)
      mb = elements*8.0_dp/1.0e6_dp
   end function ucc_megabytes

end module mqc_czt_ucc_blocks
