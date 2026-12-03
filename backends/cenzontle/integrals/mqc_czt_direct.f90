module mqc_czt_direct
   !! Direct Fock construction: integrals consumed as produced, never stored
   !!
   !! The in-core path in `mqc_czt_integrals` holds all n^4 integrals -- 65 GB
   !! at three hundred basis functions -- and is a reference implementation rather
   !! than a method. This builds the Fock matrix without ever forming the tensor.
   !!
   !! Three things make it work, following Huang, Sherrill and Chow
   !! [JCP 152, 024122 (2020)], Algorithm 1:
   !!
   !! **Permutational symmetry.** (MN|PQ) is invariant under swapping M and N,
   !! swapping P and Q, and swapping the pairs -- eightfold. Only quartets with
   !! M >= N, P >= Q and (MN) >= (PQ) are computed, and each contributes to six
   !! Fock blocks rather than one.
   !!
   !! **Schwarz screening.** |(MN|PQ)| <= Q_MN Q_PQ with Q_MN = sqrt(max|(MN|MN)|),
   !! by Cauchy-Schwarz. Quartets whose bound is below threshold are skipped
   !! without being computed, which turns the formal n^4 into roughly n^2 for
   !! extended systems.
   !!
   !! **libcint's optimizer.** CINTOpt precomputes per-shell-pair data reused
   !! across quartet calls. Created once per Fock build.
   !!
   !! **The degeneracy factors test shell equality, not function equality.** A
   !! quartet where M == N already has both (mu nu|..) and (nu mu|..) inside its
   !! own block, so that permutation must not be counted again. Getting it wrong
   !! produces a Fock matrix wrong by a factor of two on its diagonal blocks
   !! only; `check_direct` compares against the in-core build elementwise.
   use pic_types, only: dp, int64, int_index, default_int
   use pic_blas_interfaces, only: pic_dgemm_x, pic_gemv
   use pic_sorting, only: sort_index
   use pic_timer, only: timer_type
   use, intrinsic :: iso_c_binding, only: c_ptr, c_null_ptr
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_czt_integrals, only: czt_molecule_t, shell_dim, &
                                two_electron_block, two_electron_optimizer, &
                                eri_shell_table_t, eri_shell_table, &
                                eri_schwarz_collapse
   use libcint_fortran, only: libcint_del_optimizer, LIBCINT_PTR_RANGE_OMEGA, &
                              LIBCINT_ATOM_OF, LIBCINT_ANG_OF, LIBCINT_NPRIM_OF, &
                              LIBCINT_NCTR_OF
   implicit none
   private

   public :: schwarz_bounds
   public :: shell_density_max
   public :: block_density_max
   public :: pair_degeneracy
   public :: pair_work_order
   public :: shell_images, pair_leads, quartet_orbit
      !! The petite list, shared with the two-electron gradient
   public :: omp_threads
   public :: build_fock
   public :: build_fock_direct
   public :: coulomb_from_blocks
   public :: build_fock_direct_many
   public :: build_fock_direct_nosym
   public :: build_fock_direct_uhf
   public :: build_fock_direct_uhf_many
   public :: direct_stats_t
   public :: DEFAULT_SCREEN_TOL

   real(dp), parameter :: DEFAULT_SCREEN_TOL = 1.0e-11_dp
   integer, parameter :: GEMM_SETS = 16
      !! Batches at least this wide contract each quartet through the BLAS
      !! rather than element by element. Below it the products are too thin to
      !! repay the call.
   integer, parameter :: GEMM_ELEMENTS = 64
      !! And the quartet block needs this many integrals for the same reason:
      !! an `(ss|ss)` quartet is one number.
   integer, parameter :: FOCK_TILE_FUNCS = 32
      !! Functions per shell tile in the batched build's quartet loop. About
      !! one heavy atom in a double-zeta basis; the twelve blocks a tile
      !! quartet touches are `12 * FOCK_TILE_FUNCS**2 * n_set` doubles.
      !! Quartets whose Schwarz bound falls below this are skipped.
      !!
      !! The GTFock paper's value. The count of surviving quartets is
      !! insensitive to the threshold over a decade or so.

   type :: direct_stats_t
      !! What a Fock build did, so screening can be reported rather than assumed
      integer(int64) :: quartets_total = 0     !! Unique quartets before screening
      integer(int64) :: quartets_computed = 0  !! Quartets actually handed to libcint
      integer(int64) :: quartets_screened = 0  !! Skipped, either test
      integer(int64) :: screened_schwarz = 0
         !! Skipped because the integral itself is negligible. Depends on the
         !! basis and the geometry only, so this number is the same at every
         !! iteration of an SCF.
      real(dp) :: thread_imbalance = 1.0_dp
         !! Slowest thread's time on the quartet loop divided by the mean. One is
         !! perfect balance. A ratio within a single run, so contention on a
         !! shared node largely divides out.
      integer(int64) :: screened_density = 0
         !! Skipped because the *contribution* is negligible although the
         !! integral is not -- the extra reach the density weighting buys, and
         !! exactly reproducible where a wall-time measurement of it is not.
   contains
      procedure :: screened_fraction => stats_screened_fraction
   end type direct_stats_t

contains

   pure function stats_screened_fraction(this) result(fraction)
      !! Fraction of unique quartets that screening removed
      class(direct_stats_t), intent(in) :: this
      real(dp) :: fraction

      if (this%quartets_total <= 0) then
         fraction = 0.0_dp
      else
         fraction = real(this%quartets_screened, dp)/real(this%quartets_total, dp)
      end if
   end function stats_screened_fraction

   subroutine schwarz_bounds(mol, bounds, error)
      !! Q_MN = sqrt(max |(MN|MN)|) for every shell pair
      !!
      !! Costs n_shells^2 quartet evaluations, done once per geometry: the bounds
      !! depend on the basis and the positions, not the density, so a whole SCF
      !! reuses one set.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), allocatable, intent(out) :: bounds(:, :)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: buf(:)
      integer :: shls(4)
      integer :: ish, jsh, di, dj, ret, block_max
      real(dp) :: largest

      block_max = 1
      do ish = 1, mol%nbas
         block_max = max(block_max, mol%shell_offset(ish + 1) - mol%shell_offset(ish))
      end do

      allocate (bounds(mol%nbas, mol%nbas))
      allocate (buf(block_max**4))
      bounds = 0.0_dp

      do ish = 1, mol%nbas
         di = shell_dim(mol%cartesian, ish - 1, mol%bas)
         do jsh = 1, ish
            dj = shell_dim(mol%cartesian, jsh - 1, mol%bas)
            shls = [ish - 1, jsh - 1, ish - 1, jsh - 1]
            ret = two_electron_block(mol%cartesian, buf, shls, mol%atm, mol%natm, &
                                     mol%bas, mol%nbas, mol%env)
            if (ret == 0) then
               largest = 0.0_dp
            else
               ! (MN|MN) is positive semidefinite on its diagonal, but take the
               ! absolute value anyway: the bound is what matters, not the sign.
               largest = maxval(abs(buf(1:(di*dj)**2)))
            end if
            bounds(ish, jsh) = sqrt(largest)
            bounds(jsh, ish) = bounds(ish, jsh)
         end do
      end do

      if (all(bounds <= 0.0_dp)) then
         call error%set(ERROR_VALIDATION, "Schwarz bounds are all zero; the basis is empty or broken")
      end if

      deallocate (buf)
   end subroutine schwarz_bounds

   integer function omp_threads() result(n)
      !! Threads available to the NEXT parallel region, or one without OpenMP
      !!
      !! `omp_get_max_threads()`, so this is an upper bound and not a count of
      !! what ran: dynamic adjustment or a `num_threads` clause can give fewer.
      !! Right for sizing per-thread storage before a region, wrong for
      !! normalising anything measured inside one -- count those in the region.
!$    use omp_lib, only: omp_get_max_threads
      n = 1
!$    n = omp_get_max_threads()
   end function omp_threads

   subroutine pair_work_order(pair_i, pair_j, dims, order)
      !! Task indices sorted by descending cost
      !!
      !! Task `ij` runs `kl = 1..ij`, so its cost is the block size of pair `ij`
      !! times the block sizes of every pair at or before it -- growing roughly
      !! linearly in `ij`, but not monotonically, because a pair of two d shells
      !! is thirty-six function pairs where two s shells are one.
      !!
      !! `schedule(dynamic)` hands tasks out in order, so ascending order
      !! dispatches the most expensive task last and finishes with every other
      !! thread idle behind it. Sorting on the estimated cost fixes both the
      !! trend and the variation within it.
      !!
      !! The cost is the unscreened function-quartet count, so screening makes
      !! this an estimate; the ordering only has to be roughly right.
      integer, intent(in) :: pair_i(:), pair_j(:), dims(:)
      integer, allocatable, intent(out) :: order(:)

      integer(int64), allocatable :: cost(:)
      integer(int_index), allocatable :: perm(:)
      integer(int64) :: cumulative, block
      integer :: k, npair

      npair = size(pair_i)
      allocate (cost(npair), perm(npair), order(npair))

      cumulative = 0_int64
      do k = 1, npair
         block = int(dims(pair_i(k)), int64)*int(dims(pair_j(k)), int64)
         cumulative = cumulative + block
         cost(k) = block*cumulative
      end do

      call sort_index(cost, perm, reverse=.true.)
      order = int(perm)
   end subroutine pair_work_order

   subroutine shell_density_max(mol, density, dsh)
      !! The largest |D| in each shell-pair block
      !!
      !! A quartet multiplies six density elements, and if all six are negligible
      !! it contributes nothing however large the integral is. The Schwarz bound
      !! alone cannot see that.
      !!
      !! Blocked to shells because the screening decision is made per shell
      !! quartet, and it has to be the largest in the block or the bound would
      !! not be one. Rebuilt every Fock build, unlike the Schwarz bounds: this
      !! one is a property of the density.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: density(:, :)
      real(dp), allocatable, intent(out) :: dsh(:, :)

      integer, allocatable :: offs(:), dims(:)
      integer :: ish

      allocate (offs(mol%nbas), dims(mol%nbas))
      do ish = 1, mol%nbas
         offs(ish) = mol%shell_offset(ish)
         dims(ish) = shell_dim(mol%cartesian, ish - 1, mol%bas)
      end do
      call block_density_max(density, mol%nbas, offs, dims, dsh)
   end subroutine shell_density_max

   subroutine block_density_max(density, nbas, offs, dims, dsh)
      !! `shell_density_max` over an explicit shell blocking
      !!
      !! Split out so the Fock builders can block the density to whatever shell
      !! table their quartet loop runs over -- the fused-sp view when the
      !! molecule carries one -- while `shell_density_max` keeps answering per
      !! split shell for any caller blocked that way.
      real(dp), intent(in) :: density(:, :)
      integer, intent(in) :: nbas
      integer, intent(in) :: offs(:)   !! First AO of each shell, 0-based
      integer, intent(in) :: dims(:)   !! Functions per shell
      real(dp), allocatable, intent(out) :: dsh(:, :)

      integer :: ish, jsh, oi, oj, di, dj

      allocate (dsh(nbas, nbas))
      dsh = 0.0_dp
      do ish = 1, nbas
         oi = offs(ish)
         di = dims(ish)
         do jsh = 1, ish
            oj = offs(jsh)
            dj = dims(jsh)
            dsh(ish, jsh) = maxval(abs(density(oi + 1:oi + di, oj + 1:oj + dj)))
            dsh(jsh, ish) = dsh(ish, jsh)
         end do
      end do
   end subroutine block_density_max

   pure function density_weight(dsh, s1, s2, s3, s4, jf, kq, deg) result(denmax)
      !! Largest density contribution this quartet can make, per unit integral
      !!
      !! The six elements are the six the Fock updates read, with the weights
      !! they are multiplied by, so `bound * denmax` bounds the largest change any
      !! one Fock element can see from this quartet.
      !!
      !! `deg` belongs in here: the permutational factor multiplies the
      !! contribution, so leaving it out would make the bound smaller than the
      !! thing it bounds.
      real(dp), intent(in) :: dsh(:, :)
      integer, intent(in) :: s1, s2, s3, s4
      real(dp), intent(in) :: jf, kq, deg
      real(dp) :: denmax

      denmax = deg*max(jf*dsh(s1, s2), jf*dsh(s3, s4), &
                       kq*dsh(s1, s3), kq*dsh(s1, s4), &
                       kq*dsh(s2, s3), kq*dsh(s2, s4))
   end function density_weight

   pure subroutine shell_tiles(dims, budget, first, last, ntile)
      !! Consecutive shells grouped into tiles of at most `budget` functions
      !!
      !! A shell wider than the budget is a tile of its own. `first(t)` and
      !! `last(t)` are shell indices, inclusive.
      integer, intent(in) :: dims(:)
      integer, intent(in) :: budget
      integer, allocatable, intent(out) :: first(:), last(:)
      integer, intent(out) :: ntile

      integer :: s, nbas, used
      integer, allocatable :: f(:), l(:)

      nbas = size(dims)
      allocate (f(nbas), l(nbas))
      ntile = 0
      used = 0
      do s = 1, nbas
         if (ntile == 0 .or. used + dims(s) > budget) then
            ntile = ntile + 1
            f(ntile) = s
            used = 0
         end if
         l(ntile) = s
         used = used + dims(s)
      end do
      first = f(1:ntile)
      last = l(1:ntile)
   end subroutine shell_tiles

   subroutine shell_images(tab, atom_images, images, error)
      !! Where each operation of a point group sends each shell of `tab`
      !!
      !! Symmetry-equivalent atoms carry the same shells in the same order, so
      !! the image of an atom's k-th shell is the image atom's k-th shell.
      type(eri_shell_table_t), intent(in) :: tab
      integer, intent(in) :: atom_images(:, :)   !! (natm, nop), atoms 1-based
      integer, allocatable, intent(out) :: images(:, :)   !! (tab%nbas, nop), shells 1-based
      type(error_t), intent(inout) :: error

      integer, allocatable :: rank(:), count(:), first(:), on_atom(:)
      integer :: natm, nop, s, a, g, t

      natm = size(atom_images, 1)
      nop = size(atom_images, 2)
      allocate (rank(tab%nbas), count(natm), first(natm + 1), on_atom(tab%nbas))
      count = 0
      do s = 1, tab%nbas
         a = tab%bas(LIBCINT_ATOM_OF, s) + 1
         if (a < 1 .or. a > natm) then
            call error%set(ERROR_VALIDATION, "skeleton build: the atom images "// &
                           "do not cover the atoms of this basis")
            return
         end if
         count(a) = count(a) + 1
         rank (s) = count(a)
      end do
      first(1) = 0
      do a = 1, natm
         first(a + 1) = first(a) + count(a)
      end do
      do s = 1, tab%nbas
         a = tab%bas(LIBCINT_ATOM_OF, s) + 1
         on_atom(first(a) + rank(s)) = s
      end do

      allocate (images(tab%nbas, nop))
      do g = 1, nop
         do s = 1, tab%nbas
            a = atom_images(tab%bas(LIBCINT_ATOM_OF, s) + 1, g)
            if (rank(s) > count(a)) then
               call error%set(ERROR_VALIDATION, "skeleton build: two atoms a "// &
                              "symmetry operation exchanges carry different shells")
               return
            end if
            t = on_atom(first(a) + rank(s))
            if (tab%bas(LIBCINT_ANG_OF, t) /= tab%bas(LIBCINT_ANG_OF, s) .or. &
                tab%bas(LIBCINT_NPRIM_OF, t) /= tab%bas(LIBCINT_NPRIM_OF, s) .or. &
                tab%bas(LIBCINT_NCTR_OF, t) /= tab%bas(LIBCINT_NCTR_OF, s)) then
               call error%set(ERROR_VALIDATION, "skeleton build: two atoms a "// &
                              "symmetry operation exchanges carry different shells")
               return
            end if
            images(s, g) = t
         end do
      end do
   end subroutine shell_images

   pure function pair_key(a, b) result(key)
      !! The position of the unordered shell pair {a, b} in the triangle
      integer, intent(in) :: a, b
      integer(int64) :: key
      integer(int64) :: hi, lo

      hi = int(max(a, b), int64)
      lo = int(min(a, b), int64)
      key = hi*(hi - 1_int64)/2_int64 + lo
   end function pair_key

   pure function pair_leads(images, s1, s2) result(leads)
      !! Whether no operation sends the pair {s1, s2} to a later pair
      integer, intent(in) :: images(:, :)
      integer, intent(in) :: s1, s2
      logical :: leads
      integer :: g
      integer(int64) :: own

      own = pair_key(s1, s2)
      leads = .true.
      do g = 1, size(images, 2)
         if (pair_key(images(s1, g), images(s2, g)) > own) then
            leads = .false.
            return
         end if
      end do
   end function pair_leads

   pure function quartet_orbit(images, s1, s2, s3, s4) result(orbit)
      !! How many distinct quartets the group maps (s1 s2|s3 s4) onto, or zero
      !!
      !! Zero when some operation sends it to a later quartet, so that exactly
      !! one member of every such set returns its size. Quartets are compared
      !! up to the eight index permutations of an integral.
      integer, intent(in) :: images(:, :)
      integer, intent(in) :: s1, s2, s3, s4
      real(dp) :: orbit
      integer :: g, fixed
      integer(int64) :: bra, ket, own_hi, own_lo, hi, lo

      bra = pair_key(s1, s2)
      ket = pair_key(s3, s4)
      own_hi = max(bra, ket)
      own_lo = min(bra, ket)
      fixed = 0
      orbit = 0.0_dp
      do g = 1, size(images, 2)
         bra = pair_key(images(s1, g), images(s2, g))
         ket = pair_key(images(s3, g), images(s4, g))
         hi = max(bra, ket)
         lo = min(bra, ket)
         if (hi > own_hi .or. (hi == own_hi .and. lo > own_lo)) return
         if (hi == own_hi .and. lo == own_lo) fixed = fixed + 1
      end do
      orbit = real(size(images, 2), dp)/real(fixed, dp)
   end function quartet_orbit

   pure function pair_degeneracy(s1, s2, s3, s4) result(deg)
      !! The eightfold permutational weight this quartet carries
      !!
      !! Shell equality, not function equality: a block with s1 == s2 already
      !! contains both orderings of its function pair, so the permutation is
      !! covered and must not be counted again. Getting it wrong produces a Fock
      !! matrix wrong by a factor of two on its diagonal blocks only.
      integer, intent(in) :: s1, s2, s3, s4
      real(dp) :: deg

      deg = 1.0_dp
      if (s1 /= s2) deg = deg*2.0_dp
      if (s3 /= s4) deg = deg*2.0_dp
      if (.not. (s1 == s3 .and. s2 == s4)) deg = deg*2.0_dp
   end function pair_degeneracy

   subroutine build_fock(h, eri, density, fock, k_scale, j_scale)
      !! `F = H + J - K/2` from a stored two-electron tensor
      !!
      !! The one build here that is not integral-direct, and it lives beside
      !! the others rather than in `mqc_czt_rhf` -- which re-exports it, so
      !! every existing caller is unaffected -- because the shared response
      !! product needs it and `mqc_czt_rhf` sits above the module that holds
      !! that. Keeping it there made a cycle.
      !!
      !! **Correct for an antisymmetric density as well as a symmetric one.**
      !! Nothing here assumes either, and the Coulomb term vanishes of its own
      !! accord for an antisymmetric density because the integral is symmetric
      !! in the contracted pair.
      !!
      !! **Blocked over the ket pair, not over the target element.** For a fixed
      !! `(c, d)` the slice `eri(:, :, c, d)` is contiguous and carries both
      !! terms: Coulomb is `J += D(c,d) * eri(:,:,c,d)`, an axpy over the block,
      !! and exchange is `K(:,c) += eri(:,:,c,d) . D(:,d)`, a matrix-vector
      !! product on the same block. The tensor is walked once, in order, and
      !! each block used twice while it is still in cache.
      real(dp), intent(in) :: h(:, :), eri(:, :, :, :), density(:, :)
      real(dp), intent(out) :: fock(:, :)
      real(dp), intent(in), optional :: k_scale   !! Exact-exchange fraction, default one
      real(dp), intent(in), optional :: j_scale
         !! Coulomb fraction, default one. Zero is the triplet response, whose
         !! two-electron part is exchange alone -- the Coulomb term couples to
         !! the total density change, and a triplet excitation makes none.

      integer :: a, b, c, d, n
      real(dp) :: kf, jf, dcd
      real(dp), allocatable :: j_mat(:, :), k_mat(:, :), j_local(:, :)
      logical :: want_j

      n = size(h, 1)
      kf = 0.5_dp
      if (present(k_scale)) kf = 0.5_dp*k_scale
      jf = 1.0_dp
      if (present(j_scale)) jf = j_scale
      ! An exact zero and not a tolerance: `j_scale` is a coefficient a caller
      ! writes down, not a converged quantity, and the two callers that turn
      ! the Coulomb term off pass a literal zero.
      want_j = jf /= 0.0_dp

      allocate (j_mat(n, n), k_mat(n, n))
      j_mat = 0.0_dp
      k_mat = 0.0_dp

      ! Threaded over `c`, which makes the exchange update safe without a
      ! reduction: `K(:, c)` belongs to exactly one thread. Coulomb accumulates
      ! over every `(c, d)` and does need one, as a single n*n array per thread
      ! merged once.
      !
      ! The `if` keeps genuinely tiny systems serial: the response solver enters
      ! this region tens of thousands of times, and for a handful of basis
      ! functions the barriers cost more than the arithmetic.
      !$omp parallel default(none) private(a, b, c, d, dcd, j_local) &
      !$omp shared(n, eri, density, j_mat, k_mat, want_j) if(n >= 16)
      allocate (j_local(n, n))
      j_local = 0.0_dp
      !$omp do schedule(static)
      do c = 1, n
         do d = 1, n
            ! Skipped, not scaled afterwards: this is the whole O(n^4) Coulomb
            ! accumulation, and a triplet response or a long-range exchange
            ! pass would otherwise pay for every term of a matrix it then
            ! multiplies by zero. The direct builds have always skipped it.
            if (want_j) then
               dcd = density(c, d)
               do b = 1, n
                  do a = 1, n
                     j_local(a, b) = j_local(a, b) + dcd*eri(a, b, c, d)
                  end do
               end do
            end if
            ! beta = 1 to accumulate over d rather than overwrite.
            call pic_gemv(eri(:, :, c, d), density(:, d), k_mat(:, c), beta=1.0_dp)
         end do
      end do
      !$omp end do
      if (want_j) then
         !$omp critical(mqc_build_fock_coulomb)
         j_mat = j_mat + j_local
         !$omp end critical(mqc_build_fock_coulomb)
      end if
      deallocate (j_local)
      !$omp end parallel

      if (want_j) then
         fock = h + jf*j_mat - kf*k_mat
      else
         fock = h - kf*k_mat
      end if
      deallocate (j_mat, k_mat)
   end subroutine build_fock

   subroutine build_fock_direct(mol, h, density, bounds, fock, stats, error, screen_tol, &
                                k_scale, j_scale, omega, density_screen, atom_images)
      !! F = H + J - K/2, without forming the integral tensor
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: h(:, :)          !! Core Hamiltonian
      real(dp), intent(in) :: density(:, :)    !! D = 2 C_occ C_occ^T
      real(dp), intent(in) :: bounds(:, :)     !! From `schwarz_bounds`
      real(dp), intent(out) :: fock(:, :)
      type(direct_stats_t), intent(out) :: stats
      type(error_t), intent(inout) :: error
      real(dp), intent(in), optional :: screen_tol
      real(dp), intent(in), optional :: k_scale
         !! Fraction of exact exchange to keep. One is Hartree-Fock and the
         !! default; zero is pure density-functional exchange; a hybrid is
         !! between.
      real(dp), intent(in), optional :: j_scale
         !! Fraction of the Coulomb term, default one. Zero is what a
         !! range-separated hybrid's *second* pass wants: a long-range exchange
         !! matrix and nothing else.
      real(dp), intent(in), optional :: omega
         !! Range-separation parameter. Zero, the default, is the full Coulomb
         !! kernel. Positive gives the long-range erf-attenuated one and negative
         !! the short-range complement, through `env(PTR_RANGE_OMEGA)`.
         !!
         !! The Schwarz bounds passed in are the full-kernel ones and stay valid
         !! here without being rebuilt: erf(omega r)/r <= 1/r pointwise, so an
         !! attenuated quartet is never larger than the bound screening it, and
         !! the screening can only become conservative rather than wrong.
      logical, intent(in), optional :: density_screen
         !! Weight the Schwarz bound by the density it multiplies before
         !! screening (default true). An SCF wants it.
         !!
         !! **A CPHF response build must pass false.** Its `density` is a Krylov
         !! trial vector the solver drives towards zero, so a screen keyed on the
         !! density's magnitude tightens as the solve proceeds: the operator
         !! stops being the same linear map from one matvec to the next and the
         !! iteration cannot converge. False recovers the plain Schwarz screen,
         !! which depends on the basis alone, and is bit-for-bit equal to
         !! `build_fock_direct_many` with one density.

      integer, allocatable, intent(in), optional :: atom_images(:, :)
         !! (natm, nop): the atom each operation of a point group sends each
         !! atom to. Present and allocated, only one quartet of every set the
         !! group maps onto each other is computed, weighted by the size of the
         !! set, and what comes back is a *skeleton*: its totally symmetric
         !! part is the Fock matrix, and nothing else about it is meaningful.
         !! The density has to be totally symmetric for that to hold.

      real(dp), allocatable :: buf(:), g(:, :), g_local(:, :), d_half(:, :)
      real(dp), allocatable :: dsh(:, :)
      real(dp), allocatable :: env_local(:)
      real(dp), allocatable :: bq(:, :)
      type(eri_shell_table_t) :: tab
      real(dp) :: jf
      type(c_ptr) :: opt
      integer :: s1, s2, s3, s4
      integer :: d1, d2, d3, d4, o1, o2, o3, o4
      integer :: shls(4)
      integer :: f1, f2, f3, f4, b1, b2, b3, b4, idx, ret, block_max, n
      integer :: ij, kl, npair, ipair
      integer, allocatable :: pair_i(:), pair_j(:), dims(:), offs(:), order(:)
      integer :: itask
      type(timer_type) :: thread_clock
      real(dp) :: t_thread, t_thread_max, t_thread_sum
      integer :: n_thread_ran   !! Threads that actually entered the region
      integer(int64) :: n_total, n_computed, n_screened, n_schwarz, n_density
      real(dp) :: schwarz
      real(dp) :: tol, deg, value, scaled
      real(dp) :: kq
      logical :: weight_density
      integer, allocatable :: shell_image(:, :)
      real(dp) :: orbit
      logical :: skeleton

      n = mol%nao
      if (size(h, 1) /= n .or. size(density, 1) /= n .or. size(fock, 1) /= n) then
         call error%set(ERROR_VALIDATION, "direct Fock: matrix dimensions do not match the basis")
         return
      end if

      tol = DEFAULT_SCREEN_TOL
      if (present(screen_tol)) tol = screen_tol

      weight_density = .true.
      if (present(density_screen)) weight_density = density_screen

      ! The shells the quartet loop runs over: the fused-sp view when the
      ! molecule carries one, its split shells otherwise. libfint's `int2e` is
      ! one of the two drivers that read a fused L shell, and is exactly what
      ! this loop calls. The Schwarz bounds arrive per split shell either way and
      ! are collapsed to match. Dimensions and offsets are copied out up front:
      ! both are read inside the parallel region.
      call eri_shell_table(mol, tab)
      call eri_schwarz_collapse(mol, bounds, bq)
      skeleton = .false.
      if (present(atom_images)) skeleton = allocated(atom_images)
      if (skeleton) then
         call shell_images(tab, atom_images, shell_image, error)
         if (error%has_error()) return
      else
         allocate (shell_image(0, 0))
      end if
      dims = tab%dims
      offs = tab%offs(1:tab%nbas)
      block_max = tab%block_max

      ! The quartet loop, flattened onto one index so it can be handed out.
      ! Enumerating shell pairs and taking `kl <= ij` covers the same quartets
      ! once each as the triangular nest, and is divisible where that is not.
      npair = tab%nbas*(tab%nbas + 1)/2
      allocate (pair_i(npair), pair_j(npair))
      ipair = 0
      do s1 = 1, tab%nbas
         do s2 = 1, s1
            ipair = ipair + 1
            pair_i(ipair) = s1
            pair_j(ipair) = s2
         end do
      end do
      call pair_work_order(pair_i, pair_j, dims, order)

      allocate (g(n, n), d_half(n, n))
      g = 0.0_dp

      ! The six-update form below is written for D = C_occ C_occ^T, the density
      ! without its factor of two. `build_density` produces D = 2 C_occ C_occ^T,
      ! so halve it here. Skipping this makes both J and K exactly twice too
      ! large -- an error that still converges, to a badly wrong energy.
      d_half = 0.5_dp*density

      ! Built from `d_half` rather than `density` because `d_half` is what the six
      ! updates below multiply. Skipped when the caller has opted out: `dsh` is
      ! then never read, and a zero-size placeholder keeps the `shared` clause
      ! legal.
      if (weight_density) then
         call block_density_max(d_half, tab%nbas, offs, dims, dsh)
      else
         allocate (dsh(0, 0))
      end if

      ! The four exchange updates below carry a quarter each, so folding the
      ! exchange fraction in here scales all four at once at no per-quartet cost.
      kq = 0.25_dp
      if (present(k_scale)) kq = 0.25_dp*k_scale
      jf = 1.0_dp
      if (present(j_scale)) jf = j_scale

      ! A copy, because the range-separation parameter lives in `env` and the
      ! molecule is read-only here.
      !
      ! **`+ 1` because the `env` pointer constants are libcint's own 0-based
      ! offsets and are not converted by the Fortran interface**, unlike the
      ! `atm`/`bas` column constants, which are. Getting this wrong is silent:
      ! slot 8 is `PTR_RINV_ZETA`, which a plain two-electron integral ignores,
      ! so the attenuated build returns full-range exchange and the SCF converges
      ! several Hartree out.
      env_local = tab%env
      if (present(omega)) env_local(LIBCINT_PTR_RANGE_OMEGA + 1) = omega

      ! Created once and reused for every quartet in this build.
      opt = c_null_ptr
      call two_electron_optimizer(mol%cartesian, opt, mol%atm, mol%natm, tab%bas, &
                                  tab%nbas, env_local)

      n_total = 0_int64
      n_computed = 0_int64
      n_screened = 0_int64
      n_schwarz = 0_int64
      n_density = 0_int64
      t_thread_max = 0.0_dp
      t_thread_sum = 0.0_dp
      n_thread_ran = 0

      ! Threaded over bra pairs. libcint carries no mutable state across calls --
      ! the 2e path has no static globals, and `opt` is written once here and
      ! only read inside -- so the integrals need nothing but a private buffer
      ! each.
      !
      ! The accumulator does need care. The updates below scatter at positions
      ! that depend on all four shells, so two threads holding
      ! different quartets can land on the same element. Each thread fills its
      ! own copy and adds it in once at the end; atomics on the innermost
      ! statement would be correct too and far slower. The cost is one n*n array
      ! per thread, growing as n^2 -- **worth watching at a few thousand
      ! functions**, where a blocked scheme like GTFock's would be the answer.
      !
      ! `schedule(dynamic)`: pair ij does ij quartets, so the last chunk is
      ! thousands of times the first.
      !$omp parallel default(none) &
      !$omp    shared(mol, tab, bq, dsh, d_half, g, dims, offs, pair_i, pair_j, order, npair, tol, opt, n, &
      !$omp           block_max, kq, jf, env_local, weight_density, skeleton, shell_image) &
      !$omp    private(itask, ij, kl, s1, s2, s3, s4, d1, d2, d3, d4, o1, o2, o3, o4, &
      !$omp            shls, f1, f2, f3, f4, b1, b2, b3, b4, idx, ret, deg, value, scaled, schwarz, &
      !$omp            buf, g_local, thread_clock, t_thread, orbit) &
      !$omp    reduction(+:n_total, n_computed, n_screened, n_schwarz, n_density) &
      !$omp    reduction(max:t_thread_max) reduction(+:t_thread_sum, n_thread_ran)
      allocate (buf(block_max**4))
      allocate (g_local(n, n))
      g_local = 0.0_dp

      call thread_clock%start()
      !$omp do schedule(dynamic)
      do itask = 1, npair
         ij = order(itask)
         s1 = pair_i(ij)
         s2 = pair_j(ij)
         d1 = dims(s1)
         o1 = offs(s1)
         d2 = dims(s2)
         o2 = offs(s2)
         ! A quartet leads its set only if its bra pair leads its own, so most
         ! rows go here without a quartet being looked at.
         if (skeleton) then
            if (.not. pair_leads(shell_image, s1, s2)) cycle
         end if

         do kl = 1, ij
            s3 = pair_i(kl)
            s4 = pair_j(kl)
            d3 = dims(s3)
            o3 = offs(s3)
            d4 = dims(s4)
            o4 = offs(s4)

            n_total = n_total + 1_int64

            ! One criterion, not two. The quantity that must be small is the
            ! *contribution*, so that is what the test compares; screening on the
            ! bare Schwarz bound as well would discard quartets whose weight
            ! exceeds one -- `deg` reaches eight. The two counters only attribute
            ! the decision.
            deg = pair_degeneracy(s1, s2, s3, s4)
            if (skeleton) then
               orbit = quartet_orbit(shell_image, s1, s2, s3, s4)
               if (orbit <= 0.0_dp) cycle
               deg = deg*orbit
            end if
            schwarz = bq(s1, s2)*bq(s3, s4)
            if (weight_density) then
               if (schwarz*density_weight(dsh, s1, s2, s3, s4, jf, kq, deg) < tol) then
                  n_screened = n_screened + 1_int64
                  if (schwarz < tol) then
                     n_schwarz = n_schwarz + 1_int64
                  else
                     n_density = n_density + 1_int64
                  end if
                  cycle
               end if
            else
               if (schwarz < tol) then
                  n_screened = n_screened + 1_int64
                  n_schwarz = n_schwarz + 1_int64
                  cycle
               end if
            end if

            shls = [s1 - 1, s2 - 1, s3 - 1, s4 - 1]
            ret = two_electron_block(mol%cartesian, buf, shls, mol%atm, mol%natm, &
                                     tab%bas, tab%nbas, env_local, opt)
            if (ret == 0) then
               n_screened = n_screened + 1_int64
               cycle
            end if
            n_computed = n_computed + 1_int64

            do f4 = 1, d4
               b4 = o4 + f4
               do f3 = 1, d3
                  b3 = o3 + f3
                  do f2 = 1, d2
                     b2 = o2 + f2
                     do f1 = 1, d1
                        b1 = o1 + f1

                        idx = f1 + (f2 - 1)*d1 + (f3 - 1)*d1*d2 + (f4 - 1)*d1*d2*d3
                        value = buf(idx)
                        scaled = value*deg

                        ! Two Coulomb and four exchange contributions. g is
                        ! not symmetric as it stands; symmetrising at the
                        ! end is what makes these six updates equivalent to
                        ! the full sum over all eight permutations.
                        g_local(b1, b2) = g_local(b1, b2) + jf*d_half(b3, b4)*scaled
                        g_local(b3, b4) = g_local(b3, b4) + jf*d_half(b1, b2)*scaled
                        g_local(b1, b3) = g_local(b1, b3) - kq*d_half(b2, b4)*scaled
                        g_local(b2, b4) = g_local(b2, b4) - kq*d_half(b1, b3)*scaled
                        g_local(b1, b4) = g_local(b1, b4) - kq*d_half(b2, b3)*scaled
                        g_local(b2, b3) = g_local(b2, b3) - kq*d_half(b1, b4)*scaled
                     end do
                  end do
               end do
            end do
         end do
      end do
      !$omp end do nowait
      ! `nowait`, so what is timed is this thread's share of the loop and not the
      ! wait for the slowest one, which is the thing being measured.
      call thread_clock%stop()
      t_thread = thread_clock%get_elapsed_time()
      t_thread_max = max(t_thread_max, t_thread)
      t_thread_sum = t_thread_sum + t_thread
      n_thread_ran = n_thread_ran + 1

      !$omp critical(mqc_direct_fock_accumulate)
      g = g + g_local
      !$omp end critical(mqc_direct_fock_accumulate)

      deallocate (buf, g_local)
      !$omp end parallel

      stats%quartets_total = n_total
      stats%quartets_computed = n_computed
      stats%quartets_screened = n_screened
      stats%screened_schwarz = n_schwarz
      stats%screened_density = n_density
      ! Counted inside the region rather than read from `omp_threads()`, which
      ! reports the maximum available for the NEXT region. `t_thread_sum` covers
      ! the threads that actually entered this one, and dynamic adjustment can
      ! make that fewer -- dividing by the larger number would understate the
      ! mean and overstate the imbalance.
      if (t_thread_sum > 0.0_dp .and. n_thread_ran > 0) then
         stats%thread_imbalance = t_thread_max/(t_thread_sum/real(n_thread_ran, dp))
      end if

      call libcint_del_optimizer(opt)

      fock = h + 0.5_dp*(g + transpose(g))

      deallocate (g, d_half, dims, offs, pair_i, pair_j, env_local)
   end subroutine build_fock_direct

   subroutine coulomb_from_blocks(mol, bra_nao, ket_first, density, j_bra, error, &
                                  screen_tol, stats)
      !! The Coulomb operator of block-diagonal densities, on a leading bra block
      !!
      !! `J_mn = sum_b sum_{ls in b} (mn|ls) D_ls`, for `m, n` in the first
      !! `bra_nao` functions of `mol` and `l, s` both in the same ket block `b`.
      !! Only the diagonal blocks of `density` are read; everything else in it,
      !! the bra block included, is taken to be zero.
      !!
      !! Equal to the bra block of `build_fock_direct` with `k_scale = 0` over
      !! the same molecule and a density zero off those blocks, and screened by
      !! the same test, but it touches only the quartets that can contribute:
      !! bra pairs on the bra block and ket pairs inside one ket block. That is
      !! `n_bra^2 sum_b n_b^2` against `n^4`.
      !!
      !! The Schwarz bounds are computed here for those pairs only, so the
      !! caller builds none.
      type(czt_molecule_t), intent(in) :: mol
      integer, intent(in) :: bra_nao
         !! The bra is functions `1..bra_nao`
      integer, intent(in) :: ket_first(:)
         !! First function of each ket block, 0-based, with a sentinel one past
         !! the last block's end: block `b` is `ket_first(b)+1 .. ket_first(b+1)`.
         !! Blocks must not overlap the bra or each other, and must start and
         !! end on shell boundaries.
      real(dp), intent(in) :: density(:, :)   !! (nao, nao), D = 2 C_occ C_occ^T
      real(dp), allocatable, intent(out) :: j_bra(:, :)  !! (bra_nao, bra_nao)
      type(error_t), intent(inout) :: error
      real(dp), intent(in), optional :: screen_tol
      type(direct_stats_t), intent(out), optional :: stats

      type(eri_shell_table_t) :: tab
      type(c_ptr) :: opt
      real(dp), allocatable :: split_bounds(:, :), bq(:, :), g(:, :), buf(:), dvec(:)
      integer, allocatable :: region(:), split_region(:)
      integer, allocatable :: bra_i(:), bra_j(:), ket_i(:), ket_j(:)
      real(dp), allocatable :: ket_q(:), ket_d(:)
      integer :: n, nblk, s, t, ish, jsh, di, dj, ret, block_max
      integer :: nbra, nket, ib, ik, s1, s2, s3, s4, d1, d2, d3, d4, o1, o2, o3, o4
      integer :: f1, f2, f3, f4, base
      integer :: shls(4)
      integer(int64) :: n_total, n_computed, n_screened
      real(dp) :: tol, deg, qbra, acc, largest

      n = mol%nao
      nblk = size(ket_first) - 1
      if (size(density, 1) /= n .or. size(density, 2) /= n) then
         call error%set(ERROR_VALIDATION, "block Coulomb: the density does not match the basis")
         return
      end if
      if (bra_nao < 0 .or. nblk < 0) then
         call error%set(ERROR_VALIDATION, "block Coulomb: no bra or no block layout")
         return
      end if
      if (nblk > 0) then
         if (ket_first(1) < bra_nao .or. ket_first(nblk + 1) > n .or. &
             any(ket_first(2:) < ket_first(:nblk))) then
            call error%set(ERROR_VALIDATION, "block Coulomb: the ket blocks overlap the "// &
                           "bra, each other, or run past the basis")
            return
         end if
      end if

      tol = DEFAULT_SCREEN_TOL
      if (present(screen_tol)) tol = screen_tol

      allocate (j_bra(bra_nao, bra_nao), source=0.0_dp)
      if (bra_nao == 0 .or. nblk == 0) return

      ! Which region each shell lies in: 0 the bra, b a ket block, -1 neither.
      ! Once over the split shells, which the bounds are computed on, and once
      ! over the table the quartet loop runs on, which may be the fused view.
      call shell_regions(mol%shell_offset, mol%nbas, bra_nao, ket_first, split_region, error)
      if (error%has_error()) return
      call eri_shell_table(mol, tab)
      call shell_regions(tab%offs, tab%nbas, bra_nao, ket_first, region, error)
      if (error%has_error()) return

      ! Schwarz bounds for pairs within one region, which are all the loop
      ! below reads; the rest stay zero. The same integrals `schwarz_bounds`
      ! evaluates for those pairs, collapsed onto the loop's table the same way.
      block_max = 1
      do ish = 1, mol%nbas
         block_max = max(block_max, mol%shell_offset(ish + 1) - mol%shell_offset(ish))
      end do
      allocate (split_bounds(mol%nbas, mol%nbas), source=0.0_dp)
      !$omp parallel default(none) shared(mol, split_region, split_bounds, block_max) &
      !$omp    private(ish, jsh, di, dj, shls, ret, largest, buf)
      allocate (buf(block_max**4))
      !$omp do schedule(dynamic)
      do ish = 1, mol%nbas
         if (split_region(ish) < 0) cycle
         di = shell_dim(mol%cartesian, ish - 1, mol%bas)
         do jsh = 1, ish
            if (split_region(jsh) /= split_region(ish)) cycle
            dj = shell_dim(mol%cartesian, jsh - 1, mol%bas)
            shls = [ish - 1, jsh - 1, ish - 1, jsh - 1]
            ret = two_electron_block(mol%cartesian, buf, shls, mol%atm, mol%natm, &
                                     mol%bas, mol%nbas, mol%env)
            largest = 0.0_dp
            if (ret /= 0) largest = maxval(abs(buf(1:(di*dj)**2)))
            split_bounds(ish, jsh) = sqrt(largest)
            split_bounds(jsh, ish) = split_bounds(ish, jsh)
         end do
      end do
      !$omp end do
      deallocate (buf)
      !$omp end parallel
      call eri_schwarz_collapse(mol, split_bounds, bq)
      deallocate (split_bounds)

      ! Bra pairs, and ket pairs inside one block with the largest element of
      ! the halved density on each. A ket pair whose density block is zero can
      ! contribute nothing and is dropped here rather than tested per quartet.
      nbra = 0
      nket = 0
      allocate (bra_i(tab%nbas*(tab%nbas + 1)/2), bra_j(tab%nbas*(tab%nbas + 1)/2))
      allocate (ket_i(size(bra_i)), ket_j(size(bra_i)), ket_q(size(bra_i)), ket_d(size(bra_i)))
      do s = 1, tab%nbas
         do t = 1, s
            if (region(s) < 0 .or. region(t) /= region(s)) cycle
            if (region(s) == 0) then
               nbra = nbra + 1
               bra_i(nbra) = s
               bra_j(nbra) = t
            else
               largest = 0.5_dp*maxval(abs(density(tab%offs(s) + 1:tab%offs(s) + tab%dims(s), &
                                                   tab%offs(t) + 1:tab%offs(t) + tab%dims(t))))
               if (largest <= 0.0_dp) cycle
               nket = nket + 1
               ket_i(nket) = s
               ket_j(nket) = t
               ket_q(nket) = bq(s, t)
               ket_d(nket) = largest
            end if
         end do
      end do

      opt = c_null_ptr
      call two_electron_optimizer(mol%cartesian, opt, mol%atm, mol%natm, tab%bas, &
                                  tab%nbas, tab%env)

      ! Threaded over bra pairs. A bra pair owns its block of the accumulator
      ! outright, so nothing is shared between threads and the sum over ket
      ! pairs runs in the same order whatever the thread count. The quartet is
      ! handed to the integral library ket-pair first, the order the full build
      ! evaluates it in, and the screening test is that build's with no
      ! exchange: the bound times the degeneracy times the largest density
      ! element the quartet multiplies.
      n_total = 0_int64
      n_computed = 0_int64
      n_screened = 0_int64
      allocate (g(bra_nao, bra_nao), source=0.0_dp)
      !$omp parallel default(none) &
      !$omp    shared(mol, tab, bq, density, g, bra_i, bra_j, ket_i, ket_j, ket_q, ket_d, &
      !$omp           nbra, nket, tol, opt) &
      !$omp    private(ib, ik, s1, s2, s3, s4, d1, d2, d3, d4, o1, o2, o3, o4, f1, f2, f3, f4, &
      !$omp            base, shls, ret, deg, qbra, acc, buf, dvec) &
      !$omp    reduction(+:n_total, n_computed, n_screened)
      allocate (buf(tab%block_max**4), dvec(tab%block_max**2))
      !$omp do schedule(dynamic)
      do ib = 1, nbra
         s3 = bra_i(ib)
         s4 = bra_j(ib)
         d3 = tab%dims(s3)
         o3 = tab%offs(s3)
         d4 = tab%dims(s4)
         o4 = tab%offs(s4)
         qbra = bq(s3, s4)
         do ik = 1, nket
            s1 = ket_i(ik)
            s2 = ket_j(ik)
            n_total = n_total + 1_int64
            deg = pair_degeneracy(s1, s2, s3, s4)
            if (qbra*ket_q(ik)*deg*ket_d(ik) < tol) then
               n_screened = n_screened + 1_int64
               cycle
            end if
            shls = [s1 - 1, s2 - 1, s3 - 1, s4 - 1]
            ret = two_electron_block(mol%cartesian, buf, shls, mol%atm, mol%natm, &
                                     tab%bas, tab%nbas, tab%env, opt)
            if (ret == 0) then
               n_screened = n_screened + 1_int64
               cycle
            end if
            n_computed = n_computed + 1_int64

            d1 = tab%dims(s1)
            o1 = tab%offs(s1)
            d2 = tab%dims(s2)
            o2 = tab%offs(s2)
            do f2 = 1, d2
               do f1 = 1, d1
                  dvec(f1 + (f2 - 1)*d1) = 0.5_dp*deg*density(o1 + f1, o2 + f2)
               end do
            end do
            do f4 = 1, d4
               do f3 = 1, d3
                  base = (f3 - 1)*d1*d2 + (f4 - 1)*d1*d2*d3
                  acc = 0.0_dp
                  do f1 = 1, d1*d2
                     acc = acc + buf(base + f1)*dvec(f1)
                  end do
                  g(o3 + f3, o4 + f4) = g(o3 + f3, o4 + f4) + acc
               end do
            end do
         end do
      end do
      !$omp end do
      deallocate (buf, dvec)
      !$omp end parallel

      call libcint_del_optimizer(opt)

      ! Each bra pair was taken once, `s3 >= s4`, with the degeneracy standing in
      ! for its transpose; symmetrising is what adds that transpose back.
      j_bra = 0.5_dp*(g + transpose(g))

      if (present(stats)) then
         stats%quartets_total = n_total
         stats%quartets_computed = n_computed
         stats%quartets_screened = n_screened
         stats%screened_schwarz = n_screened
      end if
   end subroutine coulomb_from_blocks

   subroutine shell_regions(offs, nbas, bra_nao, ket_first, region, error)
      !! Which region of a `coulomb_from_blocks` layout each shell lies in
      !!
      !! 0 for the bra, `b` for ket block `b`, -1 for neither. A shell that
      !! straddles a boundary is an error: the layout is meant to be atom by
      !! atom, and a shell never spans two atoms.
      integer, intent(in) :: offs(:)       !! (nbas+1) first function per shell, 0-based
      integer, intent(in) :: nbas
      integer, intent(in) :: bra_nao
      integer, intent(in) :: ket_first(:)
      integer, allocatable, intent(out) :: region(:)
      type(error_t), intent(inout) :: error

      integer :: s, b, lo, hi

      allocate (region(nbas), source=-1)
      do s = 1, nbas
         lo = offs(s)
         hi = offs(s + 1)
         if (hi <= bra_nao) then
            region(s) = 0
            cycle
         end if
         if (lo < bra_nao) then
            call error%set(ERROR_VALIDATION, "block Coulomb: a shell straddles the end of the bra")
            return
         end if
         do b = 1, size(ket_first) - 1
            if (lo >= ket_first(b) .and. hi <= ket_first(b + 1)) then
               region(s) = b
               exit
            end if
            if (lo < ket_first(b + 1) .and. hi > ket_first(b)) then
               call error%set(ERROR_VALIDATION, "block Coulomb: a shell straddles a ket block's edge")
               return
            end if
         end do
      end do
   end subroutine shell_regions

   subroutine build_fock_direct_many(mol, h, densities, bounds, focks, stats, error, &
                                     screen_tol, k_scale, j_scale, omega, density_screen, &
                                     antisymmetric)
      !! F = H + J - K/2 for many densities, over one pass of the integrals
      !!
      !! In a direct scheme the integral evaluation dominates and the contractions
      !! against it are nearly free, so one quartet contracted against every
      !! density in hand is the difference between one integral pass and N of
      !! them.
      !!
      !! **Screening is shared, deliberately.** The Schwarz bound depends on the
      !! basis and not on any density, so every set sees exactly the same
      !! quartets. That keeps a batch bit-for-bit equal to the same densities
      !! passed one at a time, which is what makes the single-density wrapper
      !! above safe.
      !!
      !! **The batch can be wide.** The accumulator is one `n_set * n^2` array
      !! with the set index fastest, shared by every thread and written under
      !! a lock per tile pair, and the quartet loop is tiled so the blocks a
      !! tile quartet touches stay in cache whatever the width; a pass over
      !! 222 densities costs a few times a pass over 12. Memory is the
      !! densities, the accumulator and the result, three copies of
      !! `n_set * n^2`, whatever the thread count.
      !!
      !! **Symmetric densities, or antisymmetric ones if said so.** The six
      !! updates below assume `D` is symmetric in two places: the factor of two
      !! for `s1 /= s2` stands in for the `mu <-> nu` permutation without ever
      !! adding `D(nu,mu)`, and likewise for `s3 /= s4`. Hand this an
      !! antisymmetric density unannounced and those permutations double where
      !! they should cancel, so the Coulomb term comes back at twice its value
      !! instead of at zero, and nothing here detects it. Announced through
      !! `antisymmetric`, the same accumulation is exact: the Coulomb term is
      !! left out, since it vanishes, and the pair-swapped tuples the final
      !! symmetrisation stands in for carry the opposite sign for an
      !! antisymmetric `D`, so the result is antisymmetrised instead. Every set
      !! in the batch has the one symmetry. `build_fock_direct_nosym` writes the
      !! permutations out and needs neither assumption, at several times the
      !! cost.
!$    use omp_lib, only: omp_lock_kind, omp_init_lock, omp_set_lock, omp_unset_lock, omp_destroy_lock
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: h(:, :)          !! Core Hamiltonian, added to every set
      real(dp), intent(in) :: densities(:, :, :)  !! (n_ao, n_ao, n_set), each 2 C C^T
      real(dp), intent(in) :: bounds(:, :)     !! From `schwarz_bounds`
      real(dp), allocatable, intent(out) :: focks(:, :, :)
      type(direct_stats_t), intent(out) :: stats
      type(error_t), intent(inout) :: error
      real(dp), intent(in), optional :: screen_tol
      real(dp), intent(in), optional :: k_scale
         !! Fraction of exact exchange, one by default. A pure density
         !! functional's response operator has none; a hybrid's has its
         !! mixing fraction. The Coulomb term is the same either way.
      real(dp), intent(in), optional :: j_scale
         !! Fraction of Coulomb, one by default. A long-range exchange pass
         !! passes zero: the full-range pass has already supplied it.
      real(dp), intent(in), optional :: omega
         !! Range separation, through `env(PTR_RANGE_OMEGA)`.
      logical, intent(in), optional :: antisymmetric
         !! Every density in the batch is antisymmetric. Off by default.
      logical, intent(in), optional :: density_screen
         !! Also skip a quartet when the largest density element it multiplies,
         !! over every set, makes its contribution negligible. Off by default,
         !! which keeps a batch bit-for-bit what the same densities give one at
         !! a time; on, the bound is `Q_ij Q_kl max|D|` over the six elements
         !! the updates read, rigorous for any symmetric matrix, and what it
         !! buys is locality -- a response to one atom's displacement is small
         !! far from that atom.

      real(dp), allocatable :: buf(:), g(:, :, :), d_half(:, :, :)
      real(dp), allocatable :: bq(:, :), dsh(:, :), dsh_set(:, :), dsh_all(:, :, :)
      real(dp), allocatable :: l12(:, :, :), l34(:, :, :), l13(:, :, :), l24(:, :, :), l14(:, :, :), l23(:, :, :)
      integer, allocatable :: active(:), hits(:)
      logical, allocatable :: hit_ts(:), hit_task(:)
      logical :: all_ts, all_task
      integer :: nhit, fp, fq, fr, fs, wp, wq, wr, ws, tw_max
      integer, allocatable :: fo(:), tw(:)
!$    integer(omp_lock_kind), allocatable :: locks(:, :)
      integer :: na, ia, p12, p34, p13, p24, p14, p23
      real(dp), allocatable :: dd12(:, :), dd34(:, :), dd13(:, :), dd24(:, :), dd14(:, :), dd23(:, :)
      real(dp), allocatable :: gg12(:, :), gg34(:, :), gg13(:, :), gg24(:, :), gg14(:, :), gg23(:, :)
      real(dp), allocatable :: v1234(:, :), v2413(:, :), v2314(:, :)
      integer :: n12, n34, n13, n24, n14, n23
      integer(default_int) :: bm, ldv
      integer :: w12(4), w34(4), w13(4), w24(4), w14(4), w23(4)
      real(dp) :: qq, kq, fold
      logical :: weight_density, anti
      type(eri_shell_table_t) :: tab
      type(c_ptr) :: opt
      integer :: s1, s2, s3, s4
      integer :: d1, d2, d3, d4, o1, o2, o3, o4
      integer :: shls(4)
      integer :: f1, f2, f3, f4, b1, b2, b3, b4, idx, ret, block_max, n, iset, n_set
      integer :: ij, kl
      integer, allocatable :: dims(:), offs(:)
      integer :: itask
      integer :: ntile, ntp, tp, tq, tr, ts
      integer, allocatable :: tile_first(:), tile_last(:), tp_p(:), tp_q(:), tp_r(:)
      integer(int64) :: n_total, n_computed, n_screened
      real(dp) :: tol, deg, value, scaled, jscaled, kscaled, kx, jxm
      real(dp), allocatable :: env_many(:)

      n = mol%nao
      n_set = size(densities, 3)
      if (size(h, 1) /= n .or. size(densities, 1) /= n .or. size(densities, 2) /= n) then
         call error%set(ERROR_VALIDATION, "direct Fock: matrix dimensions do not match the basis")
         return
      end if
      if (n_set < 1) then
         call error%set(ERROR_VALIDATION, "direct Fock: no densities to contract against")
         return
      end if
      allocate (focks(n, n, n_set))

      tol = DEFAULT_SCREEN_TOL
      if (present(screen_tol)) tol = screen_tol

      ! The shells the quartet loop runs over: the fused-sp view when the
      ! molecule carries one, its split shells otherwise. libfint's `int2e` is
      ! one of the two drivers that read a fused L shell, and is exactly what
      ! this loop calls. The Schwarz bounds arrive per split shell either way and
      ! are collapsed to match. Dimensions and offsets are copied out up front:
      ! both are read inside the parallel region.
      call eri_shell_table(mol, tab)
      call eri_schwarz_collapse(mol, bounds, bq)
      dims = tab%dims
      offs = tab%offs(1:tab%nbas)
      block_max = tab%block_max

      ! **The quartet loop is tiled for the cache.** With the set index fastest
      ! a block of the accumulator or the density is `n_set` doubles per
      ! matrix element, so at a few hundred sets the six blocks one shell
      ! quartet touches are hundreds of kilobytes and a task that walks every
      ! ket pair below its bra pair streams them from memory once per quartet.
      ! Measured on cholesterol at 222 sets: the loop took the same 30 s on
      ! 16 threads and on 128, with 93 per cent of the samples in the six
      ! updates, which is a pass bound by memory bandwidth and not by the
      ! integrals. Shells are grouped into tiles of consecutive shells of
      ! about `FOCK_TILE_FUNCS` functions -- roughly one heavy atom -- and a
      ! task is one bra tile pair against every ket tile pair at or below it,
      ! shell quartets innermost. The twelve blocks a tile quartet touches fit
      ! the cache and every shell quartet inside it reuses them.
      !
      ! Coverage: a quartet `(ij, kl)` with `kl <= ij` has `s3 <= s1`, so its
      ! ket tile pair has `tile(s3) <= tile(s1)`; walking every `(r, t)` with
      ! `r <= p` and `t <= r` and keeping `kl <= ij` visits each unique
      ! quartet exactly once, the same set as the triangular nest.
      call shell_tiles(dims, FOCK_TILE_FUNCS, tile_first, tile_last, ntile)
      ! First function of each tile, one before it, and its width in functions.
      allocate (fo(ntile), tw(ntile))
      do tp = 1, ntile
         fo(tp) = offs(tile_first(tp))
         tw(tp) = offs(tile_last(tp)) + dims(tile_last(tp)) - fo(tp)
      end do
      tw_max = maxval(tw)
      ! A task is a bra tile pair and one ket bra tile: the blocks it
      ! holds on the bra side and on `tr` stay put while `ts` walks.
      ntp = 0
      do tp = 1, ntile
         ntp = ntp + tp*tp
      end do
      allocate (tp_p(ntp), tp_q(ntp), tp_r(ntp))
      itask = 0
      do tp = 1, ntile
         do tq = 1, tp
            do tr = 1, tp
               itask = itask + 1
               tp_p(itask) = tp
               tp_q(itask) = tq
               tp_r(itask) = tr
            end do
         end do
      end do

      ! **Set index fastest**, in the densities and in the accumulator both.
      ! The six updates per integral element land on six matrix elements, and
      ! with the set slowest each of those is `n_set` scattered read-modify-
      ! writes a stride of `n^2` apart -- a different page per set. With the
      ! set fastest they are six contiguous vectors of length `n_set`, which is
      ! what makes a wide batch cost little more than a narrow one. Measured on
      ! the Hessian's coupled-perturbed solve, where the cost of a pass grew
      ! almost linearly with the batch in the other layout.
      allocate (d_half(n_set, n, n))

      ! The six-update form below is written for D = C_occ C_occ^T, the density
      ! without its factor of two. `build_density` produces D = 2 C_occ C_occ^T,
      ! so halve it here. Skipping this makes both J and K exactly twice too
      ! large -- an error that still converges, to a badly wrong energy.
      kx = 1.0_dp
      if (present(k_scale)) kx = k_scale
      jxm = 1.0_dp
      if (present(j_scale)) jxm = j_scale
      anti = .false.
      if (present(antisymmetric)) anti = antisymmetric
      fold = 1.0_dp
      if (anti) then
         jxm = 0.0_dp
         fold = -1.0_dp
      end if
      do iset = 1, n_set
         d_half(iset, :, :) = 0.5_dp*densities(:, :, iset)
      end do

      ! The largest halved density element per shell pair, over every set,
      ! which is what the screen below multiplies the Schwarz bound by.
      weight_density = .false.
      if (present(density_screen)) weight_density = density_screen
      if (weight_density) then
         allocate (dsh(tab%nbas, tab%nbas), dsh_all(n_set, tab%nbas, tab%nbas))
         dsh = 0.0_dp
         do iset = 1, n_set
            call block_density_max(0.5_dp*densities(:, :, iset), tab%nbas, offs, dims, dsh_set)
            dsh = max(dsh, dsh_set)
            dsh_all(iset, :, :) = dsh_set
            deallocate (dsh_set)
         end do
      else
         allocate (dsh(0, 0), dsh_all(0, 0, 0))
      end if
      kq = kx*0.25_dp

      ! Created once and reused for every quartet in this build.
      opt = c_null_ptr
      ! As `build_fock_direct`: a local environment so the attenuated pass is
      ! the same quartets with the range-separation slot set.
      env_many = tab%env
      if (present(omega)) env_many(LIBCINT_PTR_RANGE_OMEGA + 1) = omega

      call two_electron_optimizer(mol%cartesian, opt, mol%atm, mol%natm, tab%bas, &
                                  tab%nbas, env_many)

      n_total = 0_int64
      n_computed = 0_int64
      n_screened = 0_int64

      ! Threaded over tile tasks. libcint carries no mutable state across calls --
      ! the 2e path has no static globals, and `opt` is written once here and
      ! only read inside -- so the integrals need nothing but a private buffer
      ! each.
      !
      ! **The accumulator is one shared array, written under a lock per tile
      ! pair.** The updates below scatter at positions that depend on all four
      ! shells, so two threads holding different quartets can land on the same
      ! element. A copy per thread was the first answer and its memory was the
      ! thread count times `n_set * n^2`: 60 GB for 128 threads on cholesterol
      ! at 222 sets, and it would not have fit a 256 GB node at 256 threads.
      ! Instead a thread accumulates the six blocks of the tile quartet in hand
      ! in six tile-sized local blocks -- the same blocks the tiling already
      ! keeps in cache -- and adds each into the shared array once the tile
      ! quartet is done, holding that tile pair's lock while it does. The three
      ! blocks fixed across a task, `(p,q)`, `(p,r)` and `(q,r)`, wait until the
      ! task ends, since every task with the same bra tile pair wants `(p,q)`
      ! and they would otherwise queue on it. Only the sets a block touched
      ! are added and zeroed, so a nearly screened tile quartet costs nearly
      ! nothing to flush. The memory traffic is what the per-thread copies
      ! already paid, since their blocks were evicted once per tile quartet
      ! too; what is gone is the reduction over the copies.
      !
      ! `schedule(dynamic)`: task `(p, q, r)` walks `r` ket tiles and the
      ! screen leaves the distant ones nearly empty, so the tasks are uneven.
      allocate (g(n_set, n, n))
!$    allocate (locks(ntile, ntile))
!$    do tq = 1, ntile
!$       do tp = 1, ntile
!$          call omp_init_lock(locks(tp, tq))
!$       end do
!$    end do

      !$omp parallel default(none) &
      !$omp    shared(kx, jxm, fold, env_many, mol, tab, bq, dsh, weight_density, d_half, g, dims, offs, &
      !$omp           tile_first, tile_last, tp_p, tp_q, tp_r, ntp, tol, opt, n, block_max, n_set, &
      !$omp           focks, h, dsh_all, kq, locks, fo, tw, tw_max) &
      !$omp    private(itask, ij, kl, tp, tq, tr, ts, s1, s2, s3, s4, d1, d2, d3, d4, o1, o2, o3, o4, &
      !$omp            shls, f1, f2, f3, f4, b1, b2, b3, b4, idx, ret, deg, value, scaled, &
      !$omp            jscaled, kscaled, buf, iset, active, na, ia, qq, &
      !$omp            p12, p34, p13, p24, p14, p23, dd12, dd34, dd13, dd24, dd14, dd23, &
      !$omp            gg12, gg34, gg13, gg24, gg14, gg23, v1234, v2413, v2314, &
      !$omp            n12, n34, n13, n24, n14, n23, bm, ldv, &
      !$omp            w12, w34, w13, w24, w14, w23, &
      !$omp            l12, l34, l13, l24, l14, l23, hits, hit_ts, hit_task, all_ts, all_task, nhit, &
      !$omp            fp, fq, fr, fs, wp, wq, wr, ws) &
      !$omp    reduction(+:n_total, n_computed, n_screened)
      allocate (buf(block_max**4), active(n_set), hits(n_set), hit_ts(n_set), hit_task(n_set))
      active = [(iset, iset=1, n_set)]
      allocate (dd12(n_set, block_max**2), dd34(n_set, block_max**2), dd13(n_set, block_max**2), &
                dd24(n_set, block_max**2), dd14(n_set, block_max**2), dd23(n_set, block_max**2))
      allocate (gg12(n_set, block_max**2), gg34(n_set, block_max**2), gg13(n_set, block_max**2), &
                gg24(n_set, block_max**2), gg14(n_set, block_max**2), gg23(n_set, block_max**2))
      allocate (v1234(block_max**2, block_max**2), v2413(block_max**2, block_max**2), &
                v2314(block_max**2, block_max**2))
      ! The six tile-local blocks, zero on entry and left zero by every flush.
      ! The window of each tile block a computed quartet has written into,
      ! `[a_lo, a_hi, b_lo, b_hi]` in tile-local functions. A flush adds and
      ! zeroes that window alone: with 94 per cent of the quartets screened
      ! away a tile pair often computes a handful of them, and flushing the
      ! whole block for each was a fifth of a pass.
      call reset_window(w12)
      call reset_window(w34)
      call reset_window(w13)
      call reset_window(w24)
      call reset_window(w14)
      call reset_window(w23)
      allocate (l12(n_set, tw_max, tw_max), l34(n_set, tw_max, tw_max), l13(n_set, tw_max, tw_max), &
                l24(n_set, tw_max, tw_max), l14(n_set, tw_max, tw_max), l23(n_set, tw_max, tw_max))
      l12 = 0.0_dp
      l34 = 0.0_dp
      l13 = 0.0_dp
      l24 = 0.0_dp
      l14 = 0.0_dp
      l23 = 0.0_dp

      ! The shared accumulator, zeroed by every thread so its pages are spread.
      !$omp do
      do b2 = 1, n
         g(:, :, b2) = 0.0_dp
      end do
      !$omp end do

      ! Descending: the later tile pairs carry the most ket tile pairs, and
      ! `schedule(dynamic)` wants the big tasks first.
      !$omp do schedule(dynamic)
      do itask = ntp, 1, -1
         tp = tp_p(itask)
         tq = tp_q(itask)
         tr = tp_r(itask)
         fp = fo(tp)
         fq = fo(tq)
         fr = fo(tr)
         wp = tw(tp)
         wq = tw(tq)
         wr = tw(tr)
         hit_task = .false.
         all_task = .false.
         do ts = 1, tr
            fs = fo(ts)
            ws = tw(ts)
            hit_ts = .false.
            all_ts = .false.
            do s1 = tile_first(tp), tile_last(tp)
               d1 = dims(s1)
               o1 = offs(s1)
               do s2 = tile_first(tq), min(tile_last(tq), s1)
                  d2 = dims(s2)
                  o2 = offs(s2)
                  ij = s1*(s1 - 1)/2 + s2
                  do s3 = tile_first(tr), min(tile_last(tr), s1)
                     d3 = dims(s3)
                     o3 = offs(s3)
                     do s4 = tile_first(ts), min(tile_last(ts), s3)
                        kl = s3*(s3 - 1)/2 + s4
                        if (kl > ij) cycle
                        d4 = dims(s4)
                        o4 = offs(s4)

                        n_total = n_total + 1_int64

                        if (bq(s1, s2)*bq(s3, s4) < tol) then
                           n_screened = n_screened + 1_int64
                           cycle
                        end if
                        deg = pair_degeneracy(s1, s2, s3, s4)
                        if (weight_density) then
                           if (bq(s1, s2)*bq(s3, s4)*density_weight(dsh, s1, s2, s3, s4, jxm, &
                                                                    kx*0.25_dp, deg) < tol) then
                              n_screened = n_screened + 1_int64
                              cycle
                           end if
                        end if

                        shls = [s1 - 1, s2 - 1, s3 - 1, s4 - 1]
                        ! `env_many`, not `tab%env`: the omega slot lives in the copy, and
                        ! handing the optimizer the attenuated environment while the quartet
                        ! call reads the unattenuated one gives full-range integrals scaled
                        ! by `k_scale` -- a long-range pass that is not long-range at all.
                        ret = two_electron_block(mol%cartesian, buf, shls, mol%atm, mol%natm, &
                                                 tab%bas, tab%nbas, env_many, opt)
                        if (ret == 0) then
                           n_screened = n_screened + 1_int64
                           cycle
                        end if
                        n_computed = n_computed + 1_int64
                        call grow_window(w12, o1 - fp, d1, o2 - fq, d2)
                        call grow_window(w34, o3 - fr, d3, o4 - fs, d4)
                        call grow_window(w13, o1 - fp, d1, o3 - fr, d3)
                        call grow_window(w24, o2 - fq, d2, o4 - fs, d4)
                        call grow_window(w14, o1 - fp, d1, o4 - fs, d4)
                        call grow_window(w23, o2 - fq, d2, o3 - fr, d3)

                        ! Which sets this quartet can touch above the tolerance: the same
                        ! bound as the quartet screen, per set. A response density is
                        ! local to its atom, so with a wide batch most sets fail it and
                        ! the six updates run over the survivors alone.
                        if (weight_density) then
                           na = 0
                           qq = deg*bq(s1, s2)*bq(s3, s4)
                           do iset = 1, n_set
                              if (qq*max(jxm*dsh_all(iset, s1, s2), jxm*dsh_all(iset, s3, s4), &
                                         kq*dsh_all(iset, s1, s3), kq*dsh_all(iset, s1, s4), &
                                         kq*dsh_all(iset, s2, s3), kq*dsh_all(iset, s2, s4)) >= tol) then
                                 na = na + 1
                                 active(na) = iset
                              end if
                           end do
                        else
                           na = n_set
                        end if
                        if (na == 0) cycle

                        ! Three shapes of the same six updates. At least half the sets
                        ! active, which is the usual case: contiguous vectors down the
                        ! whole set index straight into the accumulator, the inactive
                        ! sets included -- their contributions are below tolerance and
                        ! cost less as part of a vector than a scalar loop over the
                        ! survivors would, a measured ten times less per quartet. A
                        ! small sparse quartet: the updates indexed over the survivors,
                        ! since a handful of elements does not repay gathering blocks.
                        ! A large sparse quartet: the density blocks compacted to the
                        ! survivors once, the updates contiguous over them, and the six
                        ! output blocks scattered back once.
                        if (2*na >= n_set) na = n_set
                        if (na == n_set) then
                           all_ts = .true.
                           all_task = .true.
                        else
                           do ia = 1, na
                              hit_ts(active(ia)) = .true.
                              hit_task(active(ia)) = .true.
                           end do
                        end if
                        ! A wide batch on a quartet worth it: the six updates as six
                        ! matrix products. Gather the six density blocks of every set,
                        ! `(n_set, d_a d_b)`; lay the integral block out in the three
                        ! index groupings the products need -- `(f1 f2, f3 f4)` is `buf`
                        ! as it is, the other two are permuted copies of a few hundred
                        ! numbers; then
                        !
                        !     gg12 += j (dd34 V1234^T)    gg34 += j (dd12 V1234)
                        !     gg13 -= k (dd24 V2413)      gg24 -= k (dd13 V2413^T)
                        !     gg14 -= k (dd23 V2314)      gg23 -= k (dd14 V2314^T)
                        !
                        ! each `(n_set x d d) (d d x d d)`, and scatter the six output
                        ! blocks to the tiles. Elementwise, a 104-set batch spent 70 per
                        ! cent of a pass in these updates; as products the BLAS runs them.
                        if (na == n_set .and. n_set >= GEMM_SETS .and. d1*d2*d3*d4 >= GEMM_ELEMENTS) then
                           n12 = d1*d2
                           n34 = d3*d4
                           n13 = d1*d3
                           n24 = d2*d4
                           n14 = d1*d4
                           n23 = d2*d3
                           do f2 = 1, d2
                              do f1 = 1, d1
                                 dd12(:, f1 + (f2 - 1)*d1) = d_half(:, o1 + f1, o2 + f2)
                              end do
                           end do
                           do f4 = 1, d4
                              do f3 = 1, d3
                                 dd34(:, f3 + (f4 - 1)*d3) = d_half(:, o3 + f3, o4 + f4)
                              end do
                           end do
                           do f3 = 1, d3
                              do f1 = 1, d1
                                 dd13(:, f1 + (f3 - 1)*d1) = d_half(:, o1 + f1, o3 + f3)
                              end do
                           end do
                           do f4 = 1, d4
                              do f2 = 1, d2
                                 dd24(:, f2 + (f4 - 1)*d2) = d_half(:, o2 + f2, o4 + f4)
                              end do
                           end do
                           do f4 = 1, d4
                              do f1 = 1, d1
                                 dd14(:, f1 + (f4 - 1)*d1) = d_half(:, o1 + f1, o4 + f4)
                              end do
                           end do
                           do f3 = 1, d3
                              do f2 = 1, d2
                                 dd23(:, f2 + (f3 - 1)*d2) = d_half(:, o2 + f2, o3 + f3)
                              end do
                           end do
                           do f4 = 1, d4
                              do f3 = 1, d3
                                 p34 = f3 + (f4 - 1)*d3
                                 do f2 = 1, d2
                                    p24 = f2 + (f4 - 1)*d2
                                    p23 = f2 + (f3 - 1)*d2
                                    do f1 = 1, d1
                                       idx = f1 + (f2 - 1)*d1 + (f3 - 1)*d1*d2 + (f4 - 1)*d1*d2*d3
                                       value = buf(idx)
                                       v1234(f1 + (f2 - 1)*d1, p34) = value
                                       v2413(p24, f1 + (f3 - 1)*d1) = value
                                       v2314(p23, f1 + (f4 - 1)*d1) = value
                                    end do
                                 end do
                              end do
                           end do
                           ! Through the leading dimensions rather than sections: the
                           ! integral blocks sit in arrays wider than the block, and a
                           ! section of one is copied on every call. Each output block is
                           ! written by exactly one product, so `beta` is zero and nothing
                           ! is zeroed beforehand.
                           bm = int(n_set, default_int)
                           ldv = int(block_max**2, default_int)
                           if (jxm /= 0.0_dp) then
                              call pic_dgemm_x("N", "T", bm, int(n12, default_int), int(n34, default_int), &
                                               jxm*deg, dd34, bm, v1234, ldv, 0.0_dp, gg12, bm)
                              call pic_dgemm_x("N", "N", bm, int(n34, default_int), int(n12, default_int), &
                                               jxm*deg, dd12, bm, v1234, ldv, 0.0_dp, gg34, bm)
                           else
                              gg12(:, 1:n12) = 0.0_dp
                              gg34(:, 1:n34) = 0.0_dp
                           end if
                           call pic_dgemm_x("N", "N", bm, int(n13, default_int), int(n24, default_int), &
                                            -kq*deg, dd24, bm, v2413, ldv, 0.0_dp, gg13, bm)
                           call pic_dgemm_x("N", "T", bm, int(n24, default_int), int(n13, default_int), &
                                            -kq*deg, dd13, bm, v2413, ldv, 0.0_dp, gg24, bm)
                           call pic_dgemm_x("N", "N", bm, int(n14, default_int), int(n23, default_int), &
                                            -kq*deg, dd23, bm, v2314, ldv, 0.0_dp, gg14, bm)
                           call pic_dgemm_x("N", "T", bm, int(n23, default_int), int(n14, default_int), &
                                            -kq*deg, dd14, bm, v2314, ldv, 0.0_dp, gg23, bm)
                           do f2 = 1, d2
                              do f1 = 1, d1
                                 l12(:, o1 + f1 - fp, o2 + f2 - fq) = l12(:, o1 + f1 - fp, o2 + f2 - fq) &
                                                                      + gg12(:, f1 + (f2 - 1)*d1)
                              end do
                           end do
                           do f4 = 1, d4
                              do f3 = 1, d3
                                 l34(:, o3 + f3 - fr, o4 + f4 - fs) = l34(:, o3 + f3 - fr, o4 + f4 - fs) &
                                                                      + gg34(:, f3 + (f4 - 1)*d3)
                              end do
                           end do
                           do f3 = 1, d3
                              do f1 = 1, d1
                                 l13(:, o1 + f1 - fp, o3 + f3 - fr) = l13(:, o1 + f1 - fp, o3 + f3 - fr) &
                                                                      + gg13(:, f1 + (f3 - 1)*d1)
                              end do
                           end do
                           do f4 = 1, d4
                              do f2 = 1, d2
                                 l24(:, o2 + f2 - fq, o4 + f4 - fs) = l24(:, o2 + f2 - fq, o4 + f4 - fs) &
                                                                      + gg24(:, f2 + (f4 - 1)*d2)
                              end do
                           end do
                           do f4 = 1, d4
                              do f1 = 1, d1
                                 l14(:, o1 + f1 - fp, o4 + f4 - fs) = l14(:, o1 + f1 - fp, o4 + f4 - fs) &
                                                                      + gg14(:, f1 + (f4 - 1)*d1)
                              end do
                           end do
                           do f3 = 1, d3
                              do f2 = 1, d2
                                 l23(:, o2 + f2 - fq, o3 + f3 - fr) = l23(:, o2 + f2 - fq, o3 + f3 - fr) &
                                                                      + gg23(:, f2 + (f3 - 1)*d2)
                              end do
                           end do
                           cycle
                        end if
                        if (na == n_set .or. d1*d2*d3*d4 < 32) then
                           do f4 = 1, d4
                              b4 = o4 + f4
                              do f3 = 1, d3
                                 b3 = o3 + f3
                                 do f2 = 1, d2
                                    b2 = o2 + f2
                                    do f1 = 1, d1
                                       b1 = o1 + f1

                                       idx = f1 + (f2 - 1)*d1 + (f3 - 1)*d1*d2 + (f4 - 1)*d1*d2*d3
                                       value = buf(idx)
                                       scaled = value*deg
                                       jscaled = jxm*scaled
                                       kscaled = kx*0.25_dp*scaled

                                       ! Two Coulomb and four exchange contributions. g is
                                       ! not symmetric as it stands; symmetrising at the end
                                       ! is what makes these six updates equivalent to the
                                       ! full sum over all eight permutations.
                                       if (na == n_set) then
                                          l12(:, b1 - fp, b2 - fq) = l12(:, b1 - fp, b2 - fq) + jscaled*d_half(:, b3, b4)
                                          l34(:, b3 - fr, b4 - fs) = l34(:, b3 - fr, b4 - fs) + jscaled*d_half(:, b1, b2)
                                          l13(:, b1 - fp, b3 - fr) = l13(:, b1 - fp, b3 - fr) - kscaled*d_half(:, b2, b4)
                                          l24(:, b2 - fq, b4 - fs) = l24(:, b2 - fq, b4 - fs) - kscaled*d_half(:, b1, b3)
                                          l14(:, b1 - fp, b4 - fs) = l14(:, b1 - fp, b4 - fs) - kscaled*d_half(:, b2, b3)
                                          l23(:, b2 - fq, b3 - fr) = l23(:, b2 - fq, b3 - fr) - kscaled*d_half(:, b1, b4)
                                       else
                                          do ia = 1, na
                                             iset = active(ia)
                                  l12(iset, b1 - fp, b2 - fq) = l12(iset, b1 - fp, b2 - fq) + jscaled*d_half(iset, b3, b4)
                                  l34(iset, b3 - fr, b4 - fs) = l34(iset, b3 - fr, b4 - fs) + jscaled*d_half(iset, b1, b2)
                                  l13(iset, b1 - fp, b3 - fr) = l13(iset, b1 - fp, b3 - fr) - kscaled*d_half(iset, b2, b4)
                                  l24(iset, b2 - fq, b4 - fs) = l24(iset, b2 - fq, b4 - fs) - kscaled*d_half(iset, b1, b3)
                                  l14(iset, b1 - fp, b4 - fs) = l14(iset, b1 - fp, b4 - fs) - kscaled*d_half(iset, b2, b3)
                                  l23(iset, b2 - fq, b3 - fr) = l23(iset, b2 - fq, b3 - fr) - kscaled*d_half(iset, b1, b4)
                                          end do
                                       end if
                                    end do
                                 end do
                              end do
                           end do
                           cycle
                        end if

                        ! The six density blocks this quartet reads, compacted to the
                        ! active sets as `(na, d_a*d_b)` with the first function fastest.
                        ! The six output blocks accumulate in the same shape and go back
                        ! to the accumulator once per quartet, so the updates per element
                        ! are contiguous whatever the sets, and land in a few kilobytes.
                        do f2 = 1, d2
                           do f1 = 1, d1
                              p12 = f1 + (f2 - 1)*d1
                              do ia = 1, na
                                 dd12(ia, p12) = d_half(active(ia), o1 + f1, o2 + f2)
                              end do
                           end do
                        end do
                        do f4 = 1, d4
                           do f3 = 1, d3
                              p34 = f3 + (f4 - 1)*d3
                              do ia = 1, na
                                 dd34(ia, p34) = d_half(active(ia), o3 + f3, o4 + f4)
                              end do
                           end do
                        end do
                        do f3 = 1, d3
                           do f1 = 1, d1
                              p13 = f1 + (f3 - 1)*d1
                              do ia = 1, na
                                 dd13(ia, p13) = d_half(active(ia), o1 + f1, o3 + f3)
                              end do
                           end do
                        end do
                        do f4 = 1, d4
                           do f2 = 1, d2
                              p24 = f2 + (f4 - 1)*d2
                              do ia = 1, na
                                 dd24(ia, p24) = d_half(active(ia), o2 + f2, o4 + f4)
                              end do
                           end do
                        end do
                        do f4 = 1, d4
                           do f1 = 1, d1
                              p14 = f1 + (f4 - 1)*d1
                              do ia = 1, na
                                 dd14(ia, p14) = d_half(active(ia), o1 + f1, o4 + f4)
                              end do
                           end do
                        end do
                        do f3 = 1, d3
                           do f2 = 1, d2
                              p23 = f2 + (f3 - 1)*d2
                              do ia = 1, na
                                 dd23(ia, p23) = d_half(active(ia), o2 + f2, o3 + f3)
                              end do
                           end do
                        end do
                        gg12(1:na, 1:d1*d2) = 0.0_dp
                        gg34(1:na, 1:d3*d4) = 0.0_dp
                        gg13(1:na, 1:d1*d3) = 0.0_dp
                        gg24(1:na, 1:d2*d4) = 0.0_dp
                        gg14(1:na, 1:d1*d4) = 0.0_dp
                        gg23(1:na, 1:d2*d3) = 0.0_dp

                        do f4 = 1, d4
                           do f3 = 1, d3
                              p34 = f3 + (f4 - 1)*d3
                              do f2 = 1, d2
                                 p24 = f2 + (f4 - 1)*d2
                                 p23 = f2 + (f3 - 1)*d2
                                 do f1 = 1, d1
                                    p12 = f1 + (f2 - 1)*d1
                                    p13 = f1 + (f3 - 1)*d1
                                    p14 = f1 + (f4 - 1)*d1

                                    idx = f1 + (f2 - 1)*d1 + (f3 - 1)*d1*d2 + (f4 - 1)*d1*d2*d3
                                    value = buf(idx)
                                    scaled = value*deg
                                    jscaled = jxm*scaled
                                    kscaled = kx*0.25_dp*scaled

                                    ! Two Coulomb and four exchange contributions, every
                                    ! active set at once down the fast index. g is not
                                    ! symmetric as it stands; symmetrising at the end is
                                    ! what makes these six updates equivalent to the full
                                    ! sum over all eight permutations.
                                    !
                                    ! These six lines are the entire point of the routine:
                                    ! the integral above was computed once and every set
                                    ! reuses it.
                                    gg12(1:na, p12) = gg12(1:na, p12) + jscaled*dd34(1:na, p34)
                                    gg34(1:na, p34) = gg34(1:na, p34) + jscaled*dd12(1:na, p12)
                                    gg13(1:na, p13) = gg13(1:na, p13) - kscaled*dd24(1:na, p24)
                                    gg24(1:na, p24) = gg24(1:na, p24) - kscaled*dd13(1:na, p13)
                                    gg14(1:na, p14) = gg14(1:na, p14) - kscaled*dd23(1:na, p23)
                                    gg23(1:na, p23) = gg23(1:na, p23) - kscaled*dd14(1:na, p14)
                                 end do
                              end do
                           end do
                        end do

                        ! Added, not assigned: two of the six blocks coincide whenever the
                        ! quartet has a repeated shell pair.
                        do f2 = 1, d2
                           do f1 = 1, d1
                              p12 = f1 + (f2 - 1)*d1
                              do ia = 1, na
                 l12(active(ia), o1 + f1 - fp, o2 + f2 - fq) = l12(active(ia), o1 + f1 - fp, o2 + f2 - fq) + gg12(ia, p12)
                              end do
                           end do
                        end do
                        do f4 = 1, d4
                           do f3 = 1, d3
                              p34 = f3 + (f4 - 1)*d3
                              do ia = 1, na
                 l34(active(ia), o3 + f3 - fr, o4 + f4 - fs) = l34(active(ia), o3 + f3 - fr, o4 + f4 - fs) + gg34(ia, p34)
                              end do
                           end do
                        end do
                        do f3 = 1, d3
                           do f1 = 1, d1
                              p13 = f1 + (f3 - 1)*d1
                              do ia = 1, na
                 l13(active(ia), o1 + f1 - fp, o3 + f3 - fr) = l13(active(ia), o1 + f1 - fp, o3 + f3 - fr) + gg13(ia, p13)
                              end do
                           end do
                        end do
                        do f4 = 1, d4
                           do f2 = 1, d2
                              p24 = f2 + (f4 - 1)*d2
                              do ia = 1, na
                 l24(active(ia), o2 + f2 - fq, o4 + f4 - fs) = l24(active(ia), o2 + f2 - fq, o4 + f4 - fs) + gg24(ia, p24)
                              end do
                           end do
                        end do
                        do f4 = 1, d4
                           do f1 = 1, d1
                              p14 = f1 + (f4 - 1)*d1
                              do ia = 1, na
                 l14(active(ia), o1 + f1 - fp, o4 + f4 - fs) = l14(active(ia), o1 + f1 - fp, o4 + f4 - fs) + gg14(ia, p14)
                              end do
                           end do
                        end do
                        do f3 = 1, d3
                           do f2 = 1, d2
                              p23 = f2 + (f3 - 1)*d2
                              do ia = 1, na
                 l23(active(ia), o2 + f2 - fq, o3 + f3 - fr) = l23(active(ia), o2 + f2 - fq, o3 + f3 - fr) + gg23(ia, p23)
                              end do
                           end do
                        end do
                     end do
                  end do
               end do
            end do

            ! The three blocks that change with the ket tile go in now.
            !
            ! **Why one lock per tile PAIR is enough, and why the pair is not
            ! sorted.** `add_tile_block` puts `blk` at `g(:, fa+1:, fb+1:)`, so
            ! the block a call writes is exactly the ordered pair it is given,
            ! and every call below takes the lock of that same ordered pair.
            ! The task enumeration constrains `tq <= tp` and `tr <= tp` but
            ! leaves `tq` and `tr` unordered against each other, so both
            ! `(tq, tr)` and `(tr, tq)` occur across tasks -- they address
            ! different halves of a full `n x n` accumulator and so are
            ! different memory under different locks. Canonicalising the index
            ! would be wrong here, not merely unnecessary: it would put two
            ! distinct blocks behind one lock.
            !
            ! Each lock is also taken and released before the next, so there is
            ! no hold-and-wait and no order to get wrong.
            call touched_sets(all_ts, hit_ts, hits, nhit)
            if (nhit > 0) then
!$             call omp_set_lock(locks(tr, ts))
               call add_tile_block(g, l34, w34, fr, fs, nhit, hits)
!$             call omp_unset_lock(locks(tr, ts))
!$             call omp_set_lock(locks(tq, ts))
               call add_tile_block(g, l24, w24, fq, fs, nhit, hits)
!$             call omp_unset_lock(locks(tq, ts))
!$             call omp_set_lock(locks(tp, ts))
               call add_tile_block(g, l14, w14, fp, fs, nhit, hits)
!$             call omp_unset_lock(locks(tp, ts))
            end if
         end do

         ! The three the task held throughout.
         call touched_sets(all_task, hit_task, hits, nhit)
         if (nhit > 0) then
!$          call omp_set_lock(locks(tp, tq))
            call add_tile_block(g, l12, w12, fp, fq, nhit, hits)
!$          call omp_unset_lock(locks(tp, tq))
!$          call omp_set_lock(locks(tp, tr))
            call add_tile_block(g, l13, w13, fp, fr, nhit, hits)
!$          call omp_unset_lock(locks(tp, tr))
!$          call omp_set_lock(locks(tq, tr))
            call add_tile_block(g, l23, w23, fq, fr, nhit, hits)
!$          call omp_unset_lock(locks(tq, tr))
         end if
      end do
      !$omp end do

      ! Back to one matrix per set, symmetrised on the way. The barrier the
      ! loop above ends with is what makes every block of `g` complete here.
      !$omp do
      do b2 = 1, n
         do iset = 1, n_set
            do b1 = 1, n
               focks(b1, b2, iset) = h(b1, b2) + 0.5_dp*(g(iset, b1, b2) + fold*g(iset, b2, b1))
            end do
         end do
      end do
      !$omp end do

      deallocate (buf, active, hits, hit_ts, hit_task, dd12, dd34, dd13, dd24, dd14, dd23, &
                  gg12, gg34, gg13, gg24, gg14, gg23, l12, l34, l13, l24, l14, l23, &
                  v1234, v2413, v2314)
      !$omp end parallel

      stats%quartets_total = n_total
      stats%quartets_computed = n_computed
      stats%quartets_screened = n_screened

      call libcint_del_optimizer(opt)

!$    do tq = 1, ntile
!$       do tp = 1, ntile
!$          call omp_destroy_lock(locks(tp, tq))
!$       end do
!$    end do
!$    deallocate (locks)
      deallocate (g, d_half, dims, offs, tile_first, tile_last, tp_p, tp_q, tp_r, dsh, dsh_all, fo, tw)
   end subroutine build_fock_direct_many

   pure subroutine touched_sets(all, hit, hits, nhit)
      !! The list of sets a tile block was written in
      !!
      !! `all` short-circuits the mask: every set, and `hits` is not read by
      !! the flush in that case.
      logical, intent(in) :: all
      logical, intent(in) :: hit(:)
      integer, intent(inout) :: hits(:)
      integer, intent(out) :: nhit

      integer :: iset

      if (all) then
         nhit = size(hit)
         return
      end if
      nhit = 0
      do iset = 1, size(hit)
         if (hit(iset)) then
            nhit = nhit + 1
            hits(nhit) = iset
         end if
      end do
   end subroutine touched_sets

   subroutine add_tile_block(g, blk, w, fa, fb, nhit, hits)
      !! Add the touched window of a tile block into the accumulator and zero it
      !!
      !! `w` is `[a_lo, a_hi, b_lo, b_hi]` in tile-local functions, from
      !! `grow_window`; untouched a block is left alone. Every set, or the
      !! `nhit` sets listed in `hits`. Reset on the way out, so the caller's
      !! next quartet starts a fresh window.
      real(dp), intent(inout) :: g(:, :, :)
      real(dp), intent(inout) :: blk(:, :, :)
      integer, intent(inout) :: w(4)
      integer, intent(in) :: fa, fb, nhit
      integer, intent(in) :: hits(:)

      integer :: a, b, ih, iset

      if (w(2) < w(1)) return
      if (nhit == size(g, 1)) then
         do b = w(3), w(4)
            do a = w(1), w(2)
               g(:, fa + a, fb + b) = g(:, fa + a, fb + b) + blk(:, a, b)
               blk(:, a, b) = 0.0_dp
            end do
         end do
      else
         do b = w(3), w(4)
            do a = w(1), w(2)
               do ih = 1, nhit
                  iset = hits(ih)
                  g(iset, fa + a, fb + b) = g(iset, fa + a, fb + b) + blk(iset, a, b)
                  blk(iset, a, b) = 0.0_dp
               end do
            end do
         end do
      end if
      call reset_window(w)
   end subroutine add_tile_block

   pure subroutine reset_window(w)
      !! An empty window: high below low, so `add_tile_block` does nothing
      integer, intent(out) :: w(4)
      w = [huge(1), 0, huge(1), 0]
   end subroutine reset_window

   pure subroutine grow_window(w, a0, da, b0, db)
      !! Widen a window to cover the block `a0+1 : a0+da` by `b0+1 : b0+db`
      integer, intent(inout) :: w(4)
      integer, intent(in) :: a0, da, b0, db
      w(1) = min(w(1), a0 + 1)
      w(2) = max(w(2), a0 + da)
      w(3) = min(w(3), b0 + 1)
      w(4) = max(w(4), b0 + db)
   end subroutine grow_window

   subroutine build_fock_direct_nosym(mol, h, densities, bounds, focks, stats, error, &
                                      screen_tol, k_scale, j_scale, omega)
      !! j J - k K/2 for densities of **any** symmetry, over one pass of the integrals
      !!
      !! `build_fock_direct_many` is faster and cannot be used here: it folds
      !! three of the eightfold permutations into a `deg` factor, which is only
      !! the same thing when `D` is symmetric. The error is in the accumulation,
      !! so no change to the final symmetrisation repairs it.
      !!
      !! This routine writes the permutations out instead. For each computed
      !! integral it generates the distinct index tuples the block enumeration
      !! does not already cover -- exactly the ones `deg` was standing in for --
      !! and applies to each
      !!
      !!     g(p,q) += j V D(r,s)          the Coulomb contribution
      !!     g(p,r) -= k V D(q,s) / 2      the exchange contribution
      !!
      !! with the real density elements rather than a multiplicity. **There is no
      !! final symmetrisation**, and there must not be: for an antisymmetric density
      !! `J` vanishes and `G = -K/2` is itself antisymmetric, so
      !! `0.5*(g + transpose(g))` would annihilate the entire result.
      !!
      !! `k_scale`, `j_scale` and `omega` mean what they mean in
      !! `build_fock_direct_many`, so a hybrid's response and the attenuated
      !! second pass of a range-separated one are available on this build too.
      !! With `j_scale` zero the Coulomb update is not merely scaled away, it is
      !! not made at all, which is most of what the long-range pass would have
      !! cost. No production caller passes any of the three, and none is
      !! expected to: the `A - B` half of the response goes through
      !! `build_fock_direct_many` under `antisymmetric`, which is exact for it
      !! and cheaper. They are here so the three scalings mean the same thing on
      !! every direct build, and the tests are what exercises them.
      !!
      !! For a symmetric density this reduces term by term to what
      !! `build_fock_direct_many` computes, which is asserted in the tests rather
      !! than asserted here.
      !!
      !! The frequency-dependent coupled-perturbed equations need `A - B` as well
      !! as `A + B`, and both are this same contraction: symmetrise the response
      !! density for `A + B`, antisymmetrise it for `A - B`. The Coulomb term
      !! dropping out of the second happens by itself, because the two-electron
      !! integral is symmetric in its ket pair while the density is not.
      !!
      !! **Cost.** Up to eight tuples times two updates against six updates, so
      !! roughly 2.7x the contraction work per integral. Prefer two passes --
      !! symmetric densities through `build_fock_direct_many`, antisymmetric ones
      !! through here -- over routing everything through this one.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: h(:, :)             !! Added to every set
      real(dp), intent(in) :: densities(:, :, :)  !! (n_ao, n_ao, n_set), any symmetry
      real(dp), intent(in) :: bounds(:, :)        !! From `schwarz_bounds`
      real(dp), allocatable, intent(out) :: focks(:, :, :)
      type(direct_stats_t), intent(out) :: stats
      type(error_t), intent(inout) :: error
      real(dp), intent(in), optional :: screen_tol
      real(dp), intent(in), optional :: k_scale
         !! Fraction of exact exchange, one by default.
      real(dp), intent(in), optional :: j_scale
         !! Fraction of Coulomb, one by default. A long-range exchange pass
         !! passes zero: the full-range pass has already supplied it.
      real(dp), intent(in), optional :: omega
         !! Range separation, through `env(PTR_RANGE_OMEGA)`.

      real(dp), allocatable :: buf(:), g(:, :, :), g_local(:, :, :), dens_t(:, :, :)
      real(dp), allocatable :: bq(:, :), env_nosym(:)
      type(eri_shell_table_t) :: tab
      type(c_ptr) :: opt
      integer :: s1, s2, s3, s4
      integer :: d1, d2, d3, d4, o1, o2, o3, o4
      integer :: shls(4)
      integer :: f1, f2, f3, f4, b1, b2, b3, b4, idx, ret, block_max, n, iset, n_set
      integer :: ij, kl, npair, ipair, i1, i2, i3, pp, qq, rr, ss
      integer, parameter :: N_PERM = 8   ! quartet index permutations a shell quartet stands for
      integer :: nperm, iperm
      integer :: slot(4, N_PERM), bb(4)
      integer, allocatable :: pair_i(:), pair_j(:), dims(:), offs(:), order(:)
      integer :: itask
      integer(int64) :: n_total, n_computed, n_screened
      real(dp) :: tol, value, kx, jxm, jv, kv
      logical :: swap_bra, swap_ket, swap_pairs, with_coulomb

      n = mol%nao
      n_set = size(densities, 3)
      if (size(h, 1) /= n .or. size(densities, 1) /= n .or. size(densities, 2) /= n) then
         call error%set(ERROR_VALIDATION, "direct Fock: matrix dimensions do not match the basis")
         return
      end if
      if (n_set < 1) then
         call error%set(ERROR_VALIDATION, "direct Fock: no densities to contract against")
         return
      end if
      allocate (focks(n, n, n_set))

      tol = DEFAULT_SCREEN_TOL
      if (present(screen_tol)) tol = screen_tol
      kx = 1.0_dp
      if (present(k_scale)) kx = k_scale
      jxm = 1.0_dp
      if (present(j_scale)) jxm = j_scale
      with_coulomb = jxm /= 0.0_dp

      ! The shells the quartet loop runs over: the fused-sp view when the
      ! molecule carries one, its split shells otherwise. libfint's `int2e` is
      ! one of the two drivers that read a fused L shell, and is exactly what
      ! this loop calls. The Schwarz bounds arrive per split shell either way and
      ! are collapsed to match. Dimensions and offsets are copied out up front:
      ! both are read inside the parallel region.
      call eri_shell_table(mol, tab)
      call eri_schwarz_collapse(mol, bounds, bq)
      dims = tab%dims
      offs = tab%offs(1:tab%nbas)
      block_max = tab%block_max

      npair = tab%nbas*(tab%nbas + 1)/2
      allocate (pair_i(npair), pair_j(npair))
      ipair = 0
      do s1 = 1, tab%nbas
         do s2 = 1, s1
            ipair = ipair + 1
            pair_i(ipair) = s1
            pair_j(ipair) = s2
         end do
      end do
      call pair_work_order(pair_i, pair_j, dims, order)

      ! Set-major throughout the contraction: the accumulator and the density
      ! both hold the sets innermost, so that the updates one integral makes to
      ! every set are one contiguous vector rather than `n_set` locations
      ! `n^2` apart. With twelve sets and 841 functions the old layout was a
      ! cache miss per update, and this contraction took six times the
      ! integrals it consumed -- 84 per cent of a response pass.
      allocate (g(n_set, n, n))
      g = 0.0_dp
      allocate (dens_t(n_set, n, n))
      do iset = 1, n_set
         dens_t(iset, :, :) = densities(:, :, iset)
      end do

      opt = c_null_ptr
      ! As `build_fock_direct_many`: a local environment so the attenuated pass
      ! is the same quartets with the range-separation slot set. Handing the
      ! shared one to either the optimizer or the block driver is silent --
      ! full-range integrals come back scaled by the long-range coefficient.
      env_nosym = tab%env
      if (present(omega)) env_nosym(LIBCINT_PTR_RANGE_OMEGA + 1) = omega
      call two_electron_optimizer(mol%cartesian, opt, mol%atm, mol%natm, tab%bas, &
                                  tab%nbas, env_nosym)

      n_total = 0_int64
      n_computed = 0_int64
      n_screened = 0_int64

      !$omp parallel default(none) &
      !$omp    shared(mol, tab, bq, dens_t, g, dims, offs, pair_i, pair_j, order, npair, tol, &
      !$omp           opt, n, block_max, n_set, kx, jxm, with_coulomb, env_nosym) &
      !$omp    private(itask, ij, kl, s1, s2, s3, s4, d1, d2, d3, d4, o1, o2, o3, o4, &
      !$omp            shls, f1, f2, f3, f4, b1, b2, b3, b4, idx, ret, value, jv, kv, &
      !$omp            buf, g_local, iset, i1, i2, i3, pp, qq, rr, ss, &
      !$omp            nperm, iperm, slot, bb, swap_bra, swap_ket, swap_pairs) &
      !$omp    reduction(+:n_total, n_computed, n_screened)
      allocate (buf(block_max**4))
      allocate (g_local(n_set, n, n))
      g_local = 0.0_dp

      !$omp do schedule(dynamic)
      do itask = 1, npair
         ij = order(itask)
         s1 = pair_i(ij)
         s2 = pair_j(ij)
         d1 = dims(s1)
         o1 = offs(s1)
         d2 = dims(s2)
         o2 = offs(s2)

         do kl = 1, ij
            s3 = pair_i(kl)
            s4 = pair_j(kl)
            d3 = dims(s3)
            o3 = offs(s3)
            d4 = dims(s4)
            o4 = offs(s4)

            n_total = n_total + 1_int64

            if (bq(s1, s2)*bq(s3, s4) < tol) then
               n_screened = n_screened + 1_int64
               cycle
            end if

            shls = [s1 - 1, s2 - 1, s3 - 1, s4 - 1]
            ret = two_electron_block(mol%cartesian, buf, shls, mol%atm, mol%natm, &
                                     tab%bas, tab%nbas, env_nosym, opt)
            if (ret == 0) then
               n_screened = n_screened + 1_int64
               cycle
            end if
            n_computed = n_computed + 1_int64

            ! The distinct index tuples this quartet stands for -- the ones the
            ! block enumeration does not already cover -- listed once per
            ! quartet rather than rebuilt per element: `slot(k, iperm)` says
            ! which of the four block indices lands in position `k` of `(pq|rs)`.
            swap_bra = s1 /= s2
            swap_ket = s3 /= s4
            swap_pairs = .not. (s1 == s3 .and. s2 == s4)
            nperm = 0
            do i1 = 1, 2
               if (i1 == 2 .and. .not. swap_bra) cycle
               do i2 = 1, 2
                  if (i2 == 2 .and. .not. swap_ket) cycle
                  do i3 = 1, 2
                     if (i3 == 2 .and. .not. swap_pairs) cycle
                     nperm = nperm + 1
                     slot(:, nperm) = [1, 2, 3, 4]
                     if (i1 == 2) slot(1:2, nperm) = [2, 1]
                     if (i2 == 2) slot(3:4, nperm) = [4, 3]
                     if (i3 == 2) slot(:, nperm) = [slot(3, nperm), slot(4, nperm), &
                                                    slot(1, nperm), slot(2, nperm)]
                  end do
               end do
            end do

            do f4 = 1, d4
               b4 = o4 + f4
               do f3 = 1, d3
                  b3 = o3 + f3
                  do f2 = 1, d2
                     b2 = o2 + f2
                     do f1 = 1, d1
                        b1 = o1 + f1
                        idx = f1 + (f2 - 1)*d1 + (f3 - 1)*d1*d2 + (f4 - 1)*d1*d2*d3
                        value = buf(idx)
                        jv = jxm*value
                        kv = 0.5_dp*kx*value
                        bb = [b1, b2, b3, b4]
                        do iperm = 1, nperm
                           pp = bb(slot(1, iperm))
                           qq = bb(slot(2, iperm))
                           rr = bb(slot(3, iperm))
                           ss = bb(slot(4, iperm))
                           if (with_coulomb) then
                              g_local(:, pp, qq) = g_local(:, pp, qq) + dens_t(:, rr, ss)*jv
                           end if
                           g_local(:, pp, rr) = g_local(:, pp, rr) - dens_t(:, qq, ss)*kv
                        end do
                     end do
                  end do
               end do
            end do
         end do
      end do
      !$omp end do

      !$omp critical(mqc_direct_nosym_accumulate)
      g = g + g_local
      !$omp end critical(mqc_direct_nosym_accumulate)

      deallocate (buf, g_local)
      !$omp end parallel

      stats%quartets_total = n_total
      stats%quartets_computed = n_computed
      stats%quartets_screened = n_screened

      call libcint_del_optimizer(opt)

      ! No symmetrisation. See the note at the top: for an antisymmetric density
      ! the result is antisymmetric, and symmetrising would return zero.
      do iset = 1, n_set
         focks(:, :, iset) = h + g(iset, :, :)
      end do

      deallocate (g, dens_t, dims, offs, pair_i, pair_j, env_nosym)
   end subroutine build_fock_direct_nosym

   subroutine build_fock_direct_uhf(mol, h, d_alpha, d_beta, bounds, fock_a, fock_b, stats, error, &
                                    screen_tol, k_scale, j_scale, omega, atom_images)
      !! F_sigma = H + J(D_alpha + D_beta) - K(D_sigma), without the tensor
      !!
      !! The same quartet loop as the closed-shell build, differing only in what
      !! the updates read: Coulomb draws on half the total density and exchange
      !! on the same-spin density, which in the closed-shell case are the same
      !! matrix, D/2.
      !!
      !! **The two loops have to stay in step** -- this one is a copy rather than
      !! a flag on `build_fock_direct`, so the hot closed-shell path carries one
      !! accumulator. The elementwise check against the in-core UHF build is what
      !! enforces the agreement.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: h(:, :)          !! Core Hamiltonian
      real(dp), intent(in) :: d_alpha(:, :)    !! D_alpha = C_alpha C_alpha^T
      real(dp), intent(in) :: d_beta(:, :)     !! D_beta  = C_beta  C_beta^T
      real(dp), intent(in) :: bounds(:, :)     !! From `schwarz_bounds`
      real(dp), intent(out) :: fock_a(:, :), fock_b(:, :)
      type(direct_stats_t), intent(out) :: stats
      type(error_t), intent(inout) :: error
      real(dp), intent(in), optional :: screen_tol
      real(dp), intent(in), optional :: k_scale
         !! Fraction of exact exchange to keep, as in the closed-shell build. One
         !! is Hartree-Fock and the default; a hybrid Kohn-Sham build wants less.
      real(dp), intent(in), optional :: j_scale
         !! Fraction of the Coulomb term, default one. Zero is what the second
         !! pass of a range-separated build wants.
      real(dp), intent(in), optional :: omega
         !! Range-separation parameter, through `env(PTR_RANGE_OMEGA)`. Zero, the
         !! default, is the full Coulomb kernel. See the closed-shell build for
         !! why the Schwarz bounds need no rebuilding for an attenuated pass.

      integer, allocatable, intent(in), optional :: atom_images(:, :)
         !! (natm, nop): the atom each operation of a point group sends each
         !! atom to. Present and allocated, only one quartet of every set the
         !! group maps onto each other is computed, weighted by the size of the
         !! set, and what comes back is a *skeleton*: its totally symmetric
         !! part is the Fock matrix, and nothing else about it is meaningful.
         !! The density has to be totally symmetric for that to hold.

      real(dp), allocatable :: buf(:), ga(:, :), gb(:, :), ga_local(:, :), gb_local(:, :)
      real(dp), allocatable :: d_coul(:, :)
      real(dp), allocatable :: dsh(:, :)
      real(dp), allocatable :: env_local(:)
      real(dp), allocatable :: bq(:, :)
      type(eri_shell_table_t) :: tab
      real(dp) :: kq, jf
      type(c_ptr) :: opt
      integer :: s1, s2, s3, s4
      integer :: d1, d2, d3, d4, o1, o2, o3, o4
      integer :: shls(4)
      integer :: f1, f2, f3, f4, b1, b2, b3, b4, idx, ret, block_max, n
      integer :: ij, kl, npair, ipair
      integer, allocatable :: pair_i(:), pair_j(:), dims(:), offs(:), order(:)
      integer :: itask
      integer(int64) :: n_total, n_computed, n_screened, n_schwarz, n_density
      real(dp) :: schwarz
      real(dp) :: tol, deg, value, scaled
      integer, allocatable :: shell_image(:, :)
      real(dp) :: orbit
      logical :: skeleton

      n = mol%nao
      if (size(h, 1) /= n .or. size(d_alpha, 1) /= n .or. size(d_beta, 1) /= n &
          .or. size(fock_a, 1) /= n .or. size(fock_b, 1) /= n) then
         call error%set(ERROR_VALIDATION, "direct UHF Fock: matrix dimensions do not match the basis")
         return
      end if

      tol = DEFAULT_SCREEN_TOL
      if (present(screen_tol)) tol = screen_tol

      ! The shells the quartet loop runs over: the fused-sp view when the
      ! molecule carries one, its split shells otherwise. libfint's `int2e` is
      ! one of the two drivers that read a fused L shell, and is exactly what
      ! this loop calls. The Schwarz bounds arrive per split shell either way and
      ! are collapsed to match. Dimensions and offsets are copied out up front:
      ! both are read inside the parallel region.
      call eri_shell_table(mol, tab)
      call eri_schwarz_collapse(mol, bounds, bq)
      skeleton = .false.
      if (present(atom_images)) skeleton = allocated(atom_images)
      if (skeleton) then
         call shell_images(tab, atom_images, shell_image, error)
         if (error%has_error()) return
      else
         allocate (shell_image(0, 0))
      end if
      dims = tab%dims
      offs = tab%offs(1:tab%nbas)
      block_max = tab%block_max

      ! The quartet loop, flattened onto one index so it can be handed out.
      ! Enumerating shell pairs and taking `kl <= ij` covers the same quartets
      ! once each as the triangular nest, and is divisible where that is not.
      npair = tab%nbas*(tab%nbas + 1)/2
      allocate (pair_i(npair), pair_j(npair))
      ipair = 0
      do s1 = 1, tab%nbas
         do s2 = 1, s1
            ipair = ipair + 1
            pair_i(ipair) = s1
            pair_j(ipair) = s2
         end do
      end do
      call pair_work_order(pair_i, pair_j, dims, order)

      allocate (ga(n, n), gb(n, n), d_coul(n, n))
      ga = 0.0_dp
      gb = 0.0_dp

      ! The eight exchange updates below carry a quarter each, so the exchange
      ! fraction folds in here and scales all eight at no per-quartet cost.
      kq = 0.25_dp
      if (present(k_scale)) kq = 0.25_dp*k_scale
      jf = 1.0_dp
      if (present(j_scale)) jf = j_scale

      ! Coulomb sees half the total density, exchange sees the same-spin one. The
      ! closed-shell build passes D/2 to both because there D_alpha = D_beta =
      ! D/2, so the two forms are one form.
      !
      ! `j_scale` rides on this matrix rather than on the Coulomb updates, which
      ! is the same arithmetic one level out.
      d_coul = jf*0.5_dp*(d_alpha + d_beta)

      ! Elementwise largest of the three matrices the updates read. Taking the
      ! maximum rather than one of them keeps the bound a bound for every term:
      ! the Coulomb updates read `d_coul` and the exchange updates read the two
      ! spin densities, and any of the three can be the big one.
      call block_density_max(max(abs(d_coul), abs(d_alpha), abs(d_beta)), tab%nbas, offs, dims, dsh)

      ! A copy, because the range-separation parameter lives in `env` and the
      ! molecule is read-only here. See the closed-shell build for why the slot
      ! index carries a `+ 1`.
      env_local = tab%env
      if (present(omega)) env_local(LIBCINT_PTR_RANGE_OMEGA + 1) = omega

      ! Created once and reused for every quartet in this build.
      opt = c_null_ptr
      call two_electron_optimizer(mol%cartesian, opt, mol%atm, mol%natm, tab%bas, &
                                  tab%nbas, env_local)

      n_total = 0_int64
      n_computed = 0_int64
      n_screened = 0_int64
      n_schwarz = 0_int64
      n_density = 0_int64

      ! Threaded over bra pairs. libcint carries no mutable state across calls --
      ! the 2e path has no static globals, and `opt` is written once here and
      ! only read inside -- so the integrals need nothing but a private buffer
      ! each.
      !
      ! The accumulator does need care. The updates below scatter at positions
      ! that depend on all four shells, so two threads holding
      ! different quartets can land on the same element. Each thread fills its
      ! own copy and adds it in once at the end; atomics on the innermost
      ! statement would be correct too and far slower. The cost is one n*n array
      ! per thread, growing as n^2 -- **worth watching at a few thousand
      ! functions**, where a blocked scheme like GTFock's would be the answer.
      !
      ! `schedule(dynamic)`: pair ij does ij quartets, so the last chunk is
      ! thousands of times the first.
      !$omp parallel default(none) &
      !$omp    shared(mol, tab, bq, dsh, d_coul, d_alpha, d_beta, ga, gb, dims, offs, pair_i, pair_j, &
      !$omp            order, &
      !$omp            npair, tol, opt, n, block_max, kq, env_local, skeleton, shell_image) &
      !$omp    private(itask, ij, kl, s1, s2, s3, s4, d1, d2, d3, d4, o1, o2, o3, o4, &
      !$omp            shls, f1, f2, f3, f4, b1, b2, b3, b4, idx, ret, deg, value, scaled, schwarz, &
      !$omp            buf, ga_local, gb_local, orbit) &
      !$omp    reduction(+:n_total, n_computed, n_screened, n_schwarz, n_density)
      allocate (buf(block_max**4))
      allocate (ga_local(n, n), gb_local(n, n))
      ga_local = 0.0_dp
      gb_local = 0.0_dp

      !$omp do schedule(dynamic)
      do itask = 1, npair
         ij = order(itask)
         s1 = pair_i(ij)
         s2 = pair_j(ij)
         d1 = dims(s1)
         o1 = offs(s1)
         d2 = dims(s2)
         o2 = offs(s2)
         ! A quartet leads its set only if its bra pair leads its own, so most
         ! rows go here without a quartet being looked at.
         if (skeleton) then
            if (.not. pair_leads(shell_image, s1, s2)) cycle
         end if

         do kl = 1, ij
            s3 = pair_i(kl)
            s4 = pair_j(kl)
            d3 = dims(s3)
            o3 = offs(s3)
            d4 = dims(s4)
            o4 = offs(s4)

            n_total = n_total + 1_int64

            ! One rather than `jf` for the Coulomb weight: this path folded `jf`
            ! into `d_coul` before the loop, so `dsh` already carries it and
            ! passing it again would square it.
            ! One criterion, not two. The quantity that must be small is the
            ! *contribution*, so that is what the test compares; screening on the
            ! bare Schwarz bound as well would discard quartets whose weight
            ! exceeds one -- `deg` reaches eight. The two counters only attribute
            ! the decision.
            deg = pair_degeneracy(s1, s2, s3, s4)
            if (skeleton) then
               orbit = quartet_orbit(shell_image, s1, s2, s3, s4)
               if (orbit <= 0.0_dp) cycle
               deg = deg*orbit
            end if
            schwarz = bq(s1, s2)*bq(s3, s4)
            if (schwarz*density_weight(dsh, s1, s2, s3, s4, 1.0_dp, kq, deg) < tol) then
               n_screened = n_screened + 1_int64
               if (schwarz < tol) then
                  n_schwarz = n_schwarz + 1_int64
               else
                  n_density = n_density + 1_int64
               end if
               cycle
            end if

            shls = [s1 - 1, s2 - 1, s3 - 1, s4 - 1]
            ret = two_electron_block(mol%cartesian, buf, shls, mol%atm, mol%natm, &
                                     tab%bas, tab%nbas, env_local, opt)
            if (ret == 0) then
               n_screened = n_screened + 1_int64
               cycle
            end if
            n_computed = n_computed + 1_int64

            do f4 = 1, d4
               b4 = o4 + f4
               do f3 = 1, d3
                  b3 = o3 + f3
                  do f2 = 1, d2
                     b2 = o2 + f2
                     do f1 = 1, d1
                        b1 = o1 + f1

                        idx = f1 + (f2 - 1)*d1 + (f3 - 1)*d1*d2 + (f4 - 1)*d1*d2*d3
                        value = buf(idx)
                        scaled = value*deg

                        ! Two Coulomb and four exchange contributions per spin.
                        ! `ga` and `gb` are not symmetric as they stand;
                        ! symmetrising at the end is what makes these updates
                        ! equivalent to the full sum over all eight permutations.
                        ga_local(b1, b2) = ga_local(b1, b2) + d_coul(b3, b4)*scaled
                        ga_local(b3, b4) = ga_local(b3, b4) + d_coul(b1, b2)*scaled
                        ga_local(b1, b3) = ga_local(b1, b3) - kq*d_alpha(b2, b4)*scaled
                        ga_local(b2, b4) = ga_local(b2, b4) - kq*d_alpha(b1, b3)*scaled
                        ga_local(b1, b4) = ga_local(b1, b4) - kq*d_alpha(b2, b3)*scaled
                        ga_local(b2, b3) = ga_local(b2, b3) - kq*d_alpha(b1, b4)*scaled

                        gb_local(b1, b2) = gb_local(b1, b2) + d_coul(b3, b4)*scaled
                        gb_local(b3, b4) = gb_local(b3, b4) + d_coul(b1, b2)*scaled
                        gb_local(b1, b3) = gb_local(b1, b3) - kq*d_beta(b2, b4)*scaled
                        gb_local(b2, b4) = gb_local(b2, b4) - kq*d_beta(b1, b3)*scaled
                        gb_local(b1, b4) = gb_local(b1, b4) - kq*d_beta(b2, b3)*scaled
                        gb_local(b2, b3) = gb_local(b2, b3) - kq*d_beta(b1, b4)*scaled
                     end do
                  end do
               end do
            end do
         end do
      end do
      !$omp end do

      !$omp critical(mqc_direct_fock_uhf_accumulate)
      ga = ga + ga_local
      gb = gb + gb_local
      !$omp end critical(mqc_direct_fock_uhf_accumulate)

      deallocate (buf, ga_local, gb_local)
      !$omp end parallel

      stats%quartets_total = n_total
      stats%quartets_computed = n_computed
      stats%quartets_screened = n_screened
      stats%screened_schwarz = n_schwarz
      stats%screened_density = n_density

      call libcint_del_optimizer(opt)

      fock_a = h + 0.5_dp*(ga + transpose(ga))
      fock_b = h + 0.5_dp*(gb + transpose(gb))

      deallocate (ga, gb, d_coul, dims, offs, pair_i, pair_j, env_local)
   end subroutine build_fock_direct_uhf

   subroutine build_fock_direct_uhf_many(mol, h, d_alpha, d_beta, bounds, focks_a, &
                                         focks_b, stats, error, screen_tol, k_scale, &
                                         j_scale, omega, antisymmetric, density_screen)
      !! F_sigma = H + j J(D_a + D_b) - k K(D_sigma) for many spin-density pairs
      !!
      !! `build_fock_direct_uhf` for a whole batch, over one pass of the
      !! integrals. **The spin densities are the true ones**, `C_sigma
      !! C_sigma^T` and not the doubled closed-shell matrix, so what comes back
      !! for set `p` is
      !!
      !!     F_a(p) = H + j J[D_a(p) + D_b(p)] - k K[D_a(p)]
      !!     F_b(p) = H + j J[D_a(p) + D_b(p)] - k K[D_b(p)]
      !!
      !! -- **full** exchange of the same spin, not the half the closed-shell
      !! build carries, which is the one place a restricted routine cannot
      !! stand in for this one. Feeding it `D_a = D_b = D/2` reproduces
      !! `build_fock_direct_many` on `D` exactly, and the test says so.
      !!
      !! **Screening is shared and density-independent by default**, as in the
      !! closed-shell batch: every set sees the same quartets, so a batch is
      !! bit-for-bit what the same pairs give one at a time, and an excitation
      !! solver's trial vectors -- which shrink towards zero as it converges --
      !! keep meeting the same linear map between applications.
      !!
      !! **Symmetric pairs, or antisymmetric ones if said so.** The six updates
      !! per spin fold three of the eight permutations into a multiplicity
      !! factor and stand in for the rest by symmetrising at the end, which
      !! assumes each density is symmetric. Announced through `antisymmetric`
      !! the same accumulation is exact for antisymmetric ones instead: the
      !! Coulomb term is dropped, since it vanishes, and the output is
      !! antisymmetrised rather than symmetrised. Both spins of every set carry
      !! the one symmetry.
      !!
      !! The accumulator is a copy per thread, `2 n_set n^2` doubles of it, as
      !! on the single-density path this is a copy of. That is what caps the
      !! batch: `DEFAULT_RESPONSE_BATCH` vectors of a few hundred functions is
      !! tens of megabytes a thread, and a few thousand functions would not be.
      ! TODO(mqc): the accumulator is a copy per thread reduced under one
      ! `critical`, which is what `build_fock_direct_many` abandoned for the
      ! tile-lock scheme above it: the copies cost `2 n_set n^2` doubles a
      ! thread and the reduction over them grows with the batch width, so a
      ! wide unrestricted batch is capped by memory long before the integrals
      ! run out. Port the tile locks here once this path is worth measuring.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: h(:, :)             !! Core Hamiltonian, added to every set
      real(dp), intent(in) :: d_alpha(:, :, :)    !! (n_ao, n_ao, n_set)
      real(dp), intent(in) :: d_beta(:, :, :)     !! (n_ao, n_ao, n_set)
      real(dp), intent(in) :: bounds(:, :)        !! From `schwarz_bounds`
      real(dp), allocatable, intent(out) :: focks_a(:, :, :), focks_b(:, :, :)
      type(direct_stats_t), intent(out) :: stats
      type(error_t), intent(inout) :: error
      real(dp), intent(in), optional :: screen_tol
      real(dp), intent(in), optional :: k_scale
         !! Fraction of exact exchange, one by default.
      real(dp), intent(in), optional :: j_scale
         !! Fraction of Coulomb, one by default. Zero is the attenuated pass of
         !! a range-separated build, whose full-range pass already supplied it.
      real(dp), intent(in), optional :: omega
         !! Range separation, through `env(PTR_RANGE_OMEGA)`.
      logical, intent(in), optional :: antisymmetric
         !! Every density in the batch is antisymmetric. Off by default.
      logical, intent(in), optional :: density_screen
         !! Also skip a quartet whose largest contribution over every set and
         !! both spins is negligible. Off by default, which is what keeps a
         !! batch equal to the same pairs one at a time.

      real(dp), allocatable :: buf(:), ga(:, :, :), gb(:, :, :)
      real(dp), allocatable :: ga_local(:, :, :), gb_local(:, :, :)
      real(dp), allocatable :: d_coul(:, :, :), da(:, :, :), db(:, :, :)
      real(dp), allocatable :: dsh(:, :), dsh_set(:, :)
      real(dp), allocatable :: env_local(:), bq(:, :)
      type(eri_shell_table_t) :: tab
      real(dp) :: kq, jf, fold
      type(c_ptr) :: opt
      integer :: s1, s2, s3, s4
      integer :: d1, d2, d3, d4, o1, o2, o3, o4
      integer :: shls(4)
      integer :: f1, f2, f3, f4, b1, b2, b3, b4, idx, ret, block_max, n
      integer :: ij, kl, npair, ipair, iset, n_set
      integer, allocatable :: pair_i(:), pair_j(:), dims(:), offs(:), order(:)
      integer :: itask
      integer(int64) :: n_total, n_computed, n_screened, n_schwarz, n_density
      real(dp) :: schwarz
      real(dp) :: tol, deg, value, scaled
      logical :: anti, weight_density

      n = mol%nao
      n_set = size(d_alpha, 3)
      if (size(h, 1) /= n .or. size(h, 2) /= n &
          .or. size(d_alpha, 1) /= n .or. size(d_alpha, 2) /= n &
          .or. size(d_beta, 1) /= n .or. size(d_beta, 2) /= n &
          .or. size(d_beta, 3) /= n_set) then
         call error%set(ERROR_VALIDATION, "direct UHF Fock batch: matrix dimensions "// &
                        "do not match the basis, or the two spins are different batches")
         return
      end if
      if (n_set < 1) then
         call error%set(ERROR_VALIDATION, "direct UHF Fock batch: no densities to "// &
                        "contract against")
         return
      end if
      allocate (focks_a(n, n, n_set), focks_b(n, n, n_set))

      tol = DEFAULT_SCREEN_TOL
      if (present(screen_tol)) tol = screen_tol

      ! The fused-sp view where the molecule carries one, as everywhere here.
      call eri_shell_table(mol, tab)
      call eri_schwarz_collapse(mol, bounds, bq)
      dims = tab%dims
      offs = tab%offs(1:tab%nbas)
      block_max = tab%block_max

      npair = tab%nbas*(tab%nbas + 1)/2
      allocate (pair_i(npair), pair_j(npair))
      ipair = 0
      do s1 = 1, tab%nbas
         do s2 = 1, s1
            ipair = ipair + 1
            pair_i(ipair) = s1
            pair_j(ipair) = s2
         end do
      end do
      call pair_work_order(pair_i, pair_j, dims, order)

      kq = 0.25_dp
      if (present(k_scale)) kq = 0.25_dp*k_scale
      jf = 1.0_dp
      if (present(j_scale)) jf = j_scale
      anti = .false.
      if (present(antisymmetric)) anti = antisymmetric
      fold = 1.0_dp
      if (anti) then
         jf = 0.0_dp
         fold = -1.0_dp
      end if

      ! **Set index fastest**, in the densities and in the accumulators both:
      ! the six updates land on six matrix elements, and with the set slowest
      ! each is `n_set` scattered read-modify-writes a stride of `n^2` apart.
      ! The closed-shell batch measured that layout costing almost linearly in
      ! the batch width; this one is its twin.
      allocate (d_coul(n_set, n, n), da(n_set, n, n), db(n_set, n, n))
      do iset = 1, n_set
         ! Coulomb sees half the total density, exchange the same-spin one,
         ! which in the closed-shell case are the one matrix `D/2`. `j_scale`
         ! rides on this matrix rather than on the Coulomb updates, which is
         ! the same arithmetic one level out.
         d_coul(iset, :, :) = jf*0.5_dp*(d_alpha(:, :, iset) + d_beta(:, :, iset))
         da(iset, :, :) = d_alpha(:, :, iset)
         db(iset, :, :) = d_beta(:, :, iset)
      end do

      ! The largest element per shell pair over every set and both spins, which
      ! is what the density screen multiplies the Schwarz bound by. One for the
      ! batch: the quartets kept have to be the same for every set.
      weight_density = .false.
      if (present(density_screen)) weight_density = density_screen
      if (weight_density) then
         allocate (dsh(tab%nbas, tab%nbas))
         dsh = 0.0_dp
         do iset = 1, n_set
            call block_density_max(max(abs(jf*0.5_dp*(d_alpha(:, :, iset) &
                                                      + d_beta(:, :, iset))), &
                                       abs(d_alpha(:, :, iset)), &
                                       abs(d_beta(:, :, iset))), &
                                   tab%nbas, offs, dims, dsh_set)
            dsh = max(dsh, dsh_set)
            deallocate (dsh_set)
         end do
      else
         allocate (dsh(0, 0))
      end if

      ! A copy, because the range-separation parameter lives in `env` and the
      ! molecule is read-only here.
      env_local = tab%env
      if (present(omega)) env_local(LIBCINT_PTR_RANGE_OMEGA + 1) = omega

      opt = c_null_ptr
      call two_electron_optimizer(mol%cartesian, opt, mol%atm, mol%natm, tab%bas, &
                                  tab%nbas, env_local)

      allocate (ga(n_set, n, n), gb(n_set, n, n))
      ga = 0.0_dp
      gb = 0.0_dp

      n_total = 0_int64
      n_computed = 0_int64
      n_screened = 0_int64
      n_schwarz = 0_int64
      n_density = 0_int64

      !$omp parallel default(none) &
      !$omp    shared(mol, tab, bq, dsh, weight_density, d_coul, da, db, ga, gb, &
      !$omp           dims, offs, pair_i, pair_j, order, npair, tol, opt, n, &
      !$omp           block_max, kq, jf, env_local, n_set) &
      !$omp    private(itask, ij, kl, s1, s2, s3, s4, d1, d2, d3, d4, o1, o2, o3, o4, &
      !$omp            shls, f1, f2, f3, f4, b1, b2, b3, b4, idx, ret, deg, value, &
      !$omp            scaled, schwarz, buf, ga_local, gb_local) &
      !$omp    reduction(+:n_total, n_computed, n_screened, n_schwarz, n_density)
      allocate (buf(block_max**4))
      allocate (ga_local(n_set, n, n), gb_local(n_set, n, n))
      ga_local = 0.0_dp
      gb_local = 0.0_dp

      !$omp do schedule(dynamic)
      do itask = 1, npair
         ij = order(itask)
         s1 = pair_i(ij)
         s2 = pair_j(ij)
         d1 = dims(s1)
         o1 = offs(s1)
         d2 = dims(s2)
         o2 = offs(s2)

         do kl = 1, ij
            s3 = pair_i(kl)
            s4 = pair_j(kl)
            d3 = dims(s3)
            o3 = offs(s3)
            d4 = dims(s4)
            o4 = offs(s4)

            n_total = n_total + 1_int64

            deg = pair_degeneracy(s1, s2, s3, s4)
            schwarz = bq(s1, s2)*bq(s3, s4)
            if (weight_density) then
               ! One for the Coulomb weight: `jf` is already inside `dsh`.
               if (schwarz*density_weight(dsh, s1, s2, s3, s4, 1.0_dp, kq, deg) < tol) then
                  n_screened = n_screened + 1_int64
                  if (schwarz < tol) then
                     n_schwarz = n_schwarz + 1_int64
                  else
                     n_density = n_density + 1_int64
                  end if
                  cycle
               end if
            else if (schwarz < tol) then
               n_screened = n_screened + 1_int64
               n_schwarz = n_schwarz + 1_int64
               cycle
            end if

            shls = [s1 - 1, s2 - 1, s3 - 1, s4 - 1]
            ret = two_electron_block(mol%cartesian, buf, shls, mol%atm, mol%natm, &
                                     tab%bas, tab%nbas, env_local, opt)
            if (ret == 0) then
               n_screened = n_screened + 1_int64
               cycle
            end if
            n_computed = n_computed + 1_int64

            do f4 = 1, d4
               b4 = o4 + f4
               do f3 = 1, d3
                  b3 = o3 + f3
                  do f2 = 1, d2
                     b2 = o2 + f2
                     do f1 = 1, d1
                        b1 = o1 + f1

                        idx = f1 + (f2 - 1)*d1 + (f3 - 1)*d1*d2 + (f4 - 1)*d1*d2*d3
                        value = buf(idx)
                        scaled = value*deg

                        ! Two Coulomb and four exchange contributions per spin,
                        ! each a contiguous vector over the batch. `ga` and `gb`
                        ! are not symmetric as they stand; folding at the end is
                        ! what stands in for the remaining permutations.
                        if (jf /= 0.0_dp) then
                           ga_local(:, b1, b2) = ga_local(:, b1, b2) + scaled*d_coul(:, b3, b4)
                           ga_local(:, b3, b4) = ga_local(:, b3, b4) + scaled*d_coul(:, b1, b2)
                           gb_local(:, b1, b2) = gb_local(:, b1, b2) + scaled*d_coul(:, b3, b4)
                           gb_local(:, b3, b4) = gb_local(:, b3, b4) + scaled*d_coul(:, b1, b2)
                        end if
                        ga_local(:, b1, b3) = ga_local(:, b1, b3) - kq*scaled*da(:, b2, b4)
                        ga_local(:, b2, b4) = ga_local(:, b2, b4) - kq*scaled*da(:, b1, b3)
                        ga_local(:, b1, b4) = ga_local(:, b1, b4) - kq*scaled*da(:, b2, b3)
                        ga_local(:, b2, b3) = ga_local(:, b2, b3) - kq*scaled*da(:, b1, b4)
                        gb_local(:, b1, b3) = gb_local(:, b1, b3) - kq*scaled*db(:, b2, b4)
                        gb_local(:, b2, b4) = gb_local(:, b2, b4) - kq*scaled*db(:, b1, b3)
                        gb_local(:, b1, b4) = gb_local(:, b1, b4) - kq*scaled*db(:, b2, b3)
                        gb_local(:, b2, b3) = gb_local(:, b2, b3) - kq*scaled*db(:, b1, b4)
                     end do
                  end do
               end do
            end do
         end do
      end do
      !$omp end do

      !$omp critical(mqc_direct_fock_uhf_many_accumulate)
      ga = ga + ga_local
      gb = gb + gb_local
      !$omp end critical(mqc_direct_fock_uhf_many_accumulate)

      deallocate (buf, ga_local, gb_local)
      !$omp end parallel

      stats%quartets_total = n_total
      stats%quartets_computed = n_computed
      stats%quartets_screened = n_screened
      stats%screened_schwarz = n_schwarz
      stats%screened_density = n_density

      call libcint_del_optimizer(opt)

      do iset = 1, n_set
         do b2 = 1, n
            do b1 = 1, n
               focks_a(b1, b2, iset) = h(b1, b2) &
                                       + 0.5_dp*(ga(iset, b1, b2) + fold*ga(iset, b2, b1))
               focks_b(b1, b2, iset) = h(b1, b2) &
                                       + 0.5_dp*(gb(iset, b1, b2) + fold*gb(iset, b2, b1))
            end do
         end do
      end do

      deallocate (ga, gb, d_coul, da, db, dsh, dims, offs, pair_i, pair_j, env_local)
   end subroutine build_fock_direct_uhf_many

end module mqc_czt_direct
