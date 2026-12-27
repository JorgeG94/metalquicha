!! The restricted Hamiltonian applied to a vector, a block of classes at a time
module mqc_ormas_product
   !! `sigma = H c` and the density matrices over an occupation-restricted
   !! space, threaded and without storing anything the size of the closure.
   !!
   !! Both are sums over the determinants `K` of the closure of products of
   !! `<K|E_pq|c>`. A *piece* is one alpha string by a run of beta strings of
   !! one occupation class: it is gathered, multiplied and scattered by one
   !! thread out of its own buffers, as `sigma_paired` in `mqc_ci` does for a
   !! complete space.
   !!
   !! Occupation-restricted multiple active spaces are Ivanic's, J. Chem. Phys.
   !! 119, 9364 (2003). The resolution of the Hamiltonian through `E_pq E_rs` is
   !! Knowles and Handy's, Chem. Phys. Lett. 111, 315 (1984), and the strings of
   !! a restricted space sorted into classes, with the vector in blocks of them,
   !! are Olsen, Roos, Jorgensen and Jensen's, J. Chem. Phys. 89, 2185 (1988).
   !! The implementation is this repository's own.
   ! What a restriction saves is orbital pairs. `<K|E_pq|c>` vanishes unless
   ! exciting `K` reaches the space, and a run is a set of beta strings that
   ! agree on every subspace but the last, so most pairs vanish for a whole
   ! piece. Only the others are gathered and multiplied. A determinant outside
   ! the space is reached by the few excitations that repair it and costs next
   ! to nothing, however many of them there are.
   !
   ! The scatter writes where the gather read, since `E_pq + E_qp` is its own
   ! adjoint, so the pairs of a piece are found once.
   !
   ! A penalty on the total spin puts `-(pq|qp)` in the integrals, which is
   ! symmetric only under exchanging both pairs at once. Over the antisymmetric
   ! pairs it is diagonal, so it costs a second gather and scatter and no
   ! second multiply.
   use, intrinsic :: iso_fortran_env, only: int64
   use pic_types, only: dp
   use pic_blas_interfaces, only: pic_gemm
   use mqc_error, only: error_t
   use mqc_determinants, only: link_table_t
   use mqc_ci, only: split_by_pair_symmetry, ANTI_DIAGONAL, ANTI_FULL
   use mqc_math_utils, only: binomial
   use mqc_ormas_space, only: ormas_space_t, ormas_closure_t
   use omp_lib, only: omp_get_max_threads, omp_get_thread_num
   implicit none
   private

   public :: ormas_plan_t
   public :: plan_ormas_product
   public :: ormas_product
   public :: ormas_pair_products
   public :: ormas_one_electron
   public :: ormas_one_electron_overlaps
   public :: ormas_exchange_parity
   public :: ormas_team_size
   public :: average_exchange
   public :: ormas_workspace_bytes

   integer, parameter :: LONGEST_RUN = 256
      !! Beta strings a piece covers at most
   integer, parameter :: SHORTEST_RUN = 16
      !! Strings a run has to hold before a difference in the subspaces before
      !! the last is let end it
   integer, parameter :: STRING_CHUNK = 4
      !! Consecutive alpha strings a thread is dealt at a time
   integer(int64), parameter :: LEAST_PER_THREAD = 500_int64
      !! Determinants a thread has to be given to be worth starting. The
      !! threads meet twice in every run, and a small space has many runs of
      !! next to nothing.
   integer, parameter :: OVERLAP_GROUPS = 64
      !! Pieces `ormas_one_electron_overlaps` is summed in
   integer, parameter :: TILE = 64
      !! Edge of the tiles a vector is transposed in

   type :: spin_rows_t
      !! One spin's excitations, those reaching one class next to one another
      !!
      !! Every string of a class has as many excitations into each other class,
      !! so where a class's rows lie is stored per class and not per string.
      integer :: n_strings = 0
      integer, allocatable :: dest(:, :)    !! (row, string)
      integer, allocatable :: pair(:, :)
         !! (row, string) the unordered pair, `p(p-1)/2 + q` with `p >= q`
      integer, allocatable :: ordered(:, :)
         !! (row, string) `p + (q-1)norb` of the `E_pq` with `<string|E_pq|dest>`
         !! equal to `phase`
      real(dp), allocatable :: phase(:, :)  !! (row, string)
      real(dp), allocatable :: turned(:, :)
         !! (row, string) `<string|E_pq - E_qp|dest>` with `p > q`: `phase` or
         !! minus it, and zero for `p = q`
      integer, allocatable :: n_reached(:)  !! Classes a string of each class reaches
      integer, allocatable :: reached(:, :)  !! (slot, class) which class
      integer, allocatable :: first(:, :), last(:, :)   !! (slot, class) its rows
   contains
      procedure :: destroy => spin_rows_destroy
   end type spin_rows_t

   type :: ormas_plan_t
      !! What a product needs beside the vector, built once per Hamiltonian
      logical :: usable = .false.
         !! False for a tensor the contraction over unordered pairs cannot
         !! take: one that couples a symmetric pair with an antisymmetric one,
         !! or two antisymmetric ones
      logical :: same_strings = .false.
         !! Whether the two spins have the same strings, so that a vector can
         !! have a parity under exchanging them
      type(spin_rows_t) :: alpha, beta
      integer :: n_runs = 0
      integer, allocatable :: run_class(:), run_first(:), run_last(:)
         !! The beta strings cut into runs, each inside one class
      real(dp), allocatable :: symmetric(:, :)
         !! (rs, pq): `g(pq,rs)` from `split_by_pair_symmetry`, transposed, for
         !! a multiply from the right. Unallocated in a plan made for the
         !! density matrices.
      real(dp), allocatable :: antisymmetric(:)
         !! (pq) what multiplies `(E_pq - E_qp)^2`, zero for `p = q`. Allocated
         !! only for a tensor that has such a part, as a spin penalty does.
   contains
      procedure :: destroy => ormas_plan_destroy
   end type ormas_plan_t

   type :: run_entries_t
      !! The beta excitations of one run that reach the space beside one alpha
      !! class, sorted by orbital pair
      integer :: run = 0, alpha_class = 0
      integer :: n_pairs = 0
      integer, allocatable :: pair(:), first(:), last(:)
         !! The pairs that occur, and the entries of each
      integer, allocatable :: place(:)     !! Position in the run, from one
      integer, allocatable :: column(:)
         !! Where in an alpha string's row the source is, from one
      real(dp), allocatable :: phase(:)
      real(dp), allocatable :: turned(:)   !! As in `spin_rows_t`
   contains
      procedure :: destroy => run_entries_destroy
   end type run_entries_t

   type :: active_pairs_t
      !! The orbital pairs one piece has
      integer :: n = 0
      integer, allocatable :: list(:)   !! Ascending
      integer, allocatable :: slot(:)   !! Of every pair, its position in `list`
      logical, allocatable :: marked(:)
   contains
      procedure :: destroy => active_pairs_destroy
   end type active_pairs_t

contains

   pure subroutine run_entries_destroy(this)
      !! Give back the room for the entries
      class(run_entries_t), intent(inout) :: this

      if (allocated(this%pair)) deallocate (this%pair)
      if (allocated(this%first)) deallocate (this%first)
      if (allocated(this%last)) deallocate (this%last)
      if (allocated(this%place)) deallocate (this%place)
      if (allocated(this%column)) deallocate (this%column)
      if (allocated(this%phase)) deallocate (this%phase)
      if (allocated(this%turned)) deallocate (this%turned)
      this%run = 0
      this%alpha_class = 0
      this%n_pairs = 0
   end subroutine run_entries_destroy

   pure subroutine active_pairs_destroy(this)
      !! Give back the lists of pairs
      class(active_pairs_t), intent(inout) :: this

      if (allocated(this%list)) deallocate (this%list)
      if (allocated(this%slot)) deallocate (this%slot)
      if (allocated(this%marked)) deallocate (this%marked)
      this%n = 0
   end subroutine active_pairs_destroy

   subroutine plan_ormas_product(space, alpha_table, beta_table, plan, error, folded)
      !! Tables for `ormas_product`, or without `folded` for the densities alone
      type(ormas_space_t), intent(in) :: space
      type(link_table_t), intent(in) :: alpha_table, beta_table   !! From `build_ormas_links`
      type(ormas_plan_t), intent(out) :: plan
      type(error_t), intent(inout) :: error
      real(dp), intent(in), optional :: folded(:, :)   !! From `absorb_one_electron`

      real(dp), allocatable :: symmetric(:, :), antisymmetric(:, :)
      integer :: anti_kind, p, q
      logical :: paired

      if (error%has_error()) return
      if (present(folded)) then
         call split_by_pair_symmetry(folded, space%n_active_orbitals, symmetric, &
                                     antisymmetric, anti_kind, paired)
         plan%usable = paired .and. anti_kind /= ANTI_FULL
         if (.not. plan%usable) return
         plan%symmetric = transpose(symmetric)
         if (anti_kind == ANTI_DIAGONAL) then
            allocate (plan%antisymmetric(size(symmetric, 1)), source=0.0_dp)
            do p = 2, space%n_active_orbitals
               do q = 1, p - 1
                  plan%antisymmetric(p*(p - 1)/2 + q) = &
                     antisymmetric((p - 1)*(p - 2)/2 + q, 1)
               end do
            end do
         end if
      end if
      ! With equal counts the two lists of strings are the same one: see
      ! `ormas_strings`.
      plan%same_strings = space%n_alpha == space%n_beta
      call sort_rows(alpha_table, space%alpha_string_class, space%n_alpha_classes, &
                     space%alpha_offset, plan%alpha)
      call sort_rows(beta_table, space%beta_string_class, space%n_beta_classes, &
                     space%beta_offset, plan%beta)
      call cut_runs(space, plan)
   end subroutine plan_ormas_product

   pure subroutine ormas_plan_destroy(this)
      !! Give back everything the plan holds
      class(ormas_plan_t), intent(inout) :: this

      call this%alpha%destroy()
      call this%beta%destroy()
      if (allocated(this%run_class)) deallocate (this%run_class)
      if (allocated(this%run_first)) deallocate (this%run_first)
      if (allocated(this%run_last)) deallocate (this%run_last)
      if (allocated(this%symmetric)) deallocate (this%symmetric)
      if (allocated(this%antisymmetric)) deallocate (this%antisymmetric)
      this%n_runs = 0
      this%usable = .false.
      this%same_strings = .false.
   end subroutine ormas_plan_destroy

   pure subroutine spin_rows_destroy(this)
      !! Give back everything one spin's rows hold
      class(spin_rows_t), intent(inout) :: this

      if (allocated(this%dest)) deallocate (this%dest)
      if (allocated(this%pair)) deallocate (this%pair)
      if (allocated(this%ordered)) deallocate (this%ordered)
      if (allocated(this%phase)) deallocate (this%phase)
      if (allocated(this%turned)) deallocate (this%turned)
      if (allocated(this%n_reached)) deallocate (this%n_reached)
      if (allocated(this%reached)) deallocate (this%reached)
      if (allocated(this%first)) deallocate (this%first)
      if (allocated(this%last)) deallocate (this%last)
      this%n_strings = 0
   end subroutine spin_rows_destroy

   subroutine sort_rows(table, string_class, n_classes, offset, rows)
      !! Reorder every string's excitations by the class they reach
      type(link_table_t), intent(in) :: table
      integer, intent(in) :: string_class(:)
      integer, intent(in) :: n_classes
      integer(int64), intent(in) :: offset(:)
      type(spin_rows_t), intent(out) :: rows

      integer :: counts(n_classes), next(n_classes)
      integer :: s, g, r, row, at, p, q, slots, most

      rows%n_strings = table%n_strings
      allocate (rows%n_reached(n_classes), source=0)

      ! The first string of a class speaks for all of it.
      most = 0
      do g = 1, n_classes
         call count_reached(int(offset(g)) + 1)
         rows%n_reached(g) = count(counts > 0)
         most = max(most, rows%n_reached(g))
      end do
      allocate (rows%reached(most, n_classes), source=0)
      allocate (rows%first(most, n_classes), source=1)
      allocate (rows%last(most, n_classes), source=0)
      allocate (rows%dest(table%n_rows, table%n_strings), source=0)
      allocate (rows%pair(table%n_rows, table%n_strings), source=0)
      allocate (rows%ordered(table%n_rows, table%n_strings), source=0)
      allocate (rows%phase(table%n_rows, table%n_strings), source=0.0_dp)
      allocate (rows%turned(table%n_rows, table%n_strings), source=0.0_dp)

      do g = 1, n_classes
         call count_reached(int(offset(g)) + 1)
         slots = 0
         at = 0
         do r = 1, n_classes
            next(r) = at
            if (counts(r) == 0) cycle
            slots = slots + 1
            rows%reached(slots, g) = r
            rows%first(slots, g) = at + 1
            at = at + counts(r)
            rows%last(slots, g) = at
         end do
         counts = next
         do s = int(offset(g)) + 1, int(offset(g + 1))
            next = counts
            do row = 1, table%n_rows
               if (table%dest(row, s) == 0) cycle
               r = string_class(table%dest(row, s))
               next(r) = next(r) + 1
               p = max(table%cre(row, s), table%des(row, s))
               q = min(table%cre(row, s), table%des(row, s))
               rows%dest(next(r), s) = table%dest(row, s)
               rows%pair(next(r), s) = p*(p - 1)/2 + q
               rows%ordered(next(r), s) = table%des(row, s) + &
                                          (table%cre(row, s) - 1)*table%n_orbitals
               rows%phase(next(r), s) = real(table%phase(row, s), dp)
               ! `E_pq` here creates in `des`, read from the destination.
               if (table%des(row, s) > table%cre(row, s)) then
                  rows%turned(next(r), s) = rows%phase(next(r), s)
               else if (table%des(row, s) < table%cre(row, s)) then
                  rows%turned(next(r), s) = -rows%phase(next(r), s)
               end if
            end do
         end do
      end do

   contains

      subroutine count_reached(string)
         !! `counts`, the excitations of one string into each class
         integer, intent(in) :: string
         integer :: excitation

         counts = 0
         do excitation = 1, table%n_rows
            if (table%dest(excitation, string) == 0) cycle
            associate (class => string_class(table%dest(excitation, string)))
               counts(class) = counts(class) + 1
            end associate
         end do
      end subroutine count_reached
   end subroutine sort_rows

   subroutine cut_runs(space, plan)
      !! Cut the beta strings into runs
      !!
      !! The last subspace varies fastest within a class, so strings that agree
      !! on all the others are consecutive. A run stays inside one such group;
      !! where a group is under `SHORTEST_RUN` strings, inside the group that
      !! agrees on one subspace fewer.
      type(ormas_space_t), intent(in) :: space
      type(ormas_plan_t), intent(inout) :: plan

      integer(int64) :: group, start, length, pieces, piece, low
      integer :: g, k, pass

      do pass = 1, 2
         plan%n_runs = 0
         do g = 1, space%n_beta_classes
            group = 1_int64
            do k = space%n_subspaces, 1, -1
               group = group*binomial(space%n_orbitals(k), space%beta_class(k, g))
               if (group >= SHORTEST_RUN) exit
            end do
            pieces = (group + LONGEST_RUN - 1)/LONGEST_RUN
            length = (group + pieces - 1)/pieces
            do start = space%beta_offset(g), space%beta_offset(g + 1) - 1, group
               do piece = 1, pieces
                  low = start + (piece - 1)*length + 1
                  if (low > start + group) exit
                  plan%n_runs = plan%n_runs + 1
                  if (pass == 1) cycle
                  plan%run_class(plan%n_runs) = g
                  plan%run_first(plan%n_runs) = int(low)
                  plan%run_last(plan%n_runs) = int(min(low + length - 1, start + group))
               end do
            end do
         end do
         if (pass == 2) exit
         allocate (plan%run_class(plan%n_runs), plan%run_first(plan%n_runs))
         allocate (plan%run_last(plan%n_runs))
      end do
   end subroutine cut_runs

   subroutine allocate_entries(plan, entries)
      !! Room for the entries of any run
      type(ormas_plan_t), intent(in) :: plan
      type(run_entries_t), intent(out) :: entries

      integer :: most

      most = maxval(plan%run_last - plan%run_first + 1)*size(plan%beta%dest, 1)
      allocate (entries%place(most), entries%column(most), entries%phase(most))
      allocate (entries%turned(most))
      allocate (entries%pair(most), entries%first(most), entries%last(most))
   end subroutine allocate_entries

   subroutine collect_entries(space, rows, pair_of, plan, run, ga, n_pairs, entries)
      !! The beta excitations of a run beside an alpha string of class `ga`
      type(ormas_space_t), intent(in) :: space
      type(spin_rows_t), intent(in) :: rows
      integer, intent(in) :: pair_of(:, :)   !! `rows%pair` or `rows%ordered`
      type(ormas_plan_t), intent(in) :: plan
      integer, intent(in) :: run, ga
      integer, intent(in) :: n_pairs         !! Orbital pairs there are
      type(run_entries_t), intent(inout) :: entries

      integer :: next(n_pairs)
      integer :: gb, slot, reached, s, row, pair, at

      entries%run = run
      entries%alpha_class = ga
      gb = plan%run_class(run)

      next = 0
      do slot = 1, rows%n_reached(gb)
         if (.not. space%compatible(rows%reached(slot, gb), ga)) cycle
         do s = plan%run_first(run), plan%run_last(run)
            do row = rows%first(slot, gb), rows%last(slot, gb)
               next(pair_of(row, s)) = next(pair_of(row, s)) + 1
            end do
         end do
      end do

      entries%n_pairs = 0
      at = 0
      do pair = 1, n_pairs
         if (next(pair) == 0) cycle
         entries%n_pairs = entries%n_pairs + 1
         entries%pair(entries%n_pairs) = pair
         entries%first(entries%n_pairs) = at + 1
         at = at + next(pair)
         entries%last(entries%n_pairs) = at
         next(pair) = entries%first(entries%n_pairs)
      end do

      do slot = 1, rows%n_reached(gb)
         reached = rows%reached(slot, gb)
         if (.not. space%compatible(reached, ga)) cycle
         do s = plan%run_first(run), plan%run_last(run)
            do row = rows%first(slot, gb), rows%last(slot, gb)
               at = next(pair_of(row, s))
               next(pair_of(row, s)) = at + 1
               entries%place(at) = s - plan%run_first(run) + 1
               entries%column(at) = int(space%block_offset(reached, ga) + &
                                        rows%dest(row, s) - space%beta_offset(reached))
               entries%phase(at) = rows%phase(row, s)
               entries%turned(at) = rows%turned(row, s)
            end do
         end do
      end do
   end subroutine collect_entries

   subroutine find_active(space, rows, pair_of, ia, ga, gb, entries, active, changed)
      !! The pairs of the piece of alpha string `ia` and the run in `entries`
      type(ormas_space_t), intent(in) :: space
      type(spin_rows_t), intent(in) :: rows
      integer, intent(in) :: pair_of(:, :)
      integer, intent(in) :: ia, ga, gb
      type(run_entries_t), intent(in) :: entries
      type(active_pairs_t), intent(inout) :: active
      logical, intent(out) :: changed   !! Whether they are not the last piece's

      integer :: slot, row, pair, n

      active%marked = .false.
      do n = 1, entries%n_pairs
         active%marked(entries%pair(n)) = .true.
      end do
      do slot = 1, rows%n_reached(ga)
         if (.not. space%compatible(gb, rows%reached(slot, ga))) cycle
         do row = rows%first(slot, ga), rows%last(slot, ga)
            active%marked(pair_of(row, ia)) = .true.
         end do
      end do

      changed = .false.
      n = 0
      do pair = 1, size(active%marked)
         if (.not. active%marked(pair)) cycle
         n = n + 1
         if (active%list(n) == pair) cycle
         changed = .true.
         active%list(n) = pair
      end do
      changed = changed .or. n /= active%n
      active%n = n
      do n = 1, active%n
         active%slot(active%list(n)) = n
      end do
   end subroutine find_active

   subroutine allocate_active(n_pairs, active)
      !! Room for every pair, and a list no piece has
      integer, intent(in) :: n_pairs
      type(active_pairs_t), intent(out) :: active

      allocate (active%list(n_pairs), active%slot(n_pairs), source=0)
      allocate (active%marked(n_pairs), source=.false.)
      active%n = -1
   end subroutine allocate_active

   subroutine gather_piece(space, rows, pair_of, phase, entry_phase, ia, ga, gb, first, &
                           width, entries, active, ci, gathered)
      !! `<K|E_pq|c>`, or for unordered pairs `<K|E_pq + E_qp|c>`, over a piece
      !!
      !! With the `turned` phases in place of `phase`, `<K|E_pq - E_qp|c>`.
      !!
      !! Read by destination: a row of `K` says which determinant the same pair
      !! of orbitals reaches it from.
      type(ormas_space_t), intent(in) :: space
      type(spin_rows_t), intent(in) :: rows       !! Alpha
      integer, intent(in) :: pair_of(:, :)
      real(dp), intent(in) :: phase(:, :)         !! Of `rows`
      real(dp), intent(in) :: entry_phase(:)      !! Of `entries`
      integer, intent(in) :: ia, ga, gb, first, width
      type(run_entries_t), intent(in) :: entries
      type(active_pairs_t), intent(in) :: active
      real(dp), intent(in) :: ci(:)
      real(dp), intent(out) :: gathered(width, active%n)

      integer :: n, slot, row, reached, column, e
      integer(int64) :: base

      gathered = 0.0_dp
      base = space%alpha_base(ia)
      do n = 1, entries%n_pairs
         column = active%slot(entries%pair(n))
         ! A string has one excitation at most of an unordered pair, so no
         ! place comes twice in one pair.
         !$omp simd
         do e = entries%first(n), entries%last(n)
            gathered(entries%place(e), column) = gathered(entries%place(e), column) &
                                                 + entry_phase(e)*ci(base + entries%column(e))
         end do
      end do
      do slot = 1, rows%n_reached(ga)
         reached = rows%reached(slot, ga)
         if (.not. space%compatible(gb, reached)) cycle
         do row = rows%first(slot, ga), rows%last(slot, ga)
            column = active%slot(pair_of(row, ia))
            base = space%alpha_base(rows%dest(row, ia)) + space%block_offset(gb, reached) &
                   + first - 1 - space%beta_offset(gb)
            gathered(:, column) = gathered(:, column) &
                                  + phase(row, ia)*ci(base + 1:base + width)
         end do
      end do
   end subroutine gather_piece

   subroutine scatter_piece(space, rows, phase, entry_phase, ia, ga, gb, width, entries, &
                            active, contracted, spill_start, sigma, spill, touched)
      !! The transpose of `gather_piece` over unordered pairs
      !!
      !! A beta excitation stays in the alpha string this thread owns; an alpha
      !! one leaves it, for the thread's buffer.
      type(ormas_space_t), intent(in) :: space
      type(spin_rows_t), intent(in) :: rows       !! Alpha
      real(dp), intent(in) :: phase(:, :)         !! Of `rows`
      real(dp), intent(in) :: entry_phase(:)      !! Of `entries`
      integer, intent(in) :: ia, ga, gb, width
      type(run_entries_t), intent(in) :: entries
      type(active_pairs_t), intent(in) :: active
      real(dp), intent(in) :: contracted(width, active%n)
      integer, intent(in) :: spill_start(:)
         !! Per alpha class, what turns a string into a column of `spill`
      real(dp), intent(inout) :: sigma(:)
      real(dp), intent(inout) :: spill(:, :)
      logical, intent(inout) :: touched(:)   !! Columns of `spill` written to

      integer :: n, slot, row, reached, column, e
      integer(int64) :: base

      base = space%alpha_base(ia)
      do n = 1, entries%n_pairs
         column = active%slot(entries%pair(n))
         ! Nor does a source, for the same reason.
         !$omp simd
         do e = entries%first(n), entries%last(n)
            sigma(base + entries%column(e)) = sigma(base + entries%column(e)) &
                                              + entry_phase(e)*contracted(entries%place(e), column)
         end do
      end do
      do slot = 1, rows%n_reached(ga)
         reached = rows%reached(slot, ga)
         if (.not. space%compatible(gb, reached)) cycle
         do row = rows%first(slot, ga), rows%last(slot, ga)
            n = rows%dest(row, ia) + spill_start(reached)
            touched(n) = .true.
            column = active%slot(rows%pair(row, ia))
            spill(1:width, n) = spill(1:width, n) + phase(row, ia)*contracted(:, column)
         end do
      end do
   end subroutine scatter_piece

   pure subroutine weigh_transposes(first, width, ia, weight, piece)
      !! Keep of a piece on the diagonal what is not another's transpose
      !!
      !! `K` with `ia > ib` stands for its transpose too, and `ia = ib` is its
      !! own: it is scaled by `weight`, and `ia < ib` is dropped.
      integer, intent(in) :: first, width, ia
      real(dp), intent(in) :: weight
      real(dp), intent(inout) :: piece(:, :)

      integer :: diagonal, column

      diagonal = ia - first + 1
      if (diagonal > width) return
      do column = 1, size(piece, 2)
         piece(diagonal, column) = weight*piece(diagonal, column)
         piece(diagonal + 1:width, column) = 0.0_dp
      end do
   end subroutine weigh_transposes

   function ormas_team_size(space) result(n_threads)
      !! Threads a space of this size is worked by: one per
      !! `LEAST_PER_THREAD` determinants, up to what OpenMP offers
      type(ormas_space_t), intent(in) :: space
      integer :: n_threads

      n_threads = int(min(int(omp_get_max_threads(), int64), &
                          space%n_determinants/LEAST_PER_THREAD))
      n_threads = max(1, n_threads)
   end function ormas_team_size

   function ormas_workspace_bytes(space) result(bytes)
      !! What the excitation tables, a product and a build of the density
      !! matrices allocate beside vectors of the space, at the most
      !!
      !! Most of it is `spill`, a buffer for each thread.
      type(ormas_space_t), intent(in) :: space
      real(dp) :: bytes

      type(ormas_plan_t) :: runs
      real(dp) :: threads, longest, columns, strings, rows, n_sym, n_pairs, entries
      integer :: gb

      call cut_runs(space, runs)
      longest = real(maxval(runs%run_last - runs%run_first + 1), dp)
      threads = real(ormas_team_size(space), dp)
      columns = 0.0_dp
      do gb = 1, space%n_beta_classes
         columns = max(columns, real(sum(space%alpha_class_size, &
                                         mask=space%compatible(gb, :)), dp))
      end do
      strings = real(space%alpha_offset(space%n_alpha_classes + 1) + &
                     space%beta_offset(space%n_beta_classes + 1), dp)
      associate (n => space%n_active_orbitals)
         rows = real(max(space%n_alpha*(n - space%n_alpha + 1), &
                         space%n_beta*(n - space%n_beta + 1)), dp)
         n_sym = real(n*(n + 1)/2, dp)
         n_pairs = real(n*n, dp)
      end associate
      ! `run_entries_t` has two reals and five integers for each entry.
      entries = 36.0_dp*longest*rows
      ! `link_table_t` has four integers a row, `spin_rows_t` three and two reals.
      bytes = 44.0_dp*strings*rows + threads*(entries + max( &
                                              (8.0_dp*longest + 4.0_dp)*columns + &
                                              8.0_dp*(3.0_dp*longest*n_sym + n_sym**2), &
                                              8.0_dp*(2.0_dp*n_pairs**2 + 2.0_dp*longest*n_pairs)))
   end function ormas_workspace_bytes

   subroutine ormas_product(space, closure, plan, ci, sigma)
      !! `sigma = H c`, for a plan that is `usable`
      !!
      !! The BLAS is called from inside the threads and should be sequential.
      !!
      !! A vector exactly even or odd under exchanging the two spins' strings is worked
      !! over `ia >= ib` alone, and what the other half scatters added as the
      !! transpose.
      !!
      !! The work is dealt to threads in a fixed order, so a product is the same
      !! to the bit from run to run at one thread count. It is not between
      !! thread counts: which contributions meet first in a thread's buffer
      !! depends on how many threads there are.
      type(ormas_space_t), intent(in) :: space
      type(ormas_closure_t), intent(in) :: closure
      type(ormas_plan_t), intent(in) :: plan
      real(dp), intent(in) :: ci(:)       !! (n_determinants)
      real(dp), intent(out) :: sigma(:)   !! (n_determinants)

      type(run_entries_t) :: entries
      type(active_pairs_t) :: active
      real(dp), allocatable, target :: gathered_room(:), contracted_room(:), tensor_room(:)
      real(dp), allocatable, target :: turned_room(:)
      real(dp), pointer, contiguous :: gathered(:, :), contracted(:, :), tensor(:, :)
      real(dp), pointer, contiguous :: turned(:, :)
      real(dp), allocatable :: spill(:, :, :)
      logical, allocatable :: touched(:, :)
      integer, allocatable :: spill_start(:, :), spill_columns(:)
      integer :: n_sym, longest, n_threads, thread, parity
      integer :: run, first, width, ia, ga, gb, n, m, k, column
      integer(int64) :: base, d
      logical :: halved, changed, with_anti

      n_sym = size(plan%symmetric, 1)
      longest = maxval(plan%run_last - plan%run_first + 1)
      parity = 0
      if (plan%same_strings) parity = ormas_exchange_parity(space, ci)
      halved = parity /= 0
      with_anti = allocated(plan%antisymmetric)
      n_threads = ormas_team_size(space)

      ! Where each alpha class sits in a thread's buffer, beside each beta
      ! class: only what the space holds is scattered to.
      allocate (spill_start(space%n_alpha_classes, space%n_beta_classes), source=0)
      allocate (spill_columns(space%n_beta_classes), source=0)
      do gb = 1, space%n_beta_classes
         do ga = 1, space%n_alpha_classes
            if (.not. space%compatible(gb, ga)) cycle
            spill_start(ga, gb) = spill_columns(gb) - int(space%alpha_offset(ga))
            spill_columns(gb) = spill_columns(gb) + int(space%alpha_class_size(ga))
         end do
      end do
      allocate (spill(longest, maxval(spill_columns), n_threads))
      allocate (touched(maxval(spill_columns), n_threads))

      !$omp parallel default(shared) num_threads(n_threads) &
      !$omp   private(thread, run, first, width, ia, ga, gb, n, m, k, column, base, d) &
      !$omp   private(entries, active, changed, gathered, contracted, tensor) &
      !$omp   private(gathered_room, contracted_room, tensor_room, turned, turned_room)
      thread = omp_get_thread_num() + 1
      call allocate_entries(plan, entries)
      call allocate_active(n_sym, active)
      allocate (gathered_room(longest*n_sym), contracted_room(longest*n_sym))
      allocate (tensor_room(n_sym*n_sym))
      if (with_anti) allocate (turned_room(longest*n_sym))
      ! The team may be smaller than the count these were sized for.
      !$omp do schedule(static)
      do k = 1, n_threads
         spill(:, :, k) = 0.0_dp
         touched(:, k) = .false.
      end do
      !$omp end do
      !$omp do schedule(static)
      do d = 1_int64, size(sigma, kind=int64)
         sigma(d) = 0.0_dp
      end do
      !$omp end do

      do run = 1, plan%n_runs
         gb = plan%run_class(run)
         first = plan%run_first(run)
         width = plan%run_last(run) - first + 1

         !$omp do schedule(static, STRING_CHUNK)
         do ia = merge(first, 1, halved), plan%alpha%n_strings
            ga = space%alpha_string_class(ia)
            if (.not. closure%present(gb, ga)) cycle
            if (entries%run /= run .or. entries%alpha_class /= ga) then
               call collect_entries(space, plan%beta, plan%beta%pair, plan, run, ga, &
                                    n_sym, entries)
            end if
            call find_active(space, plan%alpha, plan%alpha%pair, ia, ga, gb, entries, &
                             active, changed)
            if (active%n == 0) cycle
            tensor(1:active%n, 1:active%n) => tensor_room(1:active%n*active%n)
            gathered(1:width, 1:active%n) => gathered_room(1:width*active%n)
            contracted(1:width, 1:active%n) => contracted_room(1:width*active%n)
            if (changed) then
               do m = 1, active%n
                  do n = 1, active%n
                     tensor(n, m) = plan%symmetric(active%list(n), active%list(m))
                  end do
               end do
            end if

            call gather_piece(space, plan%alpha, plan%alpha%pair, plan%alpha%phase, &
                              entries%phase, ia, ga, gb, first, width, entries, active, &
                              ci, gathered)
            if (halved) call weigh_transposes(first, width, ia, 0.5_dp, gathered)
            call pic_gemm(gathered, tensor, contracted)
            call scatter_piece(space, plan%alpha, plan%alpha%phase, entries%phase, ia, &
                               ga, gb, width, entries, active, contracted, &
                               spill_start(:, gb), sigma, spill(:, :, thread), &
                               touched(:, thread))
            if (.not. with_anti) cycle

            turned(1:width, 1:active%n) => turned_room(1:width*active%n)
            call gather_piece(space, plan%alpha, plan%alpha%pair, plan%alpha%turned, &
                              entries%turned, ia, ga, gb, first, width, entries, active, &
                              ci, turned)
            if (halved) call weigh_transposes(first, width, ia, 0.5_dp, turned)
            ! `E_pq - E_qp` is minus its own adjoint.
            do n = 1, active%n
               turned(:, n) = -plan%antisymmetric(active%list(n))*turned(:, n)
            end do
            call scatter_piece(space, plan%alpha, plan%alpha%turned, entries%turned, ia, &
                               ga, gb, width, entries, active, turned, &
                               spill_start(:, gb), sigma, spill(:, :, thread), &
                               touched(:, thread))
         end do
         !$omp end do

         !$omp do schedule(static)
         do ia = 1, plan%alpha%n_strings
            ga = space%alpha_string_class(ia)
            if (.not. space%compatible(gb, ga)) cycle
            column = ia + spill_start(ga, gb)
            base = space%alpha_base(ia) + space%block_offset(gb, ga) &
                   + first - 1 - space%beta_offset(gb)
            do k = 1, n_threads
               if (.not. touched(column, k)) cycle
               sigma(base + 1:base + width) = sigma(base + 1:base + width) &
                                              + spill(1:width, column, k)
               spill(1:width, column, k) = 0.0_dp
               touched(column, k) = .false.
            end do
         end do
         !$omp end do
      end do
      !$omp end parallel

      if (halved) call add_transpose(space, real(parity, dp), sigma)
   end subroutine ormas_product

   subroutine ormas_pair_products(space, closure, plan, ci, dm1, products, other)
      !! `<c|E_pq|c>` and `sum_K <K|E_pq|c> <K|E_rs|c>` over the closure
      !!
      !! With `other`, what both have beside a second vector: `<c|E_pq|x> +
      !! <x|E_pq|c>`, and the same of the products.
      !!
      !! The products `ormas_density_matrices` makes its two-particle matrix of,
      !! over ordered pairs. Threaded, halved and reproducible as
      !! `ormas_product` is.
      type(ormas_space_t), intent(in) :: space
      type(ormas_closure_t), intent(in) :: closure
      type(ormas_plan_t), intent(in) :: plan
      real(dp), intent(in) :: ci(:)
      real(dp), intent(out) :: dm1(:, :)        !! (norb, norb)
      real(dp), intent(out) :: products(:, :)   !! (norb^2, norb^2), `p + (q-1)norb`
      real(dp), intent(in), optional :: other(:)   !! (n_determinants), `x`

      type(run_entries_t) :: entries
      type(active_pairs_t) :: active
      real(dp), allocatable, target :: gathered_room(:), block_room(:), other_room(:)
      real(dp), pointer, contiguous :: gathered(:, :), block_of(:, :), second(:, :)
      real(dp), allocatable :: summed(:, :, :), traced(:, :)
      integer :: norb, n_pairs, longest, n_threads, thread, parity
      integer :: run, first, width, ia, ga, gb, n, m, k, last
      integer(int64) :: base
      real(dp) :: scale
      logical :: halved, changed

      norb = space%n_active_orbitals
      n_pairs = norb*norb
      longest = maxval(plan%run_last - plan%run_first + 1)
      parity = 0
      if (plan%same_strings) parity = ormas_exchange_parity(space, ci)
      if (parity /= 0 .and. present(other)) then
         if (ormas_exchange_parity(space, other) /= parity) parity = 0
      end if
      halved = parity /= 0
      n_threads = ormas_team_size(space)
      allocate (summed(n_pairs, n_pairs, n_threads), traced(n_pairs, n_threads))

      !$omp parallel default(shared) num_threads(n_threads) &
      !$omp   private(thread, run, first, width, ia, ga, gb, n, m, k, last, base) &
      !$omp   private(entries, active, changed, gathered, block_of) &
      !$omp   private(gathered_room, block_room, other_room, second)
      thread = omp_get_thread_num() + 1
      call allocate_entries(plan, entries)
      call allocate_active(n_pairs, active)
      allocate (gathered_room(longest*n_pairs), block_room(n_pairs*n_pairs))
      if (present(other)) allocate (other_room(longest*n_pairs))
      !$omp do schedule(static)
      do k = 1, n_threads
         summed(:, :, k) = 0.0_dp
         traced(:, k) = 0.0_dp
      end do
      !$omp end do

      do run = 1, plan%n_runs
         gb = plan%run_class(run)
         first = plan%run_first(run)
         width = plan%run_last(run) - first + 1

         !$omp do schedule(static, STRING_CHUNK)
         do ia = merge(first, 1, halved), plan%alpha%n_strings
            ga = space%alpha_string_class(ia)
            if (.not. closure%present(gb, ga)) cycle
            if (entries%run /= run .or. entries%alpha_class /= ga) then
               call collect_entries(space, plan%beta, plan%beta%ordered, plan, run, ga, &
                                    n_pairs, entries)
            end if
            call find_active(space, plan%alpha, plan%alpha%ordered, ia, ga, gb, entries, &
                             active, changed)
            if (active%n == 0) cycle
            gathered(1:width, 1:active%n) => gathered_room(1:width*active%n)
            block_of(1:active%n, 1:active%n) => block_room(1:active%n*active%n)
            call gather_piece(space, plan%alpha, plan%alpha%ordered, plan%alpha%phase, &
                              entries%phase, ia, ga, gb, first, width, entries, active, &
                              ci, gathered)
            if (present(other)) then
               second(1:width, 1:active%n) => other_room(1:width*active%n)
               call gather_piece(space, plan%alpha, plan%alpha%ordered, plan%alpha%phase, &
                                 entries%phase, ia, ga, gb, first, width, entries, active, &
                                 other, second)
            end if

            if (space%compatible(gb, ga)) then
               base = space%alpha_base(ia) + space%block_offset(gb, ga) &
                      + first - 1 - space%beta_offset(gb)
               last = width
               if (halved) last = min(width, ia - first + 1)
               if (present(other)) then
                  call trace_pairs(active, gathered, other(base + 1:base + width), last, &
                                   halved .and. last == ia - first + 1, traced(:, thread))
                  call trace_pairs(active, second, ci(base + 1:base + width), last, &
                                   halved .and. last == ia - first + 1, traced(:, thread))
               else
                  call trace_pairs(active, gathered, ci(base + 1:base + width), last, &
                                   halved .and. last == ia - first + 1, traced(:, thread))
               end if
            end if

            if (halved) call weigh_transposes(first, width, ia, sqrt(0.5_dp), gathered)
            if (present(other)) then
               if (halved) call weigh_transposes(first, width, ia, sqrt(0.5_dp), second)
               call pic_gemm(gathered, second, block_of, transa="T")
            else
               call pic_gemm(gathered, gathered, block_of, transa="T")
            end if
            do m = 1, active%n
               do n = 1, active%n
                  summed(active%list(n), active%list(m), thread) = &
                     summed(active%list(n), active%list(m), thread) + block_of(n, m)
               end do
            end do
         end do
         !$omp end do nowait
      end do
      !$omp end parallel

      scale = merge(2.0_dp, 1.0_dp, halved)
      products = 0.0_dp
      dm1 = 0.0_dp
      do k = 1, n_threads
         products = products + scale*summed(:, :, k)
         dm1 = dm1 + scale*reshape(traced(:, k), [norb, norb])
      end do
      if (present(other)) products = products + transpose(products)
   end subroutine ormas_pair_products

   pure subroutine trace_pairs(active, gathered, row, last, on_diagonal, traced)
      !! Add `<row|E_pq|c>` over one piece to the traces of its pairs
      type(active_pairs_t), intent(in) :: active
      real(dp), intent(in) :: gathered(:, :)   !! (width, active%n), of `c`
      real(dp), intent(in) :: row(:)           !! (width)
      integer, intent(in) :: last              !! Places taken
      logical, intent(in) :: on_diagonal
         !! The last of them is its own transpose, and counts half
      real(dp), intent(inout) :: traced(:)     !! (n_pairs)

      integer :: n, m

      do n = 1, active%n
         m = active%list(n)
         traced(m) = traced(m) + dot_product(gathered(1:last, n), row(1:last))
         if (on_diagonal) traced(m) = traced(m) - 0.5_dp*gathered(last, n)*row(last)
      end do
   end subroutine trace_pairs

   subroutine ormas_one_electron(space, alpha_table, beta_table, matrix, ci, image)
      !! `sum_pq m_pq E_pq c`, what of it lies in the space
      type(ormas_space_t), intent(in) :: space
      type(link_table_t), intent(in) :: alpha_table, beta_table   !! From `build_ormas_links`
      real(dp), intent(in) :: matrix(:, :)   !! (norb, norb), of any symmetry
      real(dp), intent(in) :: ci(:)          !! (n_determinants)
      real(dp), intent(out) :: image(:)      !! (n_determinants)

      real(dp) :: weight
      integer(int64) :: to, from, beta_from, width
      integer :: ia, ja, ib, jb, ga, ha, gb, hb, row

      !$omp parallel do default(shared) schedule(dynamic, STRING_CHUNK) &
      !$omp   num_threads(ormas_team_size(space)) &
      !$omp   private(ia, ja, ib, jb, ga, ha, gb, hb, row, weight, to, from, beta_from, width)
      do ia = 1, alpha_table%n_strings
         ga = space%alpha_string_class(ia)
         to = space%alpha_base(ia)
         image(to + 1:to + space%row_length(ga)) = 0.0_dp
         ! `<I|E_pq|J>` is `<J|E_qp|I>`: a row of `I` read backwards.
         do row = 1, alpha_table%n_rows
            ja = alpha_table%dest(row, ia)
            if (ja == 0) cycle
            weight = matrix(alpha_table%des(row, ia), alpha_table%cre(row, ia))* &
                     real(alpha_table%phase(row, ia), dp)
            if (abs(weight) <= 0.0_dp) cycle
            ha = space%alpha_string_class(ja)
            from = space%alpha_base(ja)
            do gb = 1, space%n_beta_classes
               if (.not. (space%compatible(gb, ga) .and. space%compatible(gb, ha))) cycle
               width = space%beta_class_size(gb)
               image(to + space%block_offset(gb, ga) + 1: &
                     to + space%block_offset(gb, ga) + width) = &
                  image(to + space%block_offset(gb, ga) + 1: &
                        to + space%block_offset(gb, ga) + width) &
                  + weight*ci(from + space%block_offset(gb, ha) + 1: &
                              from + space%block_offset(gb, ha) + width)
            end do
         end do
         do ib = 1, beta_table%n_strings
            gb = space%beta_string_class(ib)
            if (.not. space%compatible(gb, ga)) cycle
            from = to + space%block_offset(gb, ga) + ib - space%beta_offset(gb)
            do row = 1, beta_table%n_rows
               jb = beta_table%dest(row, ib)
               if (jb == 0) cycle
               hb = space%beta_string_class(jb)
               if (.not. space%compatible(hb, ga)) cycle
               beta_from = to + space%block_offset(hb, ga) + jb - space%beta_offset(hb)
               image(from) = image(from) + real(beta_table%phase(row, ib), dp)* &
                             matrix(beta_table%des(row, ib), beta_table%cre(row, ib))*ci(beta_from)
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine ormas_one_electron

   subroutine ormas_one_electron_overlaps(space, alpha_table, beta_table, left, right, overlaps)
      !! `<l|E_pq|r>` for every orbital pair
      type(ormas_space_t), intent(in) :: space
      type(link_table_t), intent(in) :: alpha_table, beta_table   !! From `build_ormas_links`
      real(dp), intent(in) :: left(:), right(:)   !! (n_determinants)
      real(dp), intent(out) :: overlaps(:, :)     !! (norb, norb)

      real(dp), allocatable :: of_string(:, :, :)
      real(dp) :: summed
      integer(int64) :: to, from, beta_from, width
      integer :: ia, ja, ib, jb, ga, ha, gb, hb, row, p, q, norb, group, n_groups

      norb = space%n_active_orbitals
      n_groups = min(OVERLAP_GROUPS, alpha_table%n_strings)
      allocate (of_string(norb, norb, n_groups))
      !$omp parallel do default(shared) schedule(dynamic) &
      !$omp   num_threads(ormas_team_size(space)) &
      !$omp   private(group, ia, ja, ib, jb, ga, ha, gb, hb, row, p, q, summed, to, from) &
      !$omp   private(beta_from, width)
      do group = 1, n_groups
         of_string(:, :, group) = 0.0_dp
         ! Added up in the same pieces whatever the thread count.
         do ia = group, alpha_table%n_strings, n_groups
            ga = space%alpha_string_class(ia)
            to = space%alpha_base(ia)
            do row = 1, alpha_table%n_rows
               ja = alpha_table%dest(row, ia)
               if (ja == 0) cycle
               ha = space%alpha_string_class(ja)
               from = space%alpha_base(ja)
               summed = 0.0_dp
               do gb = 1, space%n_beta_classes
                  if (.not. (space%compatible(gb, ga) .and. space%compatible(gb, ha))) cycle
                  width = space%beta_class_size(gb)
                  summed = summed + dot_product( &
                           left(to + space%block_offset(gb, ga) + 1: &
                                to + space%block_offset(gb, ga) + width), &
                           right(from + space%block_offset(gb, ha) + 1: &
                                 from + space%block_offset(gb, ha) + width))
               end do
               p = alpha_table%des(row, ia)
               q = alpha_table%cre(row, ia)
               of_string(p, q, group) = of_string(p, q, group) &
                                        + real(alpha_table%phase(row, ia), dp)*summed
            end do
            do ib = 1, beta_table%n_strings
               gb = space%beta_string_class(ib)
               if (.not. space%compatible(gb, ga)) cycle
               from = to + space%block_offset(gb, ga) + ib - space%beta_offset(gb)
               do row = 1, beta_table%n_rows
                  jb = beta_table%dest(row, ib)
                  if (jb == 0) cycle
                  hb = space%beta_string_class(jb)
                  if (.not. space%compatible(hb, ga)) cycle
                  beta_from = to + space%block_offset(hb, ga) + jb - space%beta_offset(hb)
                  p = beta_table%des(row, ib)
                  q = beta_table%cre(row, ib)
                  of_string(p, q, group) = of_string(p, q, group) + &
                                           real(beta_table%phase(row, ib), dp)* &
                                           left(from)*right(beta_from)
               end do
            end do
         end do
      end do
      !$omp end parallel do
      overlaps = 0.0_dp
      do group = 1, n_groups
         overlaps = overlaps + of_string(:, :, group)
      end do
   end subroutine ormas_one_electron_overlaps

   function ormas_exchange_parity(space, vector) result(parity)
      !! Whether a vector is even or odd under exchanging the two spins' strings
      !!
      !! +1 for `c(ia,ib) = c(ib,ia)`, -1 for `c(ia,ib) = -c(ib,ia)`, both to the
      !! bit, and 0 for neither and for a vector of zeros. Only for a space with
      !! as many alpha as beta electrons.
      ! No tolerance. Half of a vector that is even to rounding is another
      ! vector, and `H` times that one is not the image of the vector the
      ! Davidson keeps: its residual then has a floor no correction lowers, of
      ! the energy times what was dropped. A drop of 1e-12 stopped solves at a
      ! tolerance of 1e-11. Whoever wants the half has to project first.
      type(ormas_space_t), intent(in) :: space
      real(dp), intent(in) :: vector(:)
      integer :: parity

      real(dp) :: largest, even_miss, odd_miss, left, right
      integer(int64) :: at, across
      integer :: ga, gb, a0, b0, a, b, first_a, last_a, first_b, last_b

      parity = 0
      largest = 0.0_dp
      even_miss = 0.0_dp
      odd_miss = 0.0_dp
      !$omp parallel default(shared) num_threads(ormas_team_size(space)) &
      !$omp   private(ga, gb, a0, b0, a, b, at, across, left, right) &
      !$omp   private(first_a, last_a, first_b, last_b) &
      !$omp   reduction(max: largest, even_miss, odd_miss)
      do ga = 1, space%n_alpha_classes
         do gb = 1, ga
            if (.not. space%compatible(gb, ga)) cycle
            first_a = int(space%alpha_offset(ga)) + 1
            last_a = int(space%alpha_offset(ga + 1))
            first_b = int(space%beta_offset(gb)) + 1
            last_b = int(space%beta_offset(gb + 1))
            !$omp do schedule(dynamic)
            do a0 = first_a, last_a, TILE
               do b0 = first_b, min(last_b, a0 + TILE - 1), TILE
                  do a = a0, min(a0 + TILE - 1, last_a)
                     at = space%alpha_base(a) + space%block_offset(gb, ga) - first_b + 1
                     across = space%block_offset(ga, gb) + a - first_a + 1
                     do b = b0, min(b0 + TILE - 1, last_b, a)
                        left = vector(at + b)
                        right = vector(across + space%alpha_base(b))
                        largest = max(largest, abs(left), abs(right))
                        even_miss = max(even_miss, abs(left - right))
                        odd_miss = max(odd_miss, abs(left + right))
                     end do
                  end do
               end do
            end do
            !$omp end do nowait
         end do
      end do
      !$omp end parallel

      if (largest <= 0.0_dp) return
      if (even_miss <= 0.0_dp) then
         parity = 1
      else if (odd_miss <= 0.0_dp) then
         parity = -1
      end if
   end function ormas_exchange_parity

   subroutine average_exchange(space, vector)
      !! `v(ia,ib) -> (v(ia,ib) + v(ib,ia))/2`, exactly even afterwards
      !!
      !! Only for a space with as many alpha as beta electrons.
      type(ormas_space_t), intent(in) :: space
      real(dp), intent(inout) :: vector(:)

      integer(int64) :: i

      call add_transpose(space, 1.0_dp, vector)
      !$omp parallel do default(shared) num_threads(ormas_team_size(space)) &
      !$omp   schedule(static) private(i)
      do i = 1_int64, size(vector, kind=int64)
         vector(i) = 0.5_dp*vector(i)
      end do
      !$omp end parallel do
   end subroutine average_exchange

   subroutine add_transpose(space, sign_of, vector)
      !! `v(ia,ib) -> v(ia,ib) + sign_of v(ib,ia)`
      type(ormas_space_t), intent(in) :: space
      real(dp), intent(in) :: sign_of   !! Plus or minus one
      real(dp), intent(inout) :: vector(:)

      real(dp) :: summed
      integer(int64) :: at, across
      integer :: ga, gb, a0, b0, a, b, first_a, last_a, first_b, last_b

      ! Each pair of elements belongs to one tile, so to one thread.
      !$omp parallel default(shared) num_threads(ormas_team_size(space)) &
      !$omp   private(ga, gb, a0, b0, a, b, at, across, summed) &
      !$omp   private(first_a, last_a, first_b, last_b)
      do ga = 1, space%n_alpha_classes
         do gb = 1, ga
            if (.not. space%compatible(gb, ga)) cycle
            first_a = int(space%alpha_offset(ga)) + 1
            last_a = int(space%alpha_offset(ga + 1))
            first_b = int(space%beta_offset(gb)) + 1
            last_b = int(space%beta_offset(gb + 1))
            !$omp do schedule(dynamic)
            do a0 = first_a, last_a, TILE
               do b0 = first_b, min(last_b, a0 + TILE - 1), TILE
                  do a = a0, min(a0 + TILE - 1, last_a)
                     at = space%alpha_base(a) + space%block_offset(gb, ga) - first_b + 1
                     across = space%block_offset(ga, gb) + a - first_a + 1
                     do b = b0, min(b0 + TILE - 1, last_b, a)
                        summed = vector(at + b) + sign_of*vector(across + space%alpha_base(b))
                        vector(at + b) = summed
                        vector(across + space%alpha_base(b)) = sign_of*summed
                     end do
                  end do
               end do
            end do
            !$omp end do nowait
         end do
      end do
      !$omp end parallel
   end subroutine add_transpose

end module mqc_ormas_product
