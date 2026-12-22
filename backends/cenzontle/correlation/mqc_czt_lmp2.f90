!! The local MP2 amplitude equations, iterated over pairs
module mqc_czt_lmp2
   !! Closed-shell MP2 in localised occupied orbitals, each pair with a virtual
   !! space of its own.
   !!
   !! With localised orbitals the occupied Fock matrix is not diagonal, so the
   !! pairs are coupled and the amplitudes solve
   !!
   !!     R_ij = K_ij + (e_a + e_b - f_ii - f_jj) T_ij
   !!            - sum_{k/=i} f_ik S_ij,kj T_kj S_kj,ij
   !!            - sum_{k/=j} f_kj S_ij,ik T_ik S_ik,ij  =  0
   !!
   !! in the pair's own orthonormal virtuals, `S_ij,kl` being the overlap
   !! between two pairs' virtuals. Leaving the sums out, the "semicanonical"
   !! approximation, is worth tens of millihartree and is only a first guess.
   !!
   !! The spin components are taken in their Hylleraas form,
   !!
   !!     E_OS = sum <K + R | T>,   E_SS = sum <K + R | T - T^t>
   !!
   !! which is each component's own energy at convergence and in error only to
   !! second order in the residual before it: the operator acting on `T`
   !! commutes with the transposition.
   use pic_types, only: dp, int64
   use pic_blas_interfaces, only: pic_gemm
   use pic_logger, only: logger => global_logger
   use pic_io, only: to_char
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_diis, only: diis_state_t
   use mqc_memory, only: memory_budget
   use mqc_program_limits, only: MAX_LINE_LENGTH
   implicit none
   private

   public :: local_pair_t
   public :: lmp2_controls_t
   public :: lmp2_result_t
   public :: solve_lmp2

   integer, parameter :: DIIS_VECTORS = 6
   real(dp), parameter :: OVERLAP_BUDGET_SHARE = 0.5_dp
      !! Fraction of the memory available that the stored overlaps between
      !! pairs may take; past it they are rebuilt every iteration.
   real(dp), parameter :: OVERLAP_BUDGET_BLIND = 2.0e9_dp
      !! The same budget, bytes, on a machine that does not report its memory

   type :: local_pair_t
      !! One pair of localised occupied orbitals and the virtuals kept for it
      integer :: i = 0   !! First orbital, 1-based among the correlated; `i >= j`
      integer :: j = 0
      integer :: n_virtual = 0   !! Virtual functions kept; zero is allowed
      integer, allocatable :: domain(:)   !! PAO indices its virtuals are written in
      real(dp), allocatable :: x(:, :)
         !! (size(domain), n_virtual), the virtuals over the domain's PAOs
      real(dp), allocatable :: eps(:)     !! (n_virtual), hartree
      real(dp), allocatable :: k(:, :)
         !! (n_virtual, n_virtual), `(ia|jb)` with `a` first
      real(dp), allocatable :: t(:, :)
         !! (n_virtual, n_virtual), amplitudes with `i`'s virtual first. In:
         !! the starting guess. Out: the solution.
   end type local_pair_t

   type :: lmp2_controls_t
      !! How the amplitude equations are solved
      real(dp) :: fock_threshold = 0.0_dp
         !! Couplings through occupied Fock elements at or below this are left out
      real(dp) :: tolerance = 1.0e-7_dp
         !! Largest residual element at convergence, hartree
      integer :: max_iter = 50
      logical :: verbose = .false.
   end type lmp2_controls_t

   type :: lmp2_result_t
      !! What the iterations leave besides the amplitudes
      real(dp) :: opposite_spin = 0.0_dp
      real(dp) :: same_spin = 0.0_dp
      integer :: iterations = 0
      real(dp) :: residual = 0.0_dp   !! Largest element when it stopped
      integer :: n_couplings = 0      !! Pair-to-pair overlaps used
      logical :: overlaps_stored = .true.
   end type lmp2_result_t

   type :: coupling_t
      !! Two pairs sharing an orbital, `lower < upper` by pair index
      integer :: upper = 0
      integer :: lower = 0
      real(dp), allocatable :: s(:, :)
         !! (n_virtual of `lower`, n_virtual of `upper`)
   end type coupling_t

   type :: term_t
      !! One term of one pair's residual
      integer :: coupling = 0      !! Which overlap it goes through
      integer :: source = 0        !! The pair whose amplitudes enter
      real(dp) :: factor = 0.0_dp  !! The occupied Fock element, hartree
      logical :: transposed = .false.
         !! The source stores its amplitudes with the two orbitals the other way
   end type term_t

contains

   subroutine solve_lmp2(pairs, fock_occ, pao_overlap, controls, result, error)
      !! Iterate the pair amplitudes to convergence
      type(local_pair_t), intent(inout) :: pairs(:)
      real(dp), intent(in) :: fock_occ(:, :)      !! (n_occ, n_occ), localised, hartree
      real(dp), intent(in) :: pao_overlap(:, :)   !! (nao, nao), between PAOs
      type(lmp2_controls_t), intent(in) :: controls
      type(lmp2_result_t), intent(out) :: result
      type(error_t), intent(inout) :: error

      type(coupling_t), allocatable :: couplings(:)
      type(term_t), allocatable :: terms(:)
      integer, allocatable :: first_term(:), offset(:)
      real(dp), allocatable :: t_flat(:), r_flat(:)
      type(diis_state_t) :: diis
      real(dp) :: e_os, e_ss, e_last, largest
      character(len=MAX_LINE_LENGTH) :: line
      integer :: iter, p, n_flat
      integer(int64) :: n_amplitudes
      logical :: ok

      if (size(pairs) == 0) then
         call error%set(ERROR_VALIDATION, "local MP2: there are no pairs to correlate")
         return
      end if

      ! The amplitudes travel as one vector, whose length and offsets are
      ! default integers here and in DIIS.
      n_amplitudes = sum(int(pairs%n_virtual, int64)**2)
      if (n_amplitudes > int(huge(n_flat), int64)) then
         call error%set(ERROR_VALIDATION, "local MP2: "//to_char(n_amplitudes)// &
                        " amplitudes are more than one vector can index. Raise "// &
                        "keywords.correlation.local.pno_threshold, or use 'ri-mp2'.")
         return
      end if

      allocate (offset(size(pairs) + 1))
      offset(1) = 0
      do p = 1, size(pairs)
         offset(p + 1) = offset(p) + pairs(p)%n_virtual**2
      end do
      n_flat = offset(size(pairs) + 1)
      ! Every pair may have been truncated to nothing; there is then no
      ! equation, and the energy is what the truncation correction holds.
      if (n_flat == 0) return

      call list_couplings(pairs, fock_occ, controls%fock_threshold, couplings, terms, first_term)
      result%n_couplings = size(couplings)
      result%overlaps_stored = overlaps_fit(pairs, couplings)
      if (result%overlaps_stored) call build_overlaps(pairs, pao_overlap, couplings)

      allocate (t_flat(n_flat), r_flat(n_flat))
      call diis%init(DIIS_VECTORS, n_flat, n_flat)
      e_last = 0.0_dp
      if (controls%verbose) call logger%info("    iter        E(pairs)              dE        residual")
      do iter = 1, controls%max_iter
         call residuals(pairs, fock_occ, pao_overlap, couplings, terms, first_term, offset, &
                        r_flat, e_os, e_ss)
         largest = maxval(abs(r_flat))
         result%iterations = iter
         if (controls%verbose) then
            write (line, "(4x,i4,f20.12,2es14.3)") iter, e_os + e_ss, e_os + e_ss - e_last, largest
            call logger%info(trim(line))
         end if
         e_last = e_os + e_ss
         if (largest <= controls%tolerance) exit

         call update(pairs, fock_occ, offset, r_flat, t_flat)
         call diis%push(t_flat, r_flat)
         call diis%extrapolate(t_flat, ok)
         do p = 1, size(pairs)
            associate (n => pairs(p)%n_virtual)
               pairs(p)%t = reshape(t_flat(offset(p) + 1:offset(p + 1)), [n, n])
            end associate
         end do
      end do
      call diis%destroy()

      result%opposite_spin = e_os
      result%same_spin = e_ss
      result%residual = largest
      if (largest > controls%tolerance) then
         write (line, "(a,i0,a,es9.2,a,es9.2)") "local MP2: the amplitudes did not converge in ", &
            controls%max_iter, " iterations (largest residual ", largest, ", wanted ", &
            controls%tolerance
         call error%set(ERROR_VALIDATION, trim(line)//"). Raise "// &
                        "keywords.correlation.local.max_iter or its tolerance.")
      end if
   end subroutine solve_lmp2

   subroutine list_couplings(pairs, fock_occ, threshold, couplings, terms, first_term)
      !! Which pairs enter which residual, and through which overlap
      type(local_pair_t), intent(in) :: pairs(:)
      real(dp), intent(in) :: fock_occ(:, :)
      real(dp), intent(in) :: threshold
      type(coupling_t), allocatable, intent(out) :: couplings(:)
      type(term_t), allocatable, intent(out) :: terms(:)
      integer, allocatable, intent(out) :: first_term(:)
         !! (n_pairs + 1); pair `p` owns `terms(first_term(p):first_term(p+1)-1)`

      integer, allocatable :: index_of(:, :), found_upper(:), found_lower(:), slot(:)
      integer :: n_occ, n_pairs, p, k, n_terms, n_coup, pass

      n_occ = size(fock_occ, 1)
      n_pairs = size(pairs)
      allocate (index_of(n_occ, n_occ), source=0)
      do p = 1, n_pairs
         index_of(pairs(p)%i, pairs(p)%j) = p
         index_of(pairs(p)%j, pairs(p)%i) = p
      end do

      allocate (first_term(n_pairs + 1))
      do pass = 1, 2
         n_terms = 0
         do p = 1, n_pairs
            first_term(p) = n_terms + 1
            if (pairs(p)%n_virtual == 0) cycle
            associate (i => pairs(p)%i, j => pairs(p)%j)
               do k = 1, n_occ
                  ! The amplitudes of (k, j) are stored with the larger index
                  ! first, so `k < j` reads them transposed; and (i, k) likewise.
                  if (k /= i) call add_term(i, k, index_of(k, j), k < j)
                  if (k /= j) call add_term(k, j, index_of(i, k), i < k)
               end do
            end associate
         end do
         first_term(n_pairs + 1) = n_terms + 1
         if (pass == 1) allocate (terms(n_terms))
      end do

      ! A term of `p` through `q` is matched by one of `q` through `p` with the
      ! same overlap transposed, so each unordered pair of pairs is held once.
      allocate (found_upper(n_terms), found_lower(n_terms), slot(n_pairs))
      n_coup = 0
      slot = 0
      do p = 1, n_pairs
         do k = first_term(p), first_term(p + 1) - 1
            associate (q => terms(k)%source)
               if (q > p) cycle
               if (slot(q) == 0) then
                  n_coup = n_coup + 1
                  found_upper(n_coup) = p
                  found_lower(n_coup) = q
                  slot(q) = n_coup
               end if
               terms(k)%coupling = slot(q)
            end associate
         end do
         do k = first_term(p), first_term(p + 1) - 1
            if (terms(k)%source < p) slot(terms(k)%source) = 0
         end do
      end do
      allocate (couplings(n_coup))
      do k = 1, n_coup
         couplings(k)%upper = found_upper(k)
         couplings(k)%lower = found_lower(k)
      end do
      call match_upper_terms(couplings, terms, first_term)

   contains

      subroutine add_term(a, b, source, transposed)
         !! Record `f_ab` times the amplitudes of pair `source`, when both exist
         integer, intent(in) :: a, b, source
         logical, intent(in) :: transposed

         if (source == 0) return
         if (abs(fock_occ(a, b)) <= threshold) return
         if (pairs(source)%n_virtual == 0) return
         n_terms = n_terms + 1
         if (pass == 1) return
         terms(n_terms)%source = source
         terms(n_terms)%factor = fock_occ(a, b)
         terms(n_terms)%transposed = transposed
      end subroutine add_term

   end subroutine list_couplings

   subroutine match_upper_terms(couplings, terms, first_term)
      !! Give the terms whose source is the later pair their overlap's index
      type(coupling_t), intent(in) :: couplings(:)
      type(term_t), intent(inout) :: terms(:)
      integer, intent(in) :: first_term(:)

      integer :: c, k

      do c = 1, size(couplings)
         do k = first_term(couplings(c)%lower), first_term(couplings(c)%lower + 1) - 1
            if (terms(k)%source == couplings(c)%upper) terms(k)%coupling = c
         end do
      end do
   end subroutine match_upper_terms

   function overlaps_fit(pairs, couplings) result(fit)
      !! Whether every pair-to-pair overlap fits in this process's share of memory
      type(local_pair_t), intent(in) :: pairs(:)
      type(coupling_t), intent(in) :: couplings(:)
      logical :: fit

      real(dp) :: bytes
      integer :: c

      bytes = 0.0_dp
      do c = 1, size(couplings)
         bytes = bytes + 8.0_dp*real(pairs(couplings(c)%upper)%n_virtual, dp)* &
                 real(pairs(couplings(c)%lower)%n_virtual, dp)
      end do
      fit = bytes <= memory_budget(OVERLAP_BUDGET_BLIND, OVERLAP_BUDGET_SHARE)
   end function overlaps_fit

   subroutine build_overlaps(pairs, pao_overlap, couplings)
      !! Every pair-to-pair overlap, stored
      type(local_pair_t), intent(in) :: pairs(:)
      real(dp), intent(in) :: pao_overlap(:, :)
      type(coupling_t), intent(inout) :: couplings(:)

      real(dp), allocatable :: half(:, :)
      integer :: c, p, c0, c1
      integer, allocatable :: first(:)

      ! The list is ordered by `upper`, so one half-transformed overlap serves
      ! all of a pair's couplings.
      allocate (first(size(pairs) + 1))
      first = size(couplings) + 1
      do c = size(couplings), 1, -1
         first(couplings(c)%upper) = c
      end do
      do p = size(pairs), 1, -1
         first(p) = min(first(p), first(p + 1))
      end do

      !$omp parallel do default(none) shared(pairs, pao_overlap, couplings, first) &
      !$omp    private(p, c, c0, c1, half) schedule(dynamic)
      do p = 1, size(pairs)
         c0 = first(p)
         c1 = first(p + 1) - 1
         if (c1 < c0) cycle
         allocate (half(size(pao_overlap, 1), pairs(p)%n_virtual))
         call pic_gemm(pao_overlap(:, pairs(p)%domain), pairs(p)%x, half)
         do c = c0, c1
            associate (q => pairs(couplings(c)%lower))
               allocate (couplings(c)%s(q%n_virtual, pairs(p)%n_virtual))
               call pic_gemm(q%x, half(q%domain, :), couplings(c)%s, transa="T")
            end associate
         end do
         deallocate (half)
      end do
      !$omp end parallel do
   end subroutine build_overlaps

   subroutine residuals(pairs, fock_occ, pao_overlap, couplings, terms, first_term, offset, &
                        r_flat, e_os, e_ss)
      !! Every pair's residual, and the energy the amplitudes give
      type(local_pair_t), intent(in) :: pairs(:)
      real(dp), intent(in) :: fock_occ(:, :)
      real(dp), intent(in) :: pao_overlap(:, :)
      type(coupling_t), intent(in) :: couplings(:)
      type(term_t), intent(in) :: terms(:)
      integer, intent(in) :: first_term(:), offset(:)
      real(dp), intent(out) :: r_flat(:)
      real(dp), intent(out) :: e_os, e_ss

      real(dp), allocatable :: r(:, :), st(:, :), s(:, :), pair_os(:), pair_ss(:)
      real(dp) :: shift, weight, kr
      character(len=1) :: t_op
      integer :: p, it, a, b, n, m

      allocate (pair_os(size(pairs)), pair_ss(size(pairs)))
      !$omp parallel do default(none) &
      !$omp    shared(pairs, fock_occ, pao_overlap, couplings, terms, first_term, offset, &
      !$omp           r_flat, pair_os, pair_ss) &
      !$omp    private(p, it, a, b, n, m, r, st, s, shift, weight, kr, t_op) schedule(dynamic)
      do p = 1, size(pairs)
         pair_os(p) = 0.0_dp
         pair_ss(p) = 0.0_dp
         n = pairs(p)%n_virtual
         if (n == 0) cycle
         shift = fock_occ(pairs(p)%i, pairs(p)%i) + fock_occ(pairs(p)%j, pairs(p)%j)
         allocate (r(n, n))
         do b = 1, n
            do a = 1, n
               r(a, b) = pairs(p)%k(a, b) &
                         + (pairs(p)%eps(a) + pairs(p)%eps(b) - shift)*pairs(p)%t(a, b)
            end do
         end do

         do it = first_term(p), first_term(p + 1) - 1
            associate (q => pairs(terms(it)%source), held => couplings(terms(it)%coupling))
               m = q%n_virtual
               allocate (st(n, m))
               t_op = "N"
               if (terms(it)%transposed) t_op = "T"
               if (.not. allocated(held%s)) then
                  allocate (s(n, m))
                  call pair_overlap(pairs(p), q, pao_overlap, s)
                  call pic_gemm(s, q%t, st, transb=t_op)
                  call pic_gemm(st, s, r, transb="T", alpha=-terms(it)%factor, beta=1.0_dp)
                  deallocate (s)
               else if (held%upper == p) then
                  ! Held the other way round: from the source to this pair.
                  call pic_gemm(held%s, q%t, st, transa="T", transb=t_op)
                  call pic_gemm(st, held%s, r, alpha=-terms(it)%factor, beta=1.0_dp)
               else
                  call pic_gemm(held%s, q%t, st, transb=t_op)
                  call pic_gemm(st, held%s, r, transb="T", alpha=-terms(it)%factor, beta=1.0_dp)
               end if
               deallocate (st)
            end associate
         end do

         ! An off-diagonal pair stands for itself and its mirror image.
         weight = 2.0_dp
         if (pairs(p)%i == pairs(p)%j) weight = 1.0_dp
         do b = 1, n
            do a = 1, n
               kr = weight*(pairs(p)%k(a, b) + r(a, b))
               pair_os(p) = pair_os(p) + kr*pairs(p)%t(a, b)
               pair_ss(p) = pair_ss(p) + kr*(pairs(p)%t(a, b) - pairs(p)%t(b, a))
            end do
         end do
         r_flat(offset(p) + 1:offset(p + 1)) = reshape(r, [n*n])
         deallocate (r)
      end do
      !$omp end parallel do

      ! Summed here in pair order, so the energy does not depend on the team.
      e_os = sum(pair_os)
      e_ss = sum(pair_ss)
   end subroutine residuals

   subroutine pair_overlap(p, q, pao_overlap, s)
      !! The overlap between two pairs' virtuals, `p`'s first
      type(local_pair_t), intent(in) :: p, q
      real(dp), intent(in) :: pao_overlap(:, :)
      real(dp), intent(out) :: s(:, :)

      real(dp), allocatable :: half(:, :)

      allocate (half(size(p%domain), q%n_virtual))
      call pic_gemm(pao_overlap(p%domain, q%domain), q%x, half)
      call pic_gemm(p%x, half, s, transa="T")
   end subroutine pair_overlap

   subroutine update(pairs, fock_occ, offset, r_flat, t_flat)
      !! The amplitudes a diagonal step on from the current ones
      type(local_pair_t), intent(in) :: pairs(:)
      real(dp), intent(in) :: fock_occ(:, :)
      integer, intent(in) :: offset(:)
      real(dp), intent(in) :: r_flat(:)
      real(dp), intent(out) :: t_flat(:)

      real(dp) :: shift
      integer :: p, a, b, at

      !$omp parallel do default(none) shared(pairs, fock_occ, offset, r_flat, t_flat) &
      !$omp    private(p, a, b, at, shift) schedule(static)
      do p = 1, size(pairs)
         shift = fock_occ(pairs(p)%i, pairs(p)%i) + fock_occ(pairs(p)%j, pairs(p)%j)
         at = offset(p)
         do b = 1, pairs(p)%n_virtual
            do a = 1, pairs(p)%n_virtual
               at = at + 1
               t_flat(at) = pairs(p)%t(a, b) &
                            - r_flat(at)/(pairs(p)%eps(a) + pairs(p)%eps(b) - shift)
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine update

end module mqc_czt_lmp2
