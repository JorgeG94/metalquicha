!! The CI Hamiltonian, applied to a vector without ever being formed
module mqc_ci
   !! `sigma = H c` for a complete active space, without ever forming `H`.
   !!
   !! **One contraction, not three.** The two-particle part of the Hamiltonian
   !! is
   !!
   !!     (pq|rs) E_pr,qs = (pq|rs) (E_pq E_rs - delta_qr E_ps)
   !!
   !! so subtracting the `delta_qr` term from the one-electron Hamiltonian and
   !! then folding *that* into the two-electron tensor -- `absorb_one_electron`
   !! below -- leaves the entire Hamiltonian as a single `E_pq E_rs`. Applying
   !! it is then: apply `E_pq` once, contract with the tensor, apply `E_pq`
   !! again. No case analysis, and the same excitation table for both spins.
   !!
   !! The resolution of the Hamiltonian through `E_pq E_rs` is Knowles and
   !! Handy's, Chem. Phys. Lett. 111, 315 (1984). The formulation here is
   !! PySCF's, from `pyscf/fci/direct_spin1.py`, and so are the two reductions
   !! `sigma_paired` makes, which `direct_spin1` and `direct_spin0` make there;
   !! the implementation is this repository's own.
   !!
   !! The cost is the contraction of that tensor with the intermediate, one
   !! row per orbital pair and one column per determinant. `sigma_vector` takes
   !! a Hamiltonian's symmetry out of both: `sigma_paired` contracts over
   !! unordered pairs and, for a vector even or odd under exchanging the two
   !! spins' strings, over half the determinants. `sigma_general` assumes
   !! nothing and is the route for any other tensor.
   use, intrinsic :: iso_fortran_env, only: int64
   use pic_types, only: dp
   use pic_blas_interfaces, only: pic_gemm
   use pic_io, only: to_char
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_determinants, only: link_table_t
   use omp_lib, only: omp_get_max_threads, omp_get_thread_num
   implicit none
   private

   public :: absorb_one_electron
   public :: sigma_vector
   public :: sigma_general
   public :: takes_paired_route
   public :: ci_hamiltonian
   public :: ci_diagonal
   public :: add_spin_penalty
   public :: apply_excitations
   public :: excitations_block
   public :: beta_strings_per_block
   public :: split_by_pair_symmetry
   public :: ANTI_NONE

   integer(int64), parameter :: BLOCK_BYTES = 256_int64*1024_int64*1024_int64
      !! Working-set target for one block of the CI intermediate, per buffer
      !! pair. Not a hard limit on the routine: the vector, the diagonal and the
      !! Davidson subspace sit outside it.

   integer, parameter :: ALPHA_BLOCK = 16
      !! Alpha strings one piece of the paired sigma build covers. Any size
      !! from 16 to 256 costs the same with a sequential BLAS; at this one a
      !! piece is small enough that a threaded OpenBLAS does not split it.

   real(dp), parameter :: PARITY_TOLERANCE = 1.0e-12_dp
      !! Largest part of a vector, relative to its largest element, that may
      !! break `c(ia,ib) = +-c(ib,ia)` and be dropped as rounding.

   real(dp), parameter :: PAIR_TOLERANCE = 1.0e-12_dp
      !! Largest part of the folded tensor, relative to its largest element,
      !! that may break `g(pq,rs) = g(qp,sr)` and be dropped as rounding.

   integer, parameter :: ANTI_NONE = 0, ANTI_DIAGONAL = 1, ANTI_FULL = 2
      !! What the antisymmetric pairs of a folded tensor carry.

contains

   subroutine absorb_one_electron(h1e, eri, n_electrons, folded, error)
      !! Fold the one-electron Hamiltonian into the two-electron tensor
      !!
      !! Returns a tensor `g` such that the whole Hamiltonian is
      !! `sum_pqrs g_pq,rs E_pq E_rs`, so that `sigma_vector` has one term to
      !! evaluate instead of a one-electron term and a two-electron term with
      !! different structures.
      !!
      !! Two steps. First the `delta_qr` correction from rewriting `E_pr,qs`,
      !! which is a one-electron operator and joins `h1e`:
      !!
      !!     f_jk = h_jk - (1/2) sum_i (ji|ik)
      !!
      !! Then `f` is spread over the diagonal of the two-electron tensor, using
      !! `sum_k E_kk = N`: adding `f/N` to `g_kk,rs` and to `g_pq,kk` for every
      !! `k` reproduces `sum f_pq E_pq` exactly, each of the two placements
      !! contributing half.
      !!
      !! The result carries the `1/2` in front of the two-electron energy, so
      !! `sigma_vector` has no factors of its own.
      real(dp), intent(in) :: h1e(:, :)          !! (norb, norb), symmetric
      real(dp), intent(in) :: eri(:, :, :, :)    !! (norb^4), chemist (pq|rs)
      integer, intent(in) :: n_electrons         !! Total, both spins
      real(dp), allocatable, intent(out) :: folded(:, :)
         !! (norb^2, norb^2), indexed `(p + (q-1)norb, r + (s-1)norb)`. Already
         !! multiplied by a half.
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: f1e(:, :)
      real(dp) :: correction
      integer :: norb, p, q, r, s, i, k, pq, rs, kk

      if (error%has_error()) return
      norb = size(h1e, 1)
      if (size(h1e, 2) /= norb .or. any(shape(eri) /= norb)) then
         call error%set(ERROR_VALIDATION, "the one- and two-electron integrals "// &
                        "disagree about how many active orbitals there are: h1e is "// &
                        to_char(size(h1e, 1))//" by "//to_char(size(h1e, 2))// &
                        " and the two-electron tensor is "//to_char(size(eri, 1))//".")
         return
      end if
      if (n_electrons <= 0) then
         call error%set(ERROR_VALIDATION, "an active space with "// &
                        to_char(n_electrons)//" electrons has no one-electron "// &
                        "Hamiltonian to fold: the spreading below divides by the "// &
                        "electron count.")
         return
      end if

      allocate (f1e(norb, norb))
      do k = 1, norb
         do p = 1, norb
            correction = 0.0_dp
            do i = 1, norb
               correction = correction + eri(p, i, i, k)
            end do
            f1e(p, k) = (h1e(p, k) - 0.5_dp*correction)/real(n_electrons, dp)
         end do
      end do

      allocate (folded(norb*norb, norb*norb))
      do s = 1, norb
         do r = 1, norb
            rs = r + (s - 1)*norb
            do q = 1, norb
               do p = 1, norb
                  folded(p + (q - 1)*norb, rs) = eri(p, q, r, s)
               end do
            end do
         end do
      end do

      do k = 1, norb
         kk = k + (k - 1)*norb
         do s = 1, norb
            do r = 1, norb
               rs = r + (s - 1)*norb
               folded(kk, rs) = folded(kk, rs) + f1e(r, s)
            end do
         end do
         do q = 1, norb
            do p = 1, norb
               pq = p + (q - 1)*norb
               folded(pq, kk) = folded(pq, kk) + f1e(p, q)
            end do
         end do
      end do

      folded = 0.5_dp*folded
      deallocate (f1e)
   end subroutine absorb_one_electron

   pure function beta_strings_per_block(npair, na, nb) result(width)
      !! How many beta strings one working block may cover
      !!
      !! The intermediate is `(n_orbitals^2, n_determinants)`, or
      !! `norb^2 * na * nb * 8` bytes whole, and the sigma build needs two of
      !! them. Determinants are alpha-major within a beta string, so a range of
      !! beta strings is a contiguous range of columns and the beta string is
      !! the unit blocked on.
      !!
      !! A memory budget, not a fixed count: the cost per beta string grows with
      !! both the orbital count and the alpha string count. A space whose whole
      !! intermediate fits in `BLOCK_BYTES` is not blocked at all.
      integer, intent(in) :: npair, na, nb
      integer :: width

      integer(int64) :: per_string

      ! Two buffers of `npair * na` doubles for each beta string covered: the
      ! gathered intermediate and the contracted one.
      per_string = 2_int64*int(npair, int64)*int(na, int64)*8_int64
      width = int(min(int(nb, int64), max(1_int64, BLOCK_BYTES/per_string)))
   end function beta_strings_per_block

   subroutine excitations_block(ci, alpha, beta, first_beta, last_beta, gathered)
      !! `E_pq |c>` for every orbital pair, over one range of beta strings
      !!
      !! Fills `gathered(npair, na*(last_beta - first_beta + 1))` with the
      !! columns of the full intermediate whose beta index lies in the range.
      !! `apply_excitations` is this over every beta string at once.
      !!
      !! **The two spins block differently.** An alpha excitation leaves the
      !! beta string alone, so it only writes columns whose beta index is
      !! already in the block. A beta excitation *moves* the beta string, so a
      !! contribution landing in this block can come from any source string
      !! anywhere and the whole table is walked with the misses skipped.
      real(dp), intent(in) :: ci(:, :)      !! (n_alpha_strings, n_beta_strings)
      type(link_table_t), intent(in) :: alpha, beta
      integer, intent(in) :: first_beta, last_beta
      real(dp), intent(out) :: gathered(:, :)

      integer :: norb, na, source, target_string, row, pair, ia, ib, column
      integer :: hit, n_hits
      integer, allocatable :: hit_source(:), hit_row(:), hit_target(:)

      norb = alpha%n_orbitals
      na = alpha%n_strings
      gathered = 0.0_dp

      ! Both loops are accumulations, so the parallel axis has to own its output
      ! columns outright; a reduction would need a per-thread copy of the
      ! largest array here, which is the memory the blocking exists to avoid.
      !
      ! An alpha excitation cannot change the beta string, so a column's beta
      ! index is fixed and `ib` owns a whole `na`-wide slice of the output.
      !$omp parallel do default(shared) schedule(static) &
      !$omp   private(ib, source, row, pair, target_string, column)
      do ib = first_beta, last_beta
         do source = 1, na
            do row = 1, alpha%n_rows
               pair = alpha%cre(row, source) + (alpha%des(row, source) - 1)*norb
               target_string = alpha%dest(row, source)
               column = target_string + (ib - first_beta)*na
               gathered(pair, column) = gathered(pair, column) &
                                        + real(alpha%phase(row, source), dp)*ci(source, ib)
            end do
         end do
      end do
      !$omp end parallel do

      ! A beta excitation *moves* the beta string, so the destination is what
      ! picks the column and several sources can land on one. `ib` is therefore
      ! not safe to split on -- but `ia` is, because the column is
      ! `ia + (target - first)*na` and distinct `ia` are distinct columns
      ! whatever the target.
      !
      ! Which sources land inside this block is found once rather than
      ! rediscovered by every `ia`.
      allocate (hit_source(beta%n_strings*beta%n_rows))
      allocate (hit_row(beta%n_strings*beta%n_rows))
      allocate (hit_target(beta%n_strings*beta%n_rows))
      n_hits = 0
      do source = 1, beta%n_strings
         do row = 1, beta%n_rows
            target_string = beta%dest(row, source)
            if (target_string < first_beta .or. target_string > last_beta) cycle
            n_hits = n_hits + 1
            hit_source(n_hits) = source
            hit_row(n_hits) = row
            hit_target(n_hits) = target_string
         end do
      end do

      !$omp parallel do default(shared) schedule(static) &
      !$omp   private(ia, hit, source, row, pair, target_string, column)
      do ia = 1, na
         do hit = 1, n_hits
            source = hit_source(hit)
            row = hit_row(hit)
            target_string = hit_target(hit)
            pair = beta%cre(row, source) + (beta%des(row, source) - 1)*norb
            column = ia + (target_string - first_beta)*na
            gathered(pair, column) = gathered(pair, column) &
                                     + real(beta%phase(row, source), dp)*ci(ia, source)
         end do
      end do
      !$omp end parallel do

      deallocate (hit_source, hit_row, hit_target)
   end subroutine excitations_block

   subroutine apply_excitations(ci, alpha, beta, gathered)
      !! `E_pq |c>` for every orbital pair at once
      !!
      !! Returns `(n_orbitals^2, n_determinants)`, column `d` and row
      !! `p + (q-1) n_orb` holding the determinant-`d` component of `E_pq |c>`.
      !!
      !! Shared with the density matrices, so that the excitation phases are
      !! carried in one place. Alpha excitations move the first index of the
      !! vector and beta the second, which is the only place the two spins
      !! differ anywhere in the CI.
      ! TODO(mqc): `source`, `target_string`, `row`, `pair`, `ia`, `ib` and
      ! `weight` are left over from before the body became one call to
      ! `excitations_block`, and none of them is used.
      real(dp), intent(in) :: ci(:, :)      !! (n_alpha_strings, n_beta_strings)
      type(link_table_t), intent(in) :: alpha, beta
      real(dp), allocatable, intent(out) :: gathered(:, :)

      integer :: norb, na, nb, npair, ndet, source, target_string, row, pair, ia, ib
      real(dp) :: weight

      norb = alpha%n_orbitals
      na = alpha%n_strings
      nb = beta%n_strings
      npair = norb*norb
      ndet = na*nb

      allocate (gathered(npair, ndet))
      call excitations_block(ci, alpha, beta, 1, nb, gathered)
   end subroutine apply_excitations

   subroutine sigma_vector(folded, ci, alpha, beta, sigma, error)
      !! `sigma = H c`, with `H` the folded tensor acting as `E_pq E_rs`
      !!
      !! A tensor with `g(pq,rs) = g(qp,sr)` -- a Hamiltonian over real
      !! orbitals, with or without the spin penalty -- goes through
      !! `sigma_paired`, which contracts over unordered orbital pairs; any other
      !! goes through `sigma_general`. Which is decided here, from the tensor.
      real(dp), intent(in) :: folded(:, :)   !! From `absorb_one_electron`
      real(dp), intent(in) :: ci(:, :)       !! (n_alpha_strings, n_beta_strings)
      type(link_table_t), intent(in) :: alpha, beta
      real(dp), intent(out) :: sigma(:, :)   !! Same shape as `ci`
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: symmetric(:, :), antisymmetric(:, :)
      integer :: norb, na, nb, npair, anti_kind
      logical :: paired

      if (error%has_error()) return
      norb = alpha%n_orbitals
      na = alpha%n_strings
      nb = beta%n_strings
      npair = norb*norb

      if (beta%n_orbitals /= norb) then
         call error%set(ERROR_VALIDATION, "the alpha and beta excitation tables "// &
                        "describe active spaces of "//to_char(norb)//" and "// &
                        to_char(beta%n_orbitals)//" orbitals. Both spins occupy the "// &
                        "same orbitals; only the electron counts may differ.")
         return
      end if
      if (size(ci, 1) /= na .or. size(ci, 2) /= nb) then
         call error%set(ERROR_VALIDATION, "the vector is "//to_char(size(ci, 1))// &
                        " by "//to_char(size(ci, 2))//" but the excitation tables "// &
                        "have "//to_char(na)//" alpha and "//to_char(nb)// &
                        " beta strings.")
         return
      end if
      if (size(folded, 1) /= npair .or. size(folded, 2) /= npair) then
         call error%set(ERROR_VALIDATION, "the folded Hamiltonian is "// &
                        to_char(size(folded, 1))//" square but "//to_char(norb)// &
                        " active orbitals need "//to_char(npair)//".")
         return
      end if

      call split_by_pair_symmetry(folded, norb, symmetric, antisymmetric, anti_kind, paired)
      if (paired) then
         call sigma_paired(symmetric, antisymmetric, anti_kind, ci, alpha, beta, &
                           transposition_parity(ci, alpha, beta), sigma)
      else
         call sigma_general(folded, ci, alpha, beta, sigma)
      end if
   end subroutine sigma_vector

   subroutine split_by_pair_symmetry(folded, norb, symmetric, antisymmetric, anti_kind, &
                                     paired)
      !! The folded tensor over symmetric and antisymmetric orbital pairs
      !!
      !! For `p > q` write `S_pq = E_pq + E_qp` and `A_pq = E_pq - E_qp`, and
      !! `S_pp = E_pp`. Then `sum g(pq,rs) E_pq E_rs` is a sum of `S S`, `A A`,
      !! `S A` and `A S` products, and for a tensor with `g(pq,rs) = g(qp,sr)`
      !! the last two vanish. `paired` says they do, to `PAIR_TOLERANCE`.
      real(dp), intent(in) :: folded(:, :)
      integer, intent(in) :: norb
      real(dp), allocatable, intent(out) :: symmetric(:, :)
         !! (norb(norb+1)/2 square), pair `(p >= q)` at `p(p-1)/2 + q`
      real(dp), allocatable, intent(out) :: antisymmetric(:, :)
         !! Pair `(p > q)` at `(p-1)(p-2)/2 + q`. Square for `ANTI_FULL`, one
         !! column holding the diagonal for `ANTI_DIAGONAL`, empty for
         !! `ANTI_NONE`.
      integer, intent(out) :: anti_kind
      logical, intent(out) :: paired

      real(dp), allocatable :: anti(:, :)
      real(dp) :: a, b, c, d, mixed, off_diagonal, on_diagonal, limit
      integer :: n_sym, n_anti, p, q, r, s, row, column, arow, acolumn

      n_sym = norb*(norb + 1)/2
      n_anti = norb*(norb - 1)/2
      allocate (symmetric(n_sym, n_sym), anti(n_anti, n_anti))
      mixed = 0.0_dp
      do r = 1, norb
         do s = 1, r
            column = r*(r - 1)/2 + s
            acolumn = (r - 1)*(r - 2)/2 + s
            do p = 1, norb
               do q = 1, p
                  row = p*(p - 1)/2 + q
                  arow = (p - 1)*(p - 2)/2 + q
                  a = folded(p + (q - 1)*norb, r + (s - 1)*norb)
                  b = folded(p + (q - 1)*norb, s + (r - 1)*norb)
                  c = folded(q + (p - 1)*norb, r + (s - 1)*norb)
                  d = folded(q + (p - 1)*norb, s + (r - 1)*norb)
                  symmetric(row, column) = 0.25_dp*(a + b + c + d)
                  if (p > q .and. r > s) anti(arow, acolumn) = 0.25_dp*(a - b - c + d)
                  ! The `S A` and `A S` parts, which a pair on the diagonal
                  ! has one of and not the other.
                  mixed = max(mixed, 0.25_dp*abs(a - b + c - d), 0.25_dp*abs(a + b - c - d))
               end do
            end do
         end do
      end do

      limit = PAIR_TOLERANCE*maxval(abs(folded))
      paired = mixed <= limit
      anti_kind = ANTI_NONE
      if (.not. paired) return

      off_diagonal = 0.0_dp
      on_diagonal = 0.0_dp
      do acolumn = 1, n_anti
         do arow = 1, n_anti
            if (arow == acolumn) then
               on_diagonal = max(on_diagonal, abs(anti(arow, acolumn)))
            else
               off_diagonal = max(off_diagonal, abs(anti(arow, acolumn)))
            end if
         end do
      end do
      if (off_diagonal > limit) then
         anti_kind = ANTI_FULL
         call move_alloc(anti, antisymmetric)
      else if (on_diagonal > limit) then
         anti_kind = ANTI_DIAGONAL
         allocate (antisymmetric(n_anti, 1))
         do arow = 1, n_anti
            antisymmetric(arow, 1) = anti(arow, arow)
         end do
      else
         allocate (antisymmetric(0, 0))
      end if
   end subroutine split_by_pair_symmetry

   function transposition_parity(ci, alpha, beta) result(parity)
      !! `exchange_parity` of a vector, or 0 where the two spins do not have
      !! the same strings
      !!
      !! With as many alpha as beta electrons the Hamiltonian commutes with
      !! exchanging the two spins' strings, a state of even spin is even under
      !! it and one of odd spin odd, and `sigma_paired` works on half the
      !! vector.
      real(dp), intent(in) :: ci(:, :)
      type(link_table_t), intent(in) :: alpha, beta
      integer :: parity

      parity = 0
      if (alpha%n_electrons /= beta%n_electrons) return
      if (alpha%n_strings /= beta%n_strings .or. alpha%n_rows /= beta%n_rows) return
      if (any(alpha%dest /= beta%dest) .or. any(alpha%phase /= beta%phase) .or. &
          any(alpha%cre /= beta%cre) .or. any(alpha%des /= beta%des)) return
      parity = exchange_parity(ci)
   end function transposition_parity

   function exchange_parity(ci) result(parity)
      !! Whether a square array is its own transpose, or minus it
      !!
      !! +1 for `c(ia,ib) = c(ib,ia)`, -1 for `c(ia,ib) = -c(ib,ia)`, both to
      !! `PARITY_TOLERANCE` of the largest element, and 0 for neither, for an
      !! array that is not square and for one that is all zeros.
      real(dp), intent(in) :: ci(:, :)
      integer :: parity

      integer, parameter :: TILE = 64
      real(dp) :: largest, even_miss, odd_miss
      integer :: n, i, j, i0, j0

      parity = 0
      n = size(ci, 1)
      if (size(ci, 2) /= n) return

      largest = 0.0_dp
      even_miss = 0.0_dp
      odd_miss = 0.0_dp
      !$omp parallel do default(shared) schedule(dynamic) private(i0, j0, i, j) &
      !$omp   reduction(max: largest, even_miss, odd_miss)
      do j0 = 1, n, TILE
         do i0 = j0, n, TILE
            do j = j0, min(j0 + TILE - 1, n)
               do i = max(i0, j), min(i0 + TILE - 1, n)
                  largest = max(largest, abs(ci(i, j)), abs(ci(j, i)))
                  even_miss = max(even_miss, abs(ci(i, j) - ci(j, i)))
                  odd_miss = max(odd_miss, abs(ci(i, j) + ci(j, i)))
               end do
            end do
         end do
      end do
      !$omp end parallel do

      if (largest <= 0.0_dp) return
      if (even_miss <= PARITY_TOLERANCE*largest) then
         parity = 1
      else if (odd_miss <= PARITY_TOLERANCE*largest) then
         parity = -1
      end if
   end function exchange_parity

   function takes_paired_route(folded, n_orbitals) result(paired)
      !! Whether `sigma_vector` contracts this tensor over unordered pairs
      !!
      !! False for a tensor it hands to `sigma_general`, and for one that is
      !! not `n_orbitals^2` square.
      real(dp), intent(in) :: folded(:, :)
      integer, intent(in) :: n_orbitals
      logical :: paired

      real(dp), allocatable :: symmetric(:, :), antisymmetric(:, :)
      integer :: anti_kind

      paired = .false.
      if (size(folded, 1) /= n_orbitals*n_orbitals) return
      if (size(folded, 2) /= n_orbitals*n_orbitals) return
      call split_by_pair_symmetry(folded, n_orbitals, symmetric, antisymmetric, anti_kind, &
                                  paired)
   end function takes_paired_route

   subroutine pair_addresses(table, sym_pair, anti_pair, orientation)
      !! Where each excitation of a table falls among the unordered pairs
      type(link_table_t), intent(in) :: table
      integer, allocatable, intent(out) :: sym_pair(:, :)
         !! (n_rows, n_strings), `p(p-1)/2 + q` with `p` the larger orbital
      integer, allocatable, intent(out) :: anti_pair(:, :)
         !! `(p-1)(p-2)/2 + q`, and 1 for a diagonal excitation, whose
         !! `orientation` is zero
      real(dp), allocatable, intent(out) :: orientation(:, :)
         !! The phase, signed by which of the two orbitals is created: plus
         !! where it is the larger, minus the smaller, zero on the diagonal.

      integer :: string, row, p, q

      allocate (sym_pair(table%n_rows, table%n_strings))
      allocate (anti_pair(table%n_rows, table%n_strings))
      allocate (orientation(table%n_rows, table%n_strings))
      do string = 1, table%n_strings
         do row = 1, table%n_rows
            p = max(table%cre(row, string), table%des(row, string))
            q = min(table%cre(row, string), table%des(row, string))
            sym_pair(row, string) = p*(p - 1)/2 + q
            anti_pair(row, string) = (p - 1)*(p - 2)/2 + q
            if (table%cre(row, string) > table%des(row, string)) then
               orientation(row, string) = real(table%phase(row, string), dp)
            else if (table%cre(row, string) < table%des(row, string)) then
               orientation(row, string) = -real(table%phase(row, string), dp)
            else
               ! Not a pair of the antisymmetric kind: the address has to be
               ! one that exists, and the weight says nothing is put there.
               anti_pair(row, string) = 1
               orientation(row, string) = 0.0_dp
            end if
         end do
      end do
   end subroutine pair_addresses

   subroutine sigma_paired(symmetric, antisymmetric, anti_kind, ci, alpha, beta, parity, &
                           sigma)
      !! `sigma = H c` contracted over unordered orbital pairs
      !!
      !! The same three passes as `sigma_general` -- gather `E c`, contract with
      !! the tensor, scatter -- over `S_pq` and `A_pq` in place of `E_pq`, so the
      !! contraction is `norb(norb+1)/2` square where the general one is
      !! `norb^2` square.
      !!
      !! Worked a piece at a time, one beta string by `ALPHA_BLOCK` alpha
      !! strings, each piece gathered, contracted and scattered by one thread
      !! out of buffers that fit its cache. The BLAS is called from inside the
      !! threads and should be sequential.
      !!
      !! A vector even or odd under the exchange of the two spins' strings is
      !! worked over `ia >= ib` alone: what the other half scatters is the
      !! transpose of what this half does, with the vector's sign.
      real(dp), intent(in) :: symmetric(:, :), antisymmetric(:, :)
         !! From `split_by_pair_symmetry`
      integer, intent(in) :: anti_kind
      real(dp), intent(in) :: ci(:, :)       !! (n_alpha_strings, n_beta_strings)
      type(link_table_t), intent(in) :: alpha, beta
      integer, intent(in) :: parity          !! From `transposition_parity`
      real(dp), intent(out) :: sigma(:, :)   !! Same shape as `ci`

      integer, allocatable :: sym_a(:, :), sym_b(:, :), anti_a(:, :), anti_b(:, :)
      real(dp), allocatable :: orient_a(:, :), orient_b(:, :)
      real(dp), allocatable :: gathered(:, :), contracted(:, :)
      real(dp), allocatable :: gathered_anti(:, :), contracted_anti(:, :)
      real(dp), allocatable :: spill(:, :, :)
      real(dp) :: weight
      integer :: na, nb, n_sym, n_anti, per_block, n_blocks, n_threads, thread
      integer :: first, last, width, ia, ib, k, row, pair, other
      integer :: low, klow, last_beta, ja, jb, j0, i0
      real(dp) :: summed, sign_of
      logical :: with_anti, halved

      integer, parameter :: TILE = 64

      na = alpha%n_strings
      nb = beta%n_strings
      n_sym = size(symmetric, 1)
      n_anti = size(antisymmetric, 1)
      with_anti = anti_kind /= ANTI_NONE
      halved = parity /= 0
      sigma = 0.0_dp
      if (na == 0 .or. nb == 0) return

      call pair_addresses(alpha, sym_a, anti_a, orient_a)
      call pair_addresses(beta, sym_b, anti_b, orient_b)

      ! Pieces of equal length, so the contraction never works on padding.
      n_blocks = (na + ALPHA_BLOCK - 1)/ALPHA_BLOCK
      per_block = (na + n_blocks - 1)/n_blocks
      n_threads = max(1, omp_get_max_threads())

      ! A beta excitation scatters out of the beta string a thread owns, so it
      ! lands in a buffer of the thread's own and the buffers are summed once
      ! per block of alpha strings. Cleared whole, because the team may be
      ! smaller than the count it was sized for.
      allocate (spill(per_block, nb, n_threads), source=0.0_dp)

      !$omp parallel default(shared) &
      !$omp   private(thread, first, last, width, ia, ib, k, row, pair, other, weight) &
      !$omp   private(low, klow, last_beta) &
      !$omp   private(gathered, contracted, gathered_anti, contracted_anti)
      thread = omp_get_thread_num() + 1
      allocate (gathered(per_block, n_sym), contracted(per_block, n_sym))
      if (with_anti) allocate (gathered_anti(per_block, n_anti), contracted_anti(per_block, n_anti))

      do first = 1, na, per_block
         last = min(first + per_block - 1, na)
         width = last - first + 1
         last_beta = nb
         if (halved) last_beta = last

         !$omp do schedule(static)
         do ib = 1, last_beta
            ! The alpha strings of this piece that are worked: all of them, or
            ! those not below the beta string.
            low = first
            if (halved) low = max(first, ib)
            klow = low - first + 1

            ! Gather. Read by destination: row `r` of a string says which
            ! string an excitation of the same pair reaches it from.
            gathered = 0.0_dp
            do row = 1, beta%n_rows
               pair = sym_b(row, ib)
               other = beta%dest(row, ib)
               weight = real(beta%phase(row, ib), dp)
               gathered(klow:width, pair) = gathered(klow:width, pair) &
                                            + weight*ci(low:last, other)
            end do
            do ia = low, last
               k = ia - first + 1
               do row = 1, alpha%n_rows
                  pair = sym_a(row, ia)
                  gathered(k, pair) = gathered(k, pair) &
                                      + real(alpha%phase(row, ia), dp)*ci(alpha%dest(row, ia), ib)
               end do
            end do
            ! The determinant on the diagonal is its own transpose and would
            ! be scattered twice.
            if (halved .and. ib >= first) then
               gathered(ib - first + 1, :) = 0.5_dp*gathered(ib - first + 1, :)
            end if
            ! Rows of `gathered` are determinants, so it is the transpose of the
            ! tensor that multiplies them. A Hamiltonian is its own.
            call pic_gemm(gathered, symmetric, contracted, transb="T")

            if (with_anti) then
               gathered_anti = 0.0_dp
               do row = 1, beta%n_rows
                  pair = anti_b(row, ib)
                  other = beta%dest(row, ib)
                  weight = -orient_b(row, ib)
                  gathered_anti(klow:width, pair) = gathered_anti(klow:width, pair) &
                                                    + weight*ci(low:last, other)
               end do
               do ia = low, last
                  k = ia - first + 1
                  do row = 1, alpha%n_rows
                     pair = anti_a(row, ia)
                     gathered_anti(k, pair) = gathered_anti(k, pair) &
                                              - orient_a(row, ia)*ci(alpha%dest(row, ia), ib)
                  end do
               end do
               if (halved .and. ib >= first) then
                  gathered_anti(ib - first + 1, :) = 0.5_dp*gathered_anti(ib - first + 1, :)
               end if
               if (anti_kind == ANTI_FULL) then
                  call pic_gemm(gathered_anti, antisymmetric, contracted_anti, transb="T")
               else
                  do pair = 1, n_anti
                     contracted_anti(:, pair) = antisymmetric(pair, 1)*gathered_anti(:, pair)
                  end do
               end if
            end if

            ! Scatter. An alpha excitation stays in this thread's beta string;
            ! a beta one leaves it, for the thread's buffer.
            do ia = low, last
               k = ia - first + 1
               do row = 1, alpha%n_rows
                  other = alpha%dest(row, ia)
                  sigma(other, ib) = sigma(other, ib) &
                                     + real(alpha%phase(row, ia), dp)*contracted(k, sym_a(row, ia))
               end do
            end do
            do row = 1, beta%n_rows
               pair = sym_b(row, ib)
               other = beta%dest(row, ib)
               weight = real(beta%phase(row, ib), dp)
               spill(klow:width, other, thread) = spill(klow:width, other, thread) &
                                                  + weight*contracted(klow:width, pair)
            end do
            if (with_anti) then
               do ia = low, last
                  k = ia - first + 1
                  do row = 1, alpha%n_rows
                     other = alpha%dest(row, ia)
                     sigma(other, ib) = sigma(other, ib) &
                                        + orient_a(row, ia)*contracted_anti(k, anti_a(row, ia))
                  end do
               end do
               do row = 1, beta%n_rows
                  pair = anti_b(row, ib)
                  other = beta%dest(row, ib)
                  weight = orient_b(row, ib)
                  spill(klow:width, other, thread) = spill(klow:width, other, thread) &
                                                     + weight*contracted_anti(klow:width, pair)
               end do
            end if
         end do
         !$omp end do

         !$omp do schedule(static)
         do ib = 1, nb
            do k = 1, n_threads
               sigma(first:last, ib) = sigma(first:last, ib) + spill(1:width, ib, k)
               spill(1:width, ib, k) = 0.0_dp
            end do
         end do
         !$omp end do
      end do

      deallocate (gathered, contracted)
      if (with_anti) deallocate (gathered_anti, contracted_anti)
      !$omp end parallel

      deallocate (spill, sym_a, sym_b, anti_a, anti_b, orient_a, orient_b)
      if (.not. halved) return

      ! The other half: the transpose of what was scattered, with the sign of
      ! the vector. Each pair of elements belongs to one iteration.
      sign_of = real(parity, dp)
      !$omp parallel do default(shared) schedule(dynamic) private(j0, i0, ja, jb, summed)
      do j0 = 1, nb, TILE
         do i0 = j0, na, TILE
            do jb = j0, min(j0 + TILE - 1, nb)
               do ja = max(i0, jb), min(i0 + TILE - 1, na)
                  summed = sigma(ja, jb) + sign_of*sigma(jb, ja)
                  sigma(ja, jb) = summed
                  sigma(jb, ja) = sign_of*summed
               end do
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine sigma_paired

   subroutine sigma_general(folded, ci, alpha, beta, sigma)
      !! `sigma = H c` for any folded tensor, over ordered orbital pairs
      !!
      !! Three passes. Apply `E_pq` to the vector for every orbital pair at
      !! once, gathering into an intermediate indexed by pair and determinant;
      !! contract that against the tensor, which is one matrix multiply and
      !! where all the arithmetic is; then apply `E_pq` again, scattering back.
      !!
      !! The gather and the scatter have the same loop, because `E_pq` and its
      !! adjoint are the same table read in opposite directions. Alpha
      !! excitations move the first index of the vector and beta excitations the
      !! second, which is the only place the two spins differ.
      real(dp), intent(in) :: folded(:, :)   !! From `absorb_one_electron`
      real(dp), intent(in) :: ci(:, :)       !! (n_alpha_strings, n_beta_strings)
      type(link_table_t), intent(in) :: alpha, beta
      real(dp), intent(out) :: sigma(:, :)   !! Same shape as `ci`

      real(dp), allocatable :: gathered(:, :), contracted(:, :)
      integer :: norb, na, nb, npair
      integer :: source, target_string, row, pair, ia, ib
      integer :: per_block, first, last, width
      real(dp) :: weight

      norb = alpha%n_orbitals
      na = alpha%n_strings
      nb = beta%n_strings
      npair = norb*norb

      ! Blocked over beta strings. The contraction below is column-wise, so it
      ! splits exactly; the scatters accumulate into `sigma`, which is the size
      ! of the vector rather than of the intermediate and stays whole.
      per_block = beta_strings_per_block(npair, na, nb)
      allocate (gathered(npair, na*per_block), contracted(npair, na*per_block))

      sigma = 0.0_dp
      do first = 1, nb, per_block
         last = min(first + per_block - 1, nb)
         width = na*(last - first + 1)

         call excitations_block(ci, alpha, beta, first, last, gathered(:, 1:width))
         call pic_gemm(folded, gathered(:, 1:width), contracted(:, 1:width))

         ! Alpha excitations leave the beta string alone, so the columns read
         ! are those of this block and the range is simply narrowed. Split on
         ! `ib`, which indexes a whole column of `sigma` that the iteration then
         ! owns outright, so the accumulation cannot collide.
         !$omp parallel do default(shared) schedule(static) &
         !$omp   private(ib, source, row, pair, target_string, weight)
         do ib = first, last
            do source = 1, na
               do row = 1, alpha%n_rows
                  pair = alpha%cre(row, source) + (alpha%des(row, source) - 1)*norb
                  target_string = alpha%dest(row, source)
                  weight = real(alpha%phase(row, source), dp)
                  sigma(target_string, ib) = sigma(target_string, ib) &
                                             + weight*contracted(pair, source + (ib - first)*na)
               end do
            end do
         end do
         !$omp end parallel do

         ! A beta excitation reads the column of its *source* string and writes
         ! wherever that string lands, possibly outside the block, which is why
         ! `sigma` accumulates across blocks rather than being filled one block
         ! at a time. Splitting on the source would race, since several sources
         ! can land on one target; splitting on `ia` fixes the row of `sigma`
         ! written and distinct rows are disjoint.
         !$omp parallel do default(shared) schedule(static) &
         !$omp   private(ia, source, row, pair, target_string, weight)
         do ia = 1, na
            do source = first, last
               do row = 1, beta%n_rows
                  pair = beta%cre(row, source) + (beta%des(row, source) - 1)*norb
                  target_string = beta%dest(row, source)
                  weight = real(beta%phase(row, source), dp)
                  sigma(ia, target_string) = sigma(ia, target_string) &
                                             + weight*contracted(pair, ia + (source - first)*na)
               end do
            end do
         end do
         !$omp end parallel do
      end do

      deallocate (gathered, contracted)
   end subroutine sigma_general

   subroutine ci_hamiltonian(folded, alpha, beta, matrix, error)
      !! The Hamiltonian as a dense matrix, one column at a time
      !!
      !! One sigma build per determinant and an `n_det` square matrix, so only
      !! for spaces small enough to hold both. Symmetry is not imposed: the
      !! matrix comes out symmetric only if the excitation tables and the
      !! folding are consistent, so it is worth asserting rather than assuming.
      real(dp), intent(in) :: folded(:, :)
      type(link_table_t), intent(in) :: alpha, beta
      real(dp), allocatable, intent(out) :: matrix(:, :)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: unit_vector(:, :), column(:, :)
      integer :: na, nb, ndet, idet, ia, ib

      if (error%has_error()) return
      na = alpha%n_strings
      nb = beta%n_strings
      ndet = na*nb

      allocate (unit_vector(na, nb), column(na, nb), matrix(ndet, ndet))
      do idet = 1, ndet
         ia = mod(idet - 1, na) + 1
         ib = (idet - 1)/na + 1
         unit_vector = 0.0_dp
         unit_vector(ia, ib) = 1.0_dp
         call sigma_vector(folded, unit_vector, alpha, beta, column, error)
         if (error%has_error()) return
         matrix(:, idet) = reshape(column, [ndet])
      end do

      deallocate (unit_vector, column)
   end subroutine ci_hamiltonian

   subroutine ci_diagonal(h1e, eri, alpha, beta, diagonal, error)
      !! The diagonal of the CI Hamiltonian, without touching the rest of it
      !!
      !! `<D|H|D>` for every determinant: `n_det` numbers rather than `n_det^2`,
      !! and all a Davidson preconditioner needs.
      !!
      !! For a determinant with alpha orbitals `A` and beta orbitals `B`,
      !!
      !!     sum_{p in A} h_pp + sum_{p in B} h_pp
      !!       + (1/2) sum_{p,q in A} [(pp|qq) - (pq|qp)]
      !!       + (1/2) sum_{p,q in B} [(pp|qq) - (pq|qp)]
      !!       + sum_{p in A} sum_{q in B} (pp|qq)
      !!
      !! -- Coulomb and exchange within each spin, Coulomb only between them,
      !! because two electrons of opposite spin do not exchange.
      !!
      !! Takes the raw integrals, **not** the folded tensor: folding rearranges
      !! the Hamiltonian for `E_pq E_rs` and its diagonal is not the diagonal of
      !! anything physical.
      real(dp), intent(in) :: h1e(:, :)
      real(dp), intent(in) :: eri(:, :, :, :)
      type(link_table_t), intent(in) :: alpha, beta
      real(dp), allocatable, intent(out) :: diagonal(:, :)   !! (n_alpha, n_beta)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: coulomb(:, :), exchange(:, :)
      real(dp), allocatable :: one_body(:), same_spin(:)
      integer, allocatable :: occupied(:, :)
      real(dp) :: cross
      integer :: norb, na, nb, p, q, ia, ib, ip, iq

      if (error%has_error()) return
      norb = size(h1e, 1)
      na = alpha%n_strings
      nb = beta%n_strings
      if (beta%n_orbitals /= norb .or. alpha%n_orbitals /= norb) then
         call error%set(ERROR_VALIDATION, "the excitation tables and the integrals "// &
                        "disagree about the number of active orbitals.")
         return
      end if

      ! (pp|qq) and (pq|qp), the only integrals a diagonal element sees.
      allocate (coulomb(norb, norb), exchange(norb, norb))
      do q = 1, norb
         do p = 1, norb
            coulomb(p, q) = eri(p, p, q, q)
            exchange(p, q) = eri(p, q, q, p)
         end do
      end do

      ! The occupied orbitals of each string, read back off the diagonal rows of
      ! its excitation table -- there is exactly one per electron and they are
      ! in ascending order, which `link_table_identities` asserts.
      allocate (one_body(max(na, nb)), same_spin(max(na, nb)))

      call string_terms(alpha, coulomb, exchange, h1e, na, one_body, same_spin, occupied)
      allocate (diagonal(na, nb))
      block
         real(dp), allocatable :: one_b(:), same_b(:)
         integer, allocatable :: occupied_b(:, :)
         allocate (one_b(nb), same_b(nb))
         call string_terms(beta, coulomb, exchange, h1e, nb, one_b, same_b, occupied_b)
         do ib = 1, nb
            do ia = 1, na
               cross = 0.0_dp
               do ip = 1, alpha%n_electrons
                  p = occupied(ip, ia)
                  do iq = 1, beta%n_electrons
                     q = occupied_b(iq, ib)
                     cross = cross + coulomb(p, q)
                  end do
               end do
               diagonal(ia, ib) = one_body(ia) + one_b(ib) + same_spin(ia) &
                                  + same_b(ib) + cross
            end do
         end do
         deallocate (one_b, same_b, occupied_b)
      end block

      deallocate (coulomb, exchange, one_body, same_spin, occupied)
   end subroutine ci_diagonal

   subroutine add_spin_penalty(alpha, beta, weight, folded, diagonal, error)
      !! Turn `H` into `H + weight*S^2`, in the folded tensor and the diagonal
      !!
      !! `S^2 = N(4 - N)/4 + norb N/2 - (1/2) sum_pq E_pq E_qp` is itself a sum
      !! of `E_pq E_rs`, so it goes into the tensor `sigma_vector` contracts
      !! anyway and costs nothing per product. The constant is spread over
      !! `E_kk E_rr` with `sum_k E_kk = N`, so an eigenvalue read afterwards is
      !! the energy plus `weight*S(S+1)` exactly, and a singlet's is its energy.
      !!
      !! The tensor keeps `(pq|rs) = (rs|pq)` and loses `(pq|rs) = (qp|rs)`,
      !! which nothing here relies on.
      type(link_table_t), intent(in) :: alpha, beta
      real(dp), intent(in) :: weight             !! Hartree, not negative
      real(dp), intent(inout) :: folded(:, :)    !! From `absorb_one_electron`
      real(dp), intent(inout) :: diagonal(:, :)
         !! (n_alpha, n_beta), from `ci_diagonal`
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: occupied_a(:, :), occupied_b(:, :)
      real(dp) :: electrons, constant, projection
      integer :: norb, p, q, k, r, pq, qp, kk, rr, string

      if (error%has_error()) return
      norb = alpha%n_orbitals
      if (beta%n_orbitals /= norb .or. size(folded, 1) /= norb*norb .or. &
          size(diagonal, 1) /= alpha%n_strings .or. size(diagonal, 2) /= beta%n_strings) then
         call error%set(ERROR_VALIDATION, "the spin penalty, the folded Hamiltonian "// &
                        "and its diagonal are over different active spaces.")
         return
      end if
      electrons = real(alpha%n_electrons + beta%n_electrons, dp)
      constant = 0.25_dp*electrons*(4.0_dp - electrons) + 0.5_dp*real(norb, dp)*electrons

      do q = 1, norb
         do p = 1, norb
            pq = p + (q - 1)*norb
            qp = q + (p - 1)*norb
            folded(pq, qp) = folded(pq, qp) - 0.5_dp*weight
         end do
      end do
      do r = 1, norb
         rr = r + (r - 1)*norb
         do k = 1, norb
            kk = k + (k - 1)*norb
            folded(kk, rr) = folded(kk, rr) + weight*constant/electrons**2
         end do
      end do

      ! <D|S^2|D> = M^2 + N/2 less the doubly occupied orbitals, which are the
      ! overlap of the two strings' occupations.
      projection = 0.5_dp*real(alpha%n_electrons - beta%n_electrons, dp)
      allocate (occupied_a(norb, alpha%n_strings), occupied_b(norb, beta%n_strings))
      occupied_a = 0.0_dp
      occupied_b = 0.0_dp
      do string = 1, alpha%n_strings
         do k = 1, alpha%n_electrons
            occupied_a(alpha%des(k, string), string) = 1.0_dp
         end do
      end do
      do string = 1, beta%n_strings
         do k = 1, beta%n_electrons
            occupied_b(beta%des(k, string), string) = 1.0_dp
         end do
      end do
      diagonal = diagonal + weight*(projection**2 + 0.5_dp*electrons)
      call pic_gemm(occupied_a, occupied_b, diagonal, transa="T", alpha=-weight, beta=1.0_dp)
   end subroutine add_spin_penalty

   subroutine string_terms(table, coulomb, exchange, h1e, n_str, one_body, same_spin, &
                           occupied)
      !! The part of a diagonal element that depends on one spin alone
      type(link_table_t), intent(in) :: table
      real(dp), intent(in) :: coulomb(:, :), exchange(:, :), h1e(:, :)
      integer, intent(in) :: n_str
      real(dp), intent(out) :: one_body(:), same_spin(:)
      integer, allocatable, intent(out) :: occupied(:, :)

      integer :: istr, ip, iq, p, q

      allocate (occupied(max(table%n_electrons, 1), n_str))
      do istr = 1, n_str
         do ip = 1, table%n_electrons
            occupied(ip, istr) = table%des(ip, istr)
         end do

         one_body(istr) = 0.0_dp
         same_spin(istr) = 0.0_dp
         do ip = 1, table%n_electrons
            p = occupied(ip, istr)
            one_body(istr) = one_body(istr) + h1e(p, p)
            do iq = 1, table%n_electrons
               q = occupied(iq, istr)
               same_spin(istr) = same_spin(istr) &
                                 + 0.5_dp*(coulomb(p, q) - exchange(p, q))
            end do
         end do
      end do
   end subroutine string_terms

end module mqc_ci
