!! Density matrices in the active space
module mqc_rdm
   !! The one- and two-particle density matrices of a CI wave function,
   !!
   !!     D_pq      = <Psi| E_pq |Psi>
   !!     d_pqrs    = <Psi| E_pq E_rs - delta_qr E_ps |Psi>
   !!
   !! with `E_pq` summed over both spins, so these are spin-traced. They are
   !! everything the rest of MCSCF needs from the CI: the orbital gradient, the
   !! generalised Fock matrix and the energy are all contractions of these two
   !! against integrals.
   !!
   !! Both fall out of the same operation the sigma build uses. If
   !! `t_pq = E_pq |Psi>` -- which `apply_excitations` returns for every pair at
   !! once -- then `D_pq` is the overlap of `t_pq` with the wave function, and
   !! since `E_pq` is the adjoint of `E_qp`,
   !!
   !!     <Psi| E_pq E_rs |Psi> = <t_qp | t_rs>
   !!
   !! so the whole two-particle matrix is one matrix multiply of that
   !! intermediate against itself. The `delta_qr E_ps` correction is then
   !! subtracted, which is what makes `d` the quantity that contracts with
   !! `(pq|rs)` to give the two-electron energy.
   !!
   !! The convention is PySCF's `make_rdm12`, which is also Helgaker's and
   !! GAMESS's. A factor of two and an index transposition are the two ways a
   !! two-particle density matrix is usually wrong, and both give a plausible
   !! energy, so the convention is worth stating.
   use pic_types, only: dp, int64
   use pic_blas_interfaces, only: pic_gemm
   use pic_io, only: to_char
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_determinants, only: link_table_t, generate_strings, string_address
   use mqc_ci, only: excitations_block, beta_strings_per_block
   implicit none
   private

   public :: active_space_rdms
   public :: transition_rdms
   public :: rdm_energy
   public :: spin_squared
   public :: spin_square_of_density

   integer, parameter :: COLUMN_CHUNK = 2048
      !! Determinant columns per thread-local contraction. Large enough that
      !! each chunk is still a respectable GEMM rather than a rank update, small
      !! enough that a few dozen chunks exist to balance across threads.

contains

   subroutine active_space_rdms(ci, alpha, beta, dm1, dm2, error)
      !! Spin-traced one- and two-particle density matrices
      real(dp), intent(in) :: ci(:, :)       !! (n_alpha_strings, n_beta_strings)
      type(link_table_t), intent(in) :: alpha, beta
      real(dp), allocatable, intent(out) :: dm1(:, :)
      real(dp), allocatable, intent(out) :: dm2(:, :, :, :)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: gathered(:, :), paired(:, :)
      real(dp), allocatable :: flat(:, :), pair_column(:, :)
      integer :: norb, na, nb, npair, ndet, p, q, r, s, pq, qp, rs
      integer :: per_block, first, last, width, c0, c1
      real(dp), allocatable :: mine(:, :), chunk_product(:, :)

      if (error%has_error()) return
      norb = alpha%n_orbitals
      na = alpha%n_strings
      nb = beta%n_strings
      npair = norb*norb
      ndet = na*nb

      if (beta%n_orbitals /= norb) then
         call error%set(ERROR_VALIDATION, "the alpha and beta excitation tables "// &
                        "describe different active spaces: "//to_char(norb)//" and "// &
                        to_char(beta%n_orbitals)//" orbitals.")
         return
      end if
      if (size(ci, 1) /= na .or. size(ci, 2) /= nb) then
         call error%set(ERROR_VALIDATION, "the vector is "//to_char(size(ci, 1))// &
                        " by "//to_char(size(ci, 2))//" but the tables have "// &
                        to_char(na)//" alpha and "//to_char(nb)//" beta strings.")
         return
      end if

      ! Blocked over beta strings, as `beta_strings_per_block` explains. Both
      ! contractions below sum over determinants, so a block contributes a
      ! partial sum and the totals accumulate exactly.
      per_block = beta_strings_per_block(npair, na, nb)
      allocate (gathered(npair, na*per_block))
      allocate (dm1(norb, norb), paired(npair, npair))
      allocate (flat(na*per_block, 1), pair_column(npair, 1))
      pair_column = 0.0_dp
      dm1 = 0.0_dp
      paired = 0.0_dp

      do first = 1, nb, per_block
         last = min(first + per_block - 1, nb)
         width = na*(last - first + 1)

         call excitations_block(ci, alpha, beta, first, last, gathered(:, 1:width))
         flat(1:width, 1) = reshape(ci(:, first:last), [width])

         ! D_pq = <Psi| E_pq |Psi>, as one matrix-vector product.
         !
         ! **Not a loop of dot products.** `gathered(pq, :)` walks a *row* of an
         ! array whose leading dimension is the pair count, so consecutive
         ! elements sit a couple of kilobytes apart: one cache line fetched per
         ! element and nothing reused.
         call pic_gemm(gathered(:, 1:width), flat(1:width, 1:1), pair_column, &
                       alpha=1.0_dp, beta=1.0_dp)

         ! <Psi| E_pq E_rs |Psi> = <E_qp Psi | E_rs Psi>, every pair against
         ! every other.
         !
         ! **Threaded here rather than left to the BLAS, because of the shape.**
         ! This is `(npair, width) x (width, npair)` with `width` in the tens of
         ! thousands and `npair` a few hundred, and a BLAS will not split an
         ! inner dimension because doing so needs a reduction. The reduction is
         ! cheap here: each thread accumulates its own `npair` square block and
         ! they are added at the end, the per-thread GEMMs still being GEMMs.
         !$omp parallel default(shared) private(c0, c1, mine, chunk_product)
         allocate (mine(npair, npair), chunk_product(npair, npair))
         mine = 0.0_dp
         !$omp do schedule(dynamic)
         do c0 = 1, width, COLUMN_CHUNK
            c1 = min(c0 + COLUMN_CHUNK - 1, width)
            call pic_gemm(gathered(:, c0:c1), gathered(:, c0:c1), chunk_product, &
                          transb="T")
            mine = mine + chunk_product
         end do
         !$omp end do
         !$omp critical
         paired = paired + mine
         !$omp end critical
         deallocate (mine, chunk_product)
         !$omp end parallel
      end do

      ! The pair-indexed column back into the square one-particle matrix.
      do q = 1, norb
         do p = 1, norb
            dm1(p, q) = pair_column(p + (q - 1)*norb, 1)
         end do
      end do

      allocate (dm2(norb, norb, norb, norb))
      do s = 1, norb
         do r = 1, norb
            rs = r + (s - 1)*norb
            do q = 1, norb
               do p = 1, norb
                  qp = q + (p - 1)*norb
                  dm2(p, q, r, s) = paired(qp, rs)
               end do
            end do
         end do
      end do
      ! The delta_qr correction, which turns <E E> into the quantity that
      ! contracts with (pq|rs).
      do s = 1, norb
         do r = 1, norb
            do p = 1, norb
               dm2(p, r, r, s) = dm2(p, r, r, s) - dm1(p, s)
            end do
         end do
      end do

      deallocate (gathered, paired, flat, pair_column)
   end subroutine active_space_rdms

   subroutine transition_rdms(bra, ket, alpha, beta, dm1, dm2, error)
      !! Spin-traced one- and two-particle transition density matrices
      !!
      !!     dm1(p,q)     = <bra| E_pq |ket>
      !!     dm2(p,q,r,s) = <bra| E_pq E_rs - delta_qr E_ps |ket>
      !!
      !! the generalisation of `active_space_rdms`, which is its `bra == ket`
      !! case, in the same spin-traced, chemist-ordered convention. Not
      !! symmetric in general: `transition_rdms(bra, ket, ...)`'s `dm1(p,q)`
      !! equals `transition_rdms(ket, bra, ...)`'s `dm1(q,p)`, and likewise
      !! `dm2(p,q,r,s)` of `(bra,ket)` equals `dm2(q,p,s,r)` of `(ket,bra)`.
      !! `dm1` and `dm2` are left unallocated when `error` is set.
      real(dp), intent(in) :: bra(:, :)      !! (n_alpha_strings, n_beta_strings)
      real(dp), intent(in) :: ket(:, :)      !! (n_alpha_strings, n_beta_strings)
      type(link_table_t), intent(in) :: alpha, beta
      real(dp), allocatable, intent(out) :: dm1(:, :)
         !! (n_active, n_active)
      real(dp), allocatable, intent(out) :: dm2(:, :, :, :)
         !! (n_active, n_active, n_active, n_active)
      type(error_t), intent(inout) :: error

      ! Neither ordering is symmetrised here: the sum over both, which is what
      ! a CI-response density needs, is the caller's to form.

      real(dp), allocatable :: gathered_bra(:, :), gathered_ket(:, :), paired(:, :)
      real(dp), allocatable :: flat_bra(:, :), pair_column(:, :)
      integer :: norb, na, nb, npair, p, q, r, s, qp, rs
      integer :: per_block, first, last, width, c0, c1
      real(dp), allocatable :: mine(:, :), chunk_product(:, :)

      if (error%has_error()) return
      norb = alpha%n_orbitals
      na = alpha%n_strings
      nb = beta%n_strings
      npair = norb*norb

      if (beta%n_orbitals /= norb) then
         call error%set(ERROR_VALIDATION, "the alpha and beta excitation tables "// &
                        "describe different active spaces: "//to_char(norb)//" and "// &
                        to_char(beta%n_orbitals)//" orbitals.")
         return
      end if
      if (size(bra, 1) /= na .or. size(bra, 2) /= nb) then
         call error%set(ERROR_VALIDATION, "the bra vector is "//to_char(size(bra, 1))// &
                        " by "//to_char(size(bra, 2))//" but the tables have "// &
                        to_char(na)//" alpha and "//to_char(nb)//" beta strings.")
         return
      end if
      if (size(ket, 1) /= na .or. size(ket, 2) /= nb) then
         call error%set(ERROR_VALIDATION, "the ket vector is "//to_char(size(ket, 1))// &
                        " by "//to_char(size(ket, 2))//" but the tables have "// &
                        to_char(na)//" alpha and "//to_char(nb)//" beta strings.")
         return
      end if

      ! Two gathered buffers instead of `active_space_rdms`'s one -- the bra's
      ! excited vectors and the ket's, contracted against each other rather
      ! than against themselves. `beta_strings_per_block` already sizes a block
      ! for two `(npair, na)`-per-string buffers (its own docstring), so the
      ! same block width is reused here rather than halved.
      per_block = beta_strings_per_block(npair, na, nb)
      allocate (gathered_bra(npair, na*per_block), gathered_ket(npair, na*per_block))
      allocate (dm1(norb, norb), paired(npair, npair))
      allocate (flat_bra(na*per_block, 1), pair_column(npair, 1))
      pair_column = 0.0_dp
      dm1 = 0.0_dp
      paired = 0.0_dp

      do first = 1, nb, per_block
         last = min(first + per_block - 1, nb)
         width = na*(last - first + 1)

         call excitations_block(bra, alpha, beta, first, last, gathered_bra(:, 1:width))
         call excitations_block(ket, alpha, beta, first, last, gathered_ket(:, 1:width))
         flat_bra(1:width, 1) = reshape(bra(:, first:last), [width])

         ! dm1(p,q) = <bra| E_pq |ket>: the ket's excited vectors dotted
         ! against the bra, not against the ket itself.
         call pic_gemm(gathered_ket(:, 1:width), flat_bra(1:width, 1:1), pair_column, &
                       alpha=1.0_dp, beta=1.0_dp)

         ! <bra| E_pq E_rs |ket> = <E_qp bra | E_rs ket>, the bra's
         ! intermediate against the ket's.
         !$omp parallel default(shared) private(c0, c1, mine, chunk_product)
         allocate (mine(npair, npair), chunk_product(npair, npair))
         mine = 0.0_dp
         !$omp do schedule(dynamic)
         do c0 = 1, width, COLUMN_CHUNK
            c1 = min(c0 + COLUMN_CHUNK - 1, width)
            call pic_gemm(gathered_bra(:, c0:c1), gathered_ket(:, c0:c1), chunk_product, &
                          transb="T")
            mine = mine + chunk_product
         end do
         !$omp end do
         !$omp critical
         paired = paired + mine
         !$omp end critical
         deallocate (mine, chunk_product)
         !$omp end parallel
      end do

      do q = 1, norb
         do p = 1, norb
            dm1(p, q) = pair_column(p + (q - 1)*norb, 1)
         end do
      end do

      allocate (dm2(norb, norb, norb, norb))
      do s = 1, norb
         do r = 1, norb
            rs = r + (s - 1)*norb
            do q = 1, norb
               do p = 1, norb
                  qp = q + (p - 1)*norb
                  dm2(p, q, r, s) = paired(qp, rs)
               end do
            end do
         end do
      end do
      do s = 1, norb
         do r = 1, norb
            do p = 1, norb
               dm2(p, r, r, s) = dm2(p, r, r, s) - dm1(p, s)
            end do
         end do
      end do

      deallocate (gathered_bra, gathered_ket, paired, flat_bra, pair_column)
   end subroutine transition_rdms

   pure function rdm_energy(h1e, eri, dm1, dm2) result(energy)
      !! The active-space energy rebuilt from the density matrices
      !!
      !!     E = sum_pq h_pq D_pq + (1/2) sum_pqrs (pq|rs) d_pqrs
      !!
      !! The CI already produced this energy as an eigenvalue, so the two
      !! numbers agreeing is a check on the density matrices: a transposed index
      !! or a factor of two in `d` that leaves every trace identity intact does
      !! not survive it.
      real(dp), intent(in) :: h1e(:, :)
      real(dp), intent(in) :: eri(:, :, :, :)
      real(dp), intent(in) :: dm1(:, :)
      real(dp), intent(in) :: dm2(:, :, :, :)
      real(dp) :: energy

      integer :: norb, p, q, r, s

      norb = size(dm1, 1)
      energy = 0.0_dp
      do q = 1, norb
         do p = 1, norb
            energy = energy + h1e(p, q)*dm1(p, q)
         end do
      end do
      do s = 1, norb
         do r = 1, norb
            do q = 1, norb
               do p = 1, norb
                  energy = energy + 0.5_dp*eri(p, q, r, s)*dm2(p, q, r, s)
               end do
            end do
         end do
      end do
   end function rdm_energy

   function spin_squared(n_active, n_alpha, n_beta, ci, error) result(s2)
      !! `<S^2>` of a determinant-basis CI vector, by explicit construction of
      !! `S_+ |Psi>` in its own (shifted-electron-count) sector
      !!
      !! `S^2 = Sz(Sz + 1) + S_-S_+`, with `Sz = (n_alpha - n_beta)/2` exact for
      !! a fixed-`(n_alpha, n_beta)` CI, and `<S_-S_+> = ||S_+ Psi||^2` for a
      !! real vector. `S_+ Psi` lives in the `(n_alpha + 1, n_beta - 1)` string
      !! space, which is built here. `ci` is indexed by `generate_strings`
      !! order, as `run_czt_casci`'s vectors are. `spin_square_of_density` is
      !! the same number from the two-particle density, where there is one.
      !! Zero whenever `error` is set, on entry or on return.
      integer, intent(in) :: n_active, n_alpha, n_beta
      real(dp), intent(in) :: ci(:, :)      !! (n_alpha_strings, n_beta_strings)
      type(error_t), intent(inout) :: error
      real(dp) :: s2

      integer(int64), allocatable :: strings_a(:), strings_b(:)
      integer(int64), allocatable :: strings_a2(:), strings_b2(:)
      integer(int64) :: sa, sb, sa2, sb2
      real(dp), allocatable :: shifted(:, :)
      real(dp) :: sz
      integer :: na, nb, na2, nb2, ia, ib, p, ia2, ib2, phase

      s2 = 0.0_dp
      if (error%has_error()) return
      na = size(ci, 1)
      nb = size(ci, 2)
      sz = 0.5_dp*real(n_alpha - n_beta, dp)
      s2 = sz*(sz + 1.0_dp)

      if (n_beta <= 0 .or. n_alpha >= n_active) return

      call generate_strings(n_active, n_alpha, strings_a, error)
      call generate_strings(n_active, n_beta, strings_b, error)
      call generate_strings(n_active, n_alpha + 1, strings_a2, error)
      call generate_strings(n_active, n_beta - 1, strings_b2, error)
      if (error%has_error()) then
         s2 = 0.0_dp
         return
      end if
      na2 = size(strings_a2)
      nb2 = size(strings_b2)

      allocate (shifted(na2, nb2))
      shifted = 0.0_dp
      do ib = 1, nb
         sb = strings_b(ib)
         do ia = 1, na
            sa = strings_a(ia)
            do p = 1, n_active
               if (.not. btest(sb, p - 1)) cycle       ! nothing to move
               if (btest(sa, p - 1)) cycle              ! nowhere to put it
               phase = above_parity(sb, p)*above_parity(sa, p)
               sa2 = ibset(sa, p - 1)
               sb2 = ibclr(sb, p - 1)
               ia2 = string_address(n_active, n_alpha + 1, sa2)
               ib2 = string_address(n_active, n_beta - 1, sb2)
               shifted(ia2, ib2) = shifted(ia2, ib2) + real(phase, dp)*ci(ia, ib)
            end do
         end do
      end do

      s2 = s2 + sum(shifted**2)
      deallocate (shifted, strings_a, strings_b, strings_a2, strings_b2)
   end function spin_squared

   pure function spin_square_of_density(dm2, n_electrons) result(s_squared)
      !! `<S^2>` of a wave function from its spin-traced two-particle density
      !!
      !! `-N(N-4)/4 - (1/2) sum_pq dm2(p,q,q,p)`, with `dm2` as
      !! `active_space_rdms` writes it. Over the active orbitals and electrons
      !! alone: closed inactive shells add nothing.
      real(dp), intent(in) :: dm2(:, :, :, :)   !! (n_active, n_active, n_active, n_active)
      integer, intent(in) :: n_electrons        !! Active, both spins
      real(dp) :: s_squared

      integer :: p, q

      s_squared = -0.25_dp*real(n_electrons, dp)*real(n_electrons - 4, dp)
      do q = 1, size(dm2, 1)
         do p = 1, size(dm2, 1)
            s_squared = s_squared - 0.5_dp*dm2(p, q, q, p)
         end do
      end do
   end function spin_square_of_density

   pure function above_parity(string, p) result(parity)
      !! `+1`/`-1` by the parity of how many occupied orbitals sit above `p`
      integer(int64), intent(in) :: string
      integer, intent(in) :: p
      integer :: parity

      parity = 1
      if (mod(popcnt(iand(string, not(shiftl(1_int64, p) - 1_int64))), 2) == 1) parity = -1
   end function above_parity

end module mqc_rdm
