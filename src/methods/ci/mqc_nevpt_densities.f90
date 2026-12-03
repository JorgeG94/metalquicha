!! The three-particle density matrix and the two contracted four-particle ones
module mqc_nevpt_densities
   !! What strongly contracted NEVPT2 needs from the CI beyond the one- and
   !! two-particle densities of `mqc_rdm`:
   !!
   !!     dm1(p,q)           = <Psi| E_pq |Psi>
   !!     dm2(p,q,r,s)       = <Psi| E_pq E_rs |Psi>
   !!     dm3(p,q,r,s,t,u)   = <Psi| E_pq E_rs E_tu |Psi>
   !!     f3ca(i,j,k,l,a,c)  = <Psi| E_ij E_kl |phi_ac>,
   !!                            phi_ac  = sum_def (ce|df) E_ae E_df |Psi>
   !!     f3ac(i,j,k,l,a,c)  = <Psi| E_ij E_kl |phi'_ac>,
   !!                            phi'_ac = sum_def (df|ea) E_ec E_df |Psi>
   !!
   !! with `E_pq` summed over both spins and `(pq|rs)` the active-space
   !! integrals in chemists' notation. **These are raw operator products**:
   !! `dm2` here is not the `d_pqrs` of `mqc_rdm`, which has `delta_qr D_ps`
   !! taken off, and `dm3` carries no reordering either. That is PySCF's
   !! `fci.rdm.make_dm123` and the `NEVPTkern_cedf_aedf` and
   !! `NEVPTkern_aedf_ecdf` contractions of its `mrpt.nevpt2`, which is the
   !! formulation the NEVPT2 module follows.
   !!
   !! The two `f3` arrays are the only place the four-particle density enters
   !! NEVPT2, and only contracted with integrals, so the eighth-rank array is
   !! never formed.
   use pic_types, only: dp, int64
   use pic_blas_interfaces, only: pic_dgemm_x
   use pic_io, only: to_char
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_determinants, only: link_table_t
   use mqc_ci, only: excitations_block
   use mqc_memory, only: memory_budget
   implicit none
   private

   public :: nevpt_density_matrices

   integer(int64), parameter :: BLOCK_BYTES = 512_int64*1024_int64*1024_int64
      !! Working memory one determinant block may take. The double excitations
      !! `E_pq E_rs |Psi>` of a block are `n_orb^4` doubles per determinant,
      !! which is what this bounds.

   real(dp), parameter :: MEMORY_SHARE = 0.8_dp
      !! Fraction of the memory the machine reports free that this pass may
      !! plan on, before it refuses

contains

   subroutine nevpt_density_matrices(ci, alpha, beta, eri, dm1, dm2, dm3, f3ca, f3ac, error)
      !! Every density NEVPT2 reads, from one pass over determinant blocks
      real(dp), intent(in) :: ci(:, :)              !! (n_alpha_strings, n_beta_strings)
      type(link_table_t), intent(in) :: alpha, beta
      real(dp), intent(in) :: eri(:, :, :, :)
         !! (n_orb, n_orb, n_orb, n_orb), `(pq|rs)` over the active orbitals
      real(dp), allocatable, intent(out) :: dm1(:, :)
      real(dp), allocatable, intent(out) :: dm2(:, :, :, :)
      real(dp), allocatable, intent(out) :: dm3(:, :, :, :, :, :)
      real(dp), allocatable, intent(out) :: f3ca(:, :, :, :, :, :)
      real(dp), allocatable, intent(out) :: f3ac(:, :, :, :, :, :)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: t1(:, :, :), gathered(:, :), m2(:, :), ci_flat(:)
      real(dp), allocatable :: t2(:, :, :), r(:, :), g(:, :, :), w(:, :, :, :)
      real(dp), allocatable :: tt(:, :), v(:, :, :), phi(:, :), phi2(:, :), h(:, :)
      real(dp) :: needed, budget
      integer :: n, npair, na, nb, ndet, per_block, first, last, width, col, ia, ib
      integer :: p, q, rr, s, i, j, k, l, a, c, e, d, f, x, rs, kl, ji, pq
      integer(int64) :: per_string

      if (error%has_error()) return
      n = alpha%n_orbitals
      na = alpha%n_strings
      nb = beta%n_strings
      npair = n*n
      ndet = na*nb

      if (beta%n_orbitals /= n) then
         call error%set(ERROR_VALIDATION, "the alpha and beta excitation tables "// &
                        "describe different active spaces: "//to_char(n)//" and "// &
                        to_char(beta%n_orbitals)//" orbitals.")
         return
      end if
      if (size(ci, 1) /= na .or. size(ci, 2) /= nb) then
         call error%set(ERROR_VALIDATION, "the CI vector is "//to_char(size(ci, 1))// &
                        " by "//to_char(size(ci, 2))//" but the tables have "// &
                        to_char(na)//" alpha and "//to_char(nb)//" beta strings.")
         return
      end if
      if (any(shape(eri) /= n)) then
         call error%set(ERROR_VALIDATION, "the active-space integrals are not "// &
                        to_char(n)//" orbitals on each index.")
         return
      end if

      ! What stays resident through the pass: the single excitations of every
      ! determinant (`t1`, the one array not blocked), the contraction target
      ! and the three sixth-rank outputs, plus one block of double
      ! excitations. Refused up front rather than left to fail in `allocate`,
      ! since `t1` alone is 18 GB at CAS(14,14).
      per_string = (int(npair, int64)*int(npair, int64) + 3_int64*int(npair, int64)) &
                   *int(na, int64)*8_int64
      needed = 8.0_dp*(real(ndet, dp)*real(npair, dp) + 6.0_dp*real(npair, dp)**3) &
               + real(min(BLOCK_BYTES, int(nb, int64)*per_string), dp)
      budget = memory_budget(huge(1.0_dp), MEMORY_SHARE)
      if (needed > budget) then
         call error%set(ERROR_VALIDATION, "NEVPT2 over "//to_char(n)//" active orbitals "// &
                        "and "//to_char(ndet)//" determinants needs about "// &
                        trim(gigabytes(needed))//" GB for its densities, and "// &
                        trim(gigabytes(budget))//" GB is available. Use a smaller "// &
                        "active space, or set system.memory_gb if more is free.")
         return
      end if

      ! E_rs |Psi> for every pair, one (alpha, beta) array per pair so that each
      ! can be handed to `excitations_block` as a CI vector in its own right.
      allocate (t1(na, nb, npair), gathered(npair, na))
      do col = 1, nb
         call excitations_block(ci, alpha, beta, col, col, gathered)
         do rs = 1, npair
            t1(:, col, rs) = gathered(rs, :)
         end do
      end do
      deallocate (gathered)

      ! dm1(p,q) = <Psi|E_pq Psi>, dm2(p,q,r,s) = <E_qp Psi|E_rs Psi>, with
      ! `t1` read as the (n_det, n_pair) matrix it is laid out as.
      allocate (m2(npair, npair), ci_flat(ndet), dm1(n, n), dm2(n, n, n, n))
      ci_flat = reshape(ci, [ndet])
      call pic_dgemm_x("T", "N", npair, 1, ndet, 1.0_dp, t1, ndet, ci_flat, ndet, &
                       0.0_dp, m2, npair)
      do q = 1, n
         do p = 1, n
            dm1(p, q) = m2(p + (q - 1)*n, 1)
         end do
      end do
      call pic_dgemm_x("T", "N", npair, npair, ndet, 1.0_dp, t1, ndet, t1, ndet, &
                       0.0_dp, m2, npair)
      do s = 1, n
         do rr = 1, n
            do q = 1, n
               do p = 1, n
                  dm2(p, q, rr, s) = m2(q + (p - 1)*n, rr + (s - 1)*n)
               end do
            end do
         end do
      end do
      deallocate (m2, ci_flat)

      ! (df|ea) laid out as w(a, e, d, f), so that phi' is one product per
      ! determinant against the transposed double excitation.
      allocate (w(n, n, n, n))
      do f = 1, n
         do d = 1, n
            do e = 1, n
               do a = 1, n
                  w(a, e, d, f) = eri(d, f, e, a)
               end do
            end do
         end do
      end do

      ! Blocked over beta strings. A block holds t2(pq, I, rs) = (E_pq E_rs
      ! Psi)_I for its determinants I, and r(x, I) the three kets the bra side
      ! is contracted with: phi_ac, phi'_ac and E_ac Psi itself.
      per_block = int(min(int(nb, int64), max(1_int64, BLOCK_BYTES/per_string)))
      allocate (t2(npair, na*per_block, npair), r(3*npair, na*per_block))
      allocate (g(npair, 3*npair, npair), h(npair, 3*npair))
      g = 0.0_dp
      h = 0.0_dp

      do first = 1, nb, per_block
         last = min(first + per_block - 1, nb)
         width = na*(last - first + 1)

         ! Threaded over the pairs: a block can hold as few beta strings as
         ! there are threads, which is the axis `excitations_block` splits on
         ! itself, and its own regions run on one thread inside this one.
         !$omp parallel do default(shared) schedule(dynamic)
         do rs = 1, npair
            call excitations_block(t1(:, :, rs), alpha, beta, first, last, &
                                   t2(:, 1:width, rs))
         end do
         !$omp end parallel do

         !$omp parallel default(shared) private(col, tt, v, phi, phi2, e, c, x, ia, ib)
         allocate (tt(npair, npair), v(n, n, npair), phi(n, n), phi2(n, n))
         !$omp do schedule(static)
         do col = 1, width
            tt = t2(:, col, :)
            ! phi(a,c) = sum_{e,df} tt(a, e, df) (ce|df)
            call pic_dgemm_x("N", "T", n, n, n*npair, 1.0_dp, tt, n, eri, n, &
                             0.0_dp, phi, n)
            ! phi'(a,c) = sum_{e,df} (df|ea) tt(e, c, df)
            do x = 1, npair
               do c = 1, n
                  do e = 1, n
                     v(c, e, x) = tt(e + (c - 1)*n, x)
                  end do
               end do
            end do
            call pic_dgemm_x("N", "T", n, n, n*npair, 1.0_dp, w, n, v, n, &
                             0.0_dp, phi2, n)
            r(1:npair, col) = reshape(phi, [npair])
            r(npair + 1:2*npair, col) = reshape(phi2, [npair])
            ia = mod(col - 1, na) + 1
            ib = first + (col - 1)/na
            r(2*npair + 1:3*npair, col) = t1(ia, ib, :)
         end do
         !$omp end do
         deallocate (tt, v, phi, phi2)
         !$omp end parallel

         ! g(pq, x, rs) += sum_I (E_pq E_rs Psi)_I r(x, I), for pq <= rs only:
         ! the other half follows from the commutator below. Each rs owns its
         ! slice of the output, so the pairs split across threads without a
         ! reduction; the longest slices go first.
         !$omp parallel do default(shared) schedule(dynamic)
         do rs = npair, 1, -1
            call pic_dgemm_x("N", "T", rs, 3*npair, width, 1.0_dp, t2(1, 1, rs), &
                             npair, r, 3*npair, 1.0_dp, g(1, 1, rs), npair)
         end do
         !$omp end parallel do
         ! h(pq, x) += sum_I (E_pq Psi)_I r(x, I), with `t1` read as the
         ! (n_det, n_pair) matrix it is, from this block's first determinant.
         call pic_dgemm_x("T", "T", npair, 3*npair, width, 1.0_dp, t1(1, first, 1), &
                          ndet, r, 3*npair, 1.0_dp, h, npair)
      end do
      deallocate (t1, t2, r, w)

      ! The half not contracted: E_pq E_rs = E_rs E_pq + delta_qr E_ps
      ! - delta_ps E_rq, so for pq > rs
      !     g(pq, x, rs) = g(rs, x, pq) + delta_qr h(ps, x) - delta_ps h(rq, x).
      !$omp parallel do default(shared) private(p, q, rr, s, pq, x) schedule(static)
      do rs = 1, npair
         rr = mod(rs - 1, n) + 1
         s = (rs - 1)/n + 1
         do x = 1, 3*npair
            do pq = rs + 1, npair
               g(pq, x, rs) = g(rs, x, pq)
            end do
            ! delta_qr: q = rr, any p
            do p = 1, n
               pq = p + (rr - 1)*n
               if (pq > rs) g(pq, x, rs) = g(pq, x, rs) + h(p + (s - 1)*n, x)
            end do
            ! delta_ps: p = s, any q
            do q = 1, n
               pq = s + (q - 1)*n
               if (pq > rs) g(pq, x, rs) = g(pq, x, rs) - h(rr + (q - 1)*n, x)
            end do
         end do
      end do
      !$omp end parallel do
      deallocate (h)

      ! <Psi| E_ij E_kl |v> = sum_I (E_lk E_ji Psi)_I v_I = g((l,k), v, (j,i))
      allocate (dm3(n, n, n, n, n, n), f3ca(n, n, n, n, n, n), f3ac(n, n, n, n, n, n))
      do c = 1, n
         do a = 1, n
            x = a + (c - 1)*n
            do l = 1, n
               do k = 1, n
                  kl = l + (k - 1)*n
                  do j = 1, n
                     do i = 1, n
                        ji = j + (i - 1)*n
                        f3ca(i, j, k, l, a, c) = g(kl, x, ji)
                        f3ac(i, j, k, l, a, c) = g(kl, npair + x, ji)
                        dm3(i, j, k, l, a, c) = g(kl, 2*npair + x, ji)
                     end do
                  end do
               end do
            end do
         end do
      end do
      deallocate (g)
   end subroutine nevpt_density_matrices

   pure function gigabytes(bytes) result(text)
      !! A byte count as gigabytes, one decimal
      real(dp), intent(in) :: bytes
      character(len=32) :: text
      write (text, "(f0.1)") bytes/1.0e9_dp
      if (text(1:1) == ".") text = "0"//text
   end function gigabytes

end module mqc_nevpt_densities
