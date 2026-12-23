!! Pair natural orbitals
module mqc_czt_pno
   !! Compresses one pair's virtual space to the natural orbitals of its own
   !! approximate density.
   !!
   !! From the semicanonical amplitudes `T = -K/(e_a + e_b - f_ii - f_jj)`,
   !!
   !!     D = (T~^t T + T~ T^t)/(1 + delta_ij),   T~ = 2 T - T^t
   !!
   !! is diagonalised, natural orbitals occupied by no more than the threshold
   !! are dropped, and the rest are rotated to diagonalise the Fock matrix
   !! again. What the dropped ones were worth is estimated by the
   !! semicanonical pair energy before minus after, and is added to the total.
   use pic_types, only: dp
   use pic_blas_interfaces, only: pic_gemm
   use pic_lapack_interfaces, only: pic_syevd
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_czt_lmp2, only: local_pair_t
   implicit none
   private

   public :: build_pair_pnos
   public :: semicanonical_energy

contains

   subroutine build_pair_pnos(x, eps, k, shift, threshold, pair, os_correction, &
                              ss_correction, error)
      !! Fill a pair with its natural orbitals, integrals and first amplitudes
      !!
      !! `pair%i`, `pair%j` and `pair%domain` are the caller's and are left
      !! alone. The corrections already count an off-diagonal pair twice.
      real(dp), intent(in) :: x(:, :)
         !! (n_domain, n), the domain's orthonormal orbitals over its PAOs
      real(dp), intent(in) :: eps(:)          !! (n), hartree
      real(dp), intent(in) :: k(:, :)         !! (n, n), `(ia|jb)` over them, `a` first
      real(dp), intent(in) :: shift           !! `f_ii + f_jj`, hartree
      real(dp), intent(in) :: threshold
         !! Natural orbitals occupied by this or less are dropped. Zero drops
         !! none, whatever the rounding makes of an occupation.
      type(local_pair_t), intent(inout) :: pair
      real(dp), intent(out) :: os_correction, ss_correction   !! hartree
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: t(:, :), tt(:, :), d(:, :), occupation(:), keep(:, :)
      real(dp), allocatable :: f(:, :), work(:, :), rotate(:, :), eps_kept(:)
      real(dp) :: e_os, e_ss, e_os_kept, e_ss_kept, weight
      integer :: n, kept, a, b, info

      os_correction = 0.0_dp
      ss_correction = 0.0_dp
      n = size(eps)
      weight = 2.0_dp
      if (pair%i == pair%j) weight = 1.0_dp

      allocate (t(n, n))
      call semicanonical_amplitudes(k, eps, shift, t)

      if (threshold <= 0.0_dp) then
         ! Nothing to drop, so the natural orbitals would only be a rotation
         ! of what the pair already has.
         pair%n_virtual = n
         pair%x = x
         pair%eps = eps
         pair%k = k
         call move_alloc(t, pair%t)
         return
      end if

      allocate (tt(n, n), d(n, n), occupation(n))
      tt = 2.0_dp*t - transpose(t)
      call pic_gemm(tt, t, d, transa="T")
      call pic_gemm(tt, t, d, transb="T", beta=1.0_dp)
      if (pair%i == pair%j) d = 0.5_dp*d
      call pic_syevd(d, occupation, jobz="V", uplo="U", info=info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "pair natural orbitals: the pair density "// &
                        "would not diagonalise")
         return
      end if

      ! Ascending, so the ones kept are the trailing columns.
      kept = count(occupation > threshold)
      pair%n_virtual = kept
      allocate (keep(n, kept), f(kept, kept), eps_kept(kept), rotate(n, kept))
      keep = d(:, n - kept + 1:n)
      if (kept > 0) then
         do b = 1, kept
            do a = 1, kept
               f(a, b) = sum(keep(:, a)*eps*keep(:, b))
            end do
         end do
         call pic_syevd(f, eps_kept, jobz="V", uplo="U", info=info)
         if (info /= 0) then
            call error%set(ERROR_VALIDATION, "pair natural orbitals: the Fock matrix "// &
                           "would not diagonalise")
            return
         end if
         call pic_gemm(keep, f, rotate)
      end if

      if (allocated(pair%x)) deallocate (pair%x)
      if (allocated(pair%k)) deallocate (pair%k)
      if (allocated(pair%t)) deallocate (pair%t)
      allocate (pair%x(size(x, 1), kept), pair%k(kept, kept), pair%t(kept, kept))
      allocate (work(n, kept))
      if (kept > 0) then
         call pic_gemm(x, rotate, pair%x)
         call pic_gemm(k, rotate, work)
         call pic_gemm(rotate, work, pair%k, transa="T")
         call pic_gemm(t, rotate, work)
         call pic_gemm(rotate, work, pair%t, transa="T")
      end if
      call move_alloc(eps_kept, pair%eps)

      call semicanonical_energy(k, t, e_os, e_ss)
      call semicanonical_energy(pair%k, pair%t, e_os_kept, e_ss_kept)
      os_correction = weight*(e_os - e_os_kept)
      ss_correction = weight*(e_ss - e_ss_kept)
      ! Starting the iterations from the truncated space's own semicanonical
      ! amplitudes would do as well; the projected ones are already in hand and
      ! are what the correction above was measured against.
   end subroutine build_pair_pnos

   pure subroutine semicanonical_amplitudes(k, eps, shift, t)
      !! `-K/(e_a + e_b - shift)`
      real(dp), intent(in) :: k(:, :), eps(:)
      real(dp), intent(in) :: shift
      real(dp), intent(out) :: t(:, :)

      integer :: a, b

      do b = 1, size(eps)
         do a = 1, size(eps)
            t(a, b) = -k(a, b)/(eps(a) + eps(b) - shift)
         end do
      end do
   end subroutine semicanonical_amplitudes

   pure subroutine semicanonical_energy(k, t, e_os, e_ss)
      !! Both spin components of one ordered pair's energy, hartree
      real(dp), intent(in) :: k(:, :), t(:, :)
      real(dp), intent(out) :: e_os, e_ss

      integer :: a, b

      e_os = 0.0_dp
      e_ss = 0.0_dp
      do b = 1, size(k, 2)
         do a = 1, size(k, 1)
            e_os = e_os + k(a, b)*t(a, b)
            e_ss = e_ss + k(a, b)*(t(a, b) - t(b, a))
         end do
      end do
   end subroutine semicanonical_energy

end module mqc_czt_pno
