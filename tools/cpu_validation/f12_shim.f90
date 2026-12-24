!! libfint's Slater-geminal integrals for `ri_f12_reference.py`
module f12_shim
   !! PySCF's wheels are built without these kernels, so the reference reads
   !! them from libfint through this one C-callable routine. That script's
   !! docstring has the command that builds it.
   use, intrinsic :: iso_c_binding, only: c_int, c_double
   use cint_gen_f12, only: int2e_stg_sph, int2e_yp_sph
   use cint_workspace, only: cint_ws
   implicit none
   private
   public :: f12_fill

   integer, parameter :: SLICE_ENDS = 8   !! A first and a last shell for each of four indices

contains

   subroutine f12_fill(yukawa, slices, natm, nbas, n_env, atm, bas, env, offsets, &
                       n1, n2, n3, n4, out) bind(c)
      !! `(ij|k|kl)` over four half-open shell ranges, C order
      integer(c_int), value :: yukawa   !! 0 for exp(-zr), 1 for exp(-zr)/r
      integer(c_int), value :: natm, nbas, n_env, n1, n2, n3, n4
      integer(c_int), intent(in) :: slices(0:SLICE_ENDS - 1), offsets(0:nbas)
      integer(c_int), intent(in), target :: atm(0:6*natm - 1), bas(0:8*nbas - 1)
      real(c_double), intent(in), target :: env(0:n_env - 1)
      real(c_double), intent(out) :: out(0:n4 - 1, 0:n3 - 1, 0:n2 - 1, 0:n1 - 1)

      type(cint_ws), allocatable :: ws
      real(c_double), allocatable :: buf(:)
      integer :: i, j, k, l, a, b, c, d, m, pair, widest, ni, nj
      integer :: n(4), first(4), shls(4)
      logical :: has_value

      ni = slices(1) - slices(0)
      nj = slices(3) - slices(2)
      widest = maxval(offsets(1:) - offsets(:nbas - 1))
      out = 0.0_c_double
      !$omp parallel private(i, j, k, l, a, b, c, d, m, n, first, shls, has_value, buf, ws)
      allocate (ws)
      allocate (buf(widest**4))
      !$omp do schedule(dynamic)
      do pair = 0, ni*nj - 1
         i = slices(0) + pair/nj
         j = slices(2) + mod(pair, nj)
         do k = slices(4), slices(5) - 1
            do l = slices(6), slices(7) - 1
               shls = [i, j, k, l]
               n = offsets(shls + 1) - offsets(shls)
               first = offsets(shls) - offsets(slices(0::2))
               if (yukawa == 0) then
                  has_value = int2e_stg_sph(buf, n, shls, atm, natm, bas, nbas, env, ws)
               else
                  has_value = int2e_yp_sph(buf, n, shls, atm, natm, bas, nbas, env, ws)
               end if
               if (.not. has_value) cycle
               m = 0
               do d = 0, n(4) - 1
                  do c = 0, n(3) - 1
                     do b = 0, n(2) - 1
                        do a = 0, n(1) - 1
                           m = m + 1
                           out(first(4) + d, first(3) + c, first(2) + b, first(1) + a) = buf(m)
                        end do
                     end do
                  end do
               end do
            end do
         end do
      end do
      !$omp end do
      !$omp end parallel
   end subroutine f12_fill

end module f12_shim
