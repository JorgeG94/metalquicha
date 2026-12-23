!! Projected atomic orbitals, the virtual space of a local correlation method
module mqc_czt_pao
   !! One virtual function per basis function: the basis function with
   !! everything outside the virtual space projected away.
   !!
   !!     |u> = N_u sum_a |a> <a|chi_u>,   P = C_vir C_vir^T S N
   !!
   !! They sit where their parent function sits, which is what makes a domain
   !! of them meaningful, and there are `nao` of them for `n_vir` dimensions,
   !! so every domain is linearly dependent to some degree and is brought to an
   !! orthonormal basis before anything is done in it.
   ! Built from the virtuals and not as `1 - C_occ C_occ^T S`. The two agree
   ! until the SCF drops nearly dependent functions; then the second still
   ! holds the directions that were dropped, and the correlation energy is that
   ! of a larger virtual space than the reference has. On a water dimer with
   ! four directions dropped that was 7.7e-4 hartree.
   use pic_types, only: dp
   use pic_blas_interfaces, only: pic_gemm
   use pic_lapack_interfaces, only: pic_syevd
   use mqc_error, only: error_t, ERROR_VALIDATION
   implicit none
   private

   public :: pao_set_t
   public :: build_paos
   public :: domain_orbitals

   real(dp), parameter :: VANISHING_NORM = 1.0e-6_dp
      !! A basis function whose virtual part is shorter than this is all
      !! occupied, and its PAO is set to zero rather than normalised.
   real(dp), parameter, public :: PAO_REDUNDANCY = 1.0e-8_dp
      !! Eigenvalues of a domain's PAO overlap at or below this are redundant
      !! directions. The PAOs are normalised, so it is a pure number.

   type :: pao_set_t
      !! Every PAO of a molecule, and the two matrices a domain is cut from
      real(dp), allocatable :: coeff(:, :)
         !! (nao, nao), column `u` the normalised PAO of basis function `u`
      real(dp), allocatable :: overlap(:, :)   !! (nao, nao), between PAOs
      real(dp), allocatable :: fock(:, :)      !! (nao, nao), between PAOs, hartree
   contains
      procedure :: destroy => pao_destroy
   end type pao_set_t

contains

   subroutine build_paos(c_vir, eps_vir, s_ao, paos)
      !! The PAOs of a virtual space, with their overlap and Fock matrices
      real(dp), intent(in) :: c_vir(:, :)    !! (nao, n_vir), canonical virtuals
      real(dp), intent(in) :: eps_vir(:)     !! (n_vir), hartree
      real(dp), intent(in) :: s_ao(:, :)     !! (nao, nao)
      type(pao_set_t), intent(out) :: paos

      real(dp), allocatable :: m(:, :), em(:, :)
      real(dp) :: norm
      integer :: nao, nv, u

      nao = size(c_vir, 1)
      nv = size(c_vir, 2)

      ! In the canonical virtual basis a PAO is a column of C_vir^T S, and the
      ! three matrices follow from that one.
      allocate (m(nv, nao), em(nv, nao))
      call pic_gemm(c_vir, s_ao, m, transa="T")
      do u = 1, nao
         norm = norm2(m(:, u))
         if (norm > VANISHING_NORM) then
            m(:, u) = m(:, u)/norm
         else
            m(:, u) = 0.0_dp
         end if
         em(:, u) = eps_vir*m(:, u)
      end do

      allocate (paos%coeff(nao, nao), paos%overlap(nao, nao), paos%fock(nao, nao))
      call pic_gemm(c_vir, m, paos%coeff)
      call pic_gemm(m, m, paos%overlap, transa="T")
      call pic_gemm(m, em, paos%fock, transa="T")
   end subroutine build_paos

   subroutine domain_orbitals(paos, domain, x, eps, error)
      !! Orthonormal orbitals spanning a domain of PAOs, diagonal in the Fock matrix
      !!
      !! Redundant combinations are removed here, at `PAO_REDUNDANCY`. Over
      !! every PAO of the molecule what is left has the dimension of the
      !! virtual space.
      type(pao_set_t), intent(in) :: paos
      integer, intent(in) :: domain(:)               !! PAO indices, 1-based
      real(dp), allocatable, intent(out) :: x(:, :)
         !! (size(domain), n_kept), coefficients over the domain's PAOs
      real(dp), allocatable, intent(out) :: eps(:)   !! (n_kept), hartree, ascending
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: s(:, :), values(:), half(:, :), work(:, :), f(:, :)
      integer :: n, kept, first, i, info

      n = size(domain)
      allocate (values(n))
      s = paos%overlap(domain, domain)
      call pic_syevd(s, values, jobz="V", uplo="U", info=info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "PAO domain: the overlap would not diagonalise")
         return
      end if
      kept = count(values > PAO_REDUNDANCY)
      if (kept == 0) then
         call error%set(ERROR_VALIDATION, "PAO domain: no virtual function is left in it")
         return
      end if

      ! Ascending, so the ones that go are the leading columns.
      first = n - kept
      allocate (half(n, kept), work(n, kept), f(kept, kept), eps(kept), x(n, kept))
      do i = 1, kept
         half(:, i) = s(:, first + i)/sqrt(values(first + i))
      end do
      call pic_gemm(paos%fock(domain, domain), half, work)
      call pic_gemm(half, work, f, transa="T")
      call pic_syevd(f, eps, jobz="V", uplo="U", info=info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "PAO domain: the Fock matrix would not diagonalise")
         return
      end if
      call pic_gemm(half, f, x)
   end subroutine domain_orbitals

   subroutine pao_destroy(this)
      !! Release the three matrices
      class(pao_set_t), intent(inout) :: this

      if (allocated(this%coeff)) deallocate (this%coeff)
      if (allocated(this%overlap)) deallocate (this%overlap)
      if (allocated(this%fock)) deallocate (this%fock)
   end subroutine pao_destroy

end module mqc_czt_pao
