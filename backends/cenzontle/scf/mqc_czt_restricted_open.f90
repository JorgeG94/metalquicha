!! One set of orbitals out of a restricted open-shell SCF
module mqc_czt_restricted_open
   !! `run_czt_uhf` with `restricted_open` returns two sets of orbitals over the
   !! same three spaces, each diagonalising its own spin's Fock matrix. Among
   !! the alpha ones the doubly and the singly occupied orbitals are mixed, so
   !! neither set says which orbitals are which. What starts from an orbital
   !! list with occupations -- an active space, the quasi-atomic analysis --
   !! takes it from here.
   use pic_types, only: dp
   use pic_blas_interfaces, only: pic_gemm
   use pic_lapack_interfaces, only: pic_syev
   use pic_io, only: to_char
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_czt_rhf, only: rhf_result_t
   implicit none
   private

   public :: restricted_open_orbitals

   real(dp), parameter :: SPACE_TOL = 1.0e-6_dp
      !! How far the beta occupied orbitals may stick out of the alpha
      !! occupied ones, squared, before the result is not a restricted one

contains

   subroutine restricted_open_orbitals(scf, overlap, orbitals, error)
      !! Doubly occupied, singly occupied and virtual orbitals, in that order
      !!
      !! Each of the three blocks diagonalises the average of the two spins'
      !! Fock matrices within it, in ascending order of its eigenvalues. The
      !! average is the diagonal of Roothaan's effective matrix here and in
      !! PySCF.
      ! The energy does not decide those rotations, and two things read them:
      ! which doubly occupied orbitals are the chemical core, and which orbitals
      ! an active space given by counts takes.
      type(rhf_result_t), intent(in) :: scf
         !! From `run_czt_uhf` with `restricted_open`
      real(dp), intent(in) :: overlap(:, :)              !! (n_ao, n_ao)
      real(dp), allocatable, intent(out) :: orbitals(:, :)
         !! (n_ao, n_mo). The first `scf%n_occupied_beta` hold two electrons,
         !! those up to `scf%n_occupied` one
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: work(:, :), inside(:, :), values(:), projector(:, :)
      integer :: n_ao, n_mo, na, nb, info

      if (error%has_error()) return
      if (.not. allocated(scf%orbitals) .or. .not. allocated(scf%orbitals_beta)) then
         call error%set(ERROR_VALIDATION, "a restricted open-shell reference came "// &
                        "without the orbitals of both spins.")
         return
      end if
      n_ao = size(scf%orbitals, 1)
      n_mo = size(scf%orbitals, 2)
      na = scf%n_occupied
      nb = scf%n_occupied_beta

      ! The SCF leaves a spin with no occupied or no virtual orbital on the
      ! effective matrix's own eigenvectors, which are the ones wanted.
      if (nb == 0) then
         orbitals = scf%orbitals_beta
         return
      end if
      if (na == n_mo) then
         orbitals = scf%orbitals
         return
      end if

      ! U = Ca^T S Cb over the occupied orbitals
      allocate (work(n_ao, nb), inside(na, nb), projector(na, na), values(na))
      call pic_gemm(overlap, scf%orbitals_beta(:, 1:nb), work)
      call pic_gemm(scf%orbitals(:, 1:na), work, inside, transa="T")
      if (abs(sum(inside**2) - real(nb, dp)) > SPACE_TOL) then
         call error%set(ERROR_VALIDATION, "the beta occupied orbitals lie outside the "// &
                        "alpha ones by "//to_char(real(nb, dp) - sum(inside**2))// &
                        ", so this open-shell reference is not a restricted one.")
         return
      end if

      allocate (orbitals(n_ao, n_mo))
      orbitals(:, na + 1:) = scf%orbitals(:, na + 1:)
      orbitals(:, 1:nb) = scf%orbitals_beta(:, 1:nb)
      if (na > nb) then
         ! What of the alpha occupied space is not doubly occupied: the null
         ! space of U U^T, whose eigenvalues are nought and one.
         call pic_gemm(inside, inside, projector, transb="T")
         call pic_syev(projector, values, jobz="V", uplo="U", info=info)
         if (info /= 0) then
            call error%set(ERROR_VALIDATION, "the singly occupied orbitals could not "// &
                           "be separated (info = "//to_char(info)//").")
            return
         end if
         call pic_gemm(scf%orbitals(:, 1:na), projector(:, 1:na - nb), orbitals(:, nb + 1:na))
      end if

      call canonicalize(scf, overlap, orbitals(:, 1:nb), error)
      if (na > nb) call canonicalize(scf, overlap, orbitals(:, nb + 1:na), error)
      call canonicalize(scf, overlap, orbitals(:, na + 1:n_mo), error)
   end subroutine restricted_open_orbitals

   subroutine canonicalize(scf, overlap, block, error)
      !! Rotate one block of orbitals to diagonalise the spin-averaged Fock matrix
      !!
      !! `block` lies within the occupied or within the virtual space of
      !! either spin, where that spin's orbitals and energies are its Fock
      !! matrix, so none has to be built.
      type(rhf_result_t), intent(in) :: scf
      real(dp), intent(in) :: overlap(:, :)        !! (n_ao, n_ao)
      real(dp), intent(inout) :: block(:, :)       !! (n_ao, n_block)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: half(:, :), fock(:, :), values(:), turned(:, :)
      integer :: n, info

      if (error%has_error()) return
      n = size(block, 2)
      allocate (half(size(block, 1), n), fock(n, n), values(n), turned(size(block, 1), n))
      call pic_gemm(overlap, block, half)
      fock = 0.0_dp
      call add_spin(scf%orbitals, scf%orbital_energies)
      call add_spin(scf%orbitals_beta, scf%orbital_energies_beta)
      call pic_syev(fock, values, jobz="V", uplo="U", info=info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "the orbitals of a restricted open shell could "// &
                        "not be made canonical (info = "//to_char(info)//").")
         return
      end if
      call pic_gemm(block, fock, turned)
      block = turned

   contains

      subroutine add_spin(coeff, energies)
         !! Half of one spin's Fock matrix over the block
         real(dp), intent(in) :: coeff(:, :), energies(:)

         real(dp), allocatable :: inside(:, :), scaled(:, :)
         integer :: i

         allocate (inside(size(coeff, 2), n), scaled(size(coeff, 2), n))
         call pic_gemm(coeff, half, inside, transa="T")
         do i = 1, size(coeff, 2)
            scaled(i, :) = energies(i)*inside(i, :)
         end do
         call pic_gemm(inside, scaled, fock, transa="T", alpha=0.5_dp, beta=1.0_dp)
      end subroutine add_spin
   end subroutine canonicalize

end module mqc_czt_restricted_open
