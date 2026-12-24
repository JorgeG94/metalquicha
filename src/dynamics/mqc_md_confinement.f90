!! A soft wall that keeps a warm cluster from evaporating
module mqc_md_confinement
   !! A sphere about the centre of mass, free inside and harmonic outside. It
   !! is for a cluster in vacuum; a periodic system has nowhere to evaporate to.
   use pic_types, only: dp
   implicit none
   private

   public :: add_confinement

contains

   pure subroutine add_confinement(coordinates, masses, radius, force_constant, energy, gradient)
      !! The wall's energy, and its pull added to a gradient. Atomic units.
      !!
      !! The pull on the centre of mass is shared out by mass, so the wall moves
      !! with the cluster and gives it no net force.
      real(dp), intent(in) :: coordinates(:, :)     !! (3, n_atoms)
      real(dp), intent(in) :: masses(:)
      real(dp), intent(in) :: radius
      real(dp), intent(in) :: force_constant        !! Hartree/Bohr^2
      real(dp), intent(out) :: energy
      real(dp), intent(inout) :: gradient(:, :)     !! (3, n_atoms)

      real(dp) :: centre(3), arm(3), total(3)
      real(dp) :: distance
      real(dp) :: pull(3, size(masses))
      integer :: i

      energy = 0.0_dp
      pull = 0.0_dp
      centre = matmul(coordinates, masses)/sum(masses)
      do i = 1, size(masses)
         arm = coordinates(:, i) - centre
         distance = norm2(arm)
         if (distance <= radius) cycle
         energy = energy + 0.5_dp*force_constant*(distance - radius)**2
         pull(:, i) = force_constant*(distance - radius)*arm/distance
      end do
      total = sum(pull, dim=2)
      do i = 1, size(masses)
         gradient(:, i) = gradient(:, i) + pull(:, i) - total*masses(i)/sum(masses)
      end do
   end subroutine add_confinement

end module mqc_md_confinement
