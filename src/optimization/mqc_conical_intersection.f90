!! What says whether two states have met, and whether that is the lowest place
module mqc_conical_intersection
   !! A minimum-energy conical intersection is not a stationary point of either
   !! state, so the largest gradient component of a state says nothing about one.
   !! What vanishes there is the gap, and the part of the gradient that lies
   !! outside the branching plane: the plane of the two displacements that split
   !! the degeneracy to first order, spanned by the gradient difference and the
   !! interstate coupling `h_IJ`.
   !!
   !! No function here depends on the sign of the coupling, on which of the two
   !! states is called first, or on how a degenerate pair is mixed, because the
   !! plane they span does not.
   use pic_types, only: dp
   use mqc_physical_constants, only: HARTREE_TO_KCALMOL
   implicit none
   private

   public :: seam_gradient
   public :: penalty_gradient
   public :: projection_gradient
   public :: GAP_WEIGHT

   real(dp), parameter :: VANISHING_NORM = 1.0e-10_dp
      !! Hartree/Bohr. Shorter than this a vector gives no direction to project
      !! out; the bound DL-FIND uses for the same two vectors.

   real(dp), parameter :: GAP_WEIGHT = 9.0_dp
      !! How much of the projection method's step closes the gap, against one
      !! part that lowers the energy along the seam. DL-FIND's default ratio.

contains

   pure function seam_gradient(gradients, coupling) result(projected)
      !! The mean gradient of two states with the branching plane projected out
      !!
      !! Zero at a minimum-energy conical intersection.
      real(dp), intent(in) :: gradients(:, :, :)  !! (3, n_atoms, 2), Hartree/Bohr
      real(dp), intent(in) :: coupling(:, :)      !! (3, n_atoms), `h_IJ`, Hartree/Bohr
      real(dp) :: projected(size(coupling, 1), size(coupling, 2))

      real(dp) :: along_g(size(coupling, 1), size(coupling, 2))
      real(dp) :: along_h(size(coupling, 1), size(coupling, 2))

      along_g = unit_vector(gradients(:, :, 2) - gradients(:, :, 1))
      along_h = unit_vector(coupling - along_g*sum(along_g*coupling))
      projected = 0.5_dp*(gradients(:, :, 1) + gradients(:, :, 2))
      projected = projected - along_g*sum(along_g*projected) - along_h*sum(along_h*projected)
   end function seam_gradient

   pure function projection_gradient(energies, gradients, coupling) result(gradient)
      !! The gradient DL-FIND's projection method steps along
      !!
      !! `GAP_WEIGHT` times the gradient of `(E_2 - E_1)^2` over the length of
      !! the gradient difference, plus `seam_gradient`: Eqs. 5 to 8 of Keal,
      !! Koslowski and Thiel, Theor. Chem. Acc. 118, 837 (2007), scaled so that
      !! the second part keeps its units. It is not the gradient of any energy.
      real(dp), intent(in) :: energies(2)         !! Hartree
      real(dp), intent(in) :: gradients(:, :, :)  !! (3, n_atoms, 2), Hartree/Bohr
      real(dp), intent(in) :: coupling(:, :)      !! (3, n_atoms), `h_IJ`, Hartree/Bohr
      real(dp) :: gradient(size(coupling, 1), size(coupling, 2))

      gradient = seam_gradient(gradients, coupling) + &
                 GAP_WEIGHT*2.0_dp*(energies(2) - energies(1))* &
                 unit_vector(gradients(:, :, 2) - gradients(:, :, 1))
   end function projection_gradient

   pure function penalty_gradient(energies, gradients, strength, width) result(gradient)
      !! The gradient of the penalty function DL-FIND minimises
      !!
      !! `(E_1 + E_2)/2 + c_1 c_2^2 ln(1 + (E_2 - E_1)^2/c_2^2)`: Eq. 4 of Keal,
      !! Koslowski and Thiel, Theor. Chem. Acc. 118, 837 (2007).
      real(dp), intent(in) :: energies(2)         !! Hartree
      real(dp), intent(in) :: gradients(:, :, :)  !! (3, n_atoms, 2), Hartree/Bohr
      real(dp), intent(in) :: strength            !! `c_1`, 1/(kcal/mol)
      real(dp), intent(in) :: width               !! `c_2`, kcal/mol
      real(dp) :: gradient(size(gradients, 1), size(gradients, 2))

      real(dp) :: gap, pull

      gap = energies(2) - energies(1)
      pull = 2.0_dp*strength*HARTREE_TO_KCALMOL*gap/ &
             (1.0_dp + (gap*HARTREE_TO_KCALMOL/width)**2)
      gradient = (0.5_dp + pull)*gradients(:, :, 2) + (0.5_dp - pull)*gradients(:, :, 1)
   end function penalty_gradient

   pure function unit_vector(vector) result(normalised)
      !! `vector` over its Frobenius norm, or zero where it has no direction
      real(dp), intent(in) :: vector(:, :)
      real(dp) :: normalised(size(vector, 1), size(vector, 2))

      real(dp) :: length

      length = norm2(vector)
      normalised = 0.0_dp
      if (length > VANISHING_NORM) normalised = vector/length
   end function unit_vector

end module mqc_conical_intersection
