!! The energy gradient of rigid fragments
module mqc_rigid_gradient
   !! A rigid fragment has six coordinates, so its gradient is a vector for
   !! shifting it and a vector for turning it. This is that pair, one per
   !! fragment, and the two conversions a caller needs: to another reference
   !! point, and to a per-atom array.
   !!
   !! **Everything here is a gradient, `dE/dx`, never a force.** The force on a
   !! fragment is minus `translational` and the torque on it minus `rotational`.
   use pic_types, only: dp
   use mqc_math_utils, only: cross_product
   implicit none
   private

   public :: rigid_gradient_t
   public :: shift_rotational_gradient
   public :: spread_over_atoms

   type :: rigid_gradient_t
      !! One gradient per rigid fragment, in the order the fragments were given
      real(dp), allocatable :: translational(:, :)
         !! (3, n_fragments) `dE/dX`, Hartree/Bohr
      real(dp), allocatable :: rotational(:, :)
         !! (3, n_fragments) `dE/dw`, Hartree/radian: an active right-handed
         !! turn `v -> v + w x v` about `reference`, axes fixed in space
      real(dp), allocatable :: reference(:, :)
         !! (3, n_fragments) the point each is turned about, Bohr
   contains
      procedure :: destroy => rigid_gradient_destroy
   end type rigid_gradient_t

contains

   pure subroutine rigid_gradient_destroy(this)
      !! Release the arrays
      class(rigid_gradient_t), intent(inout) :: this

      if (allocated(this%translational)) deallocate (this%translational)
      if (allocated(this%rotational)) deallocate (this%rotational)
      if (allocated(this%reference)) deallocate (this%reference)
   end subroutine rigid_gradient_destroy

   pure function shift_rotational_gradient(rotational, translational, from, to) result(moved)
      !! The same rotational gradient taken about another point
      !!
      !! Turning about `to` is turning about `from` plus the shift that keeps
      !! `to` where it was, hence `t_to = t_from - (to - from) x g`.
      real(dp), intent(in) :: rotational(3)      !! About `from`
      real(dp), intent(in) :: translational(3)
      real(dp), intent(in) :: from(3), to(3)     !! Bohr
      real(dp) :: moved(3)

      moved = rotational - cross_product(to - from, translational)
   end function shift_rotational_gradient

   pure function spread_over_atoms(atoms, translational, rotational, reference) result(gradient)
      !! A per-atom array carrying one fragment's rigid gradient
      !!
      !! With `d_i` an atom's position from the unweighted centroid,
      !!
      !!     g_i = g/n + (J^-1 t) x d_i,    J = sum_i (|d_i|^2 - d_i d_i^T)
      !!
      !! the smallest array whose sum is `g` and whose moment is `t`, so a
      !! rigid-body integrator gets the exact force and torque back from it.
      !!
      !! **It is not a derivative with respect to one atom**, which a rigid
      !! fragment does not have. A single atom carries `g` alone, and atoms on
      !! one line carry `g` and no moment: neither has a `J` to invert.
      real(dp), intent(in) :: atoms(:, :)        !! (3, n), Bohr
      real(dp), intent(in) :: translational(3)
      real(dp), intent(in) :: rotational(3)      !! About `reference`
      real(dp), intent(in) :: reference(3)       !! Bohr
      real(dp) :: gradient(3, size(atoms, 2))

      real(dp), parameter :: SINGULAR = 1.0e-10_dp
         !! Of `det(J)` against `(tr J)^3`, below which the atoms are collinear
      real(dp) :: inertia(3, 3), centroid(3), arm(3), moment(3), turn(3)
      real(dp) :: det, trace
      integer :: i, k, n

      n = size(atoms, 2)
      centroid = sum(atoms, dim=2)/real(n, dp)
      inertia = 0.0_dp
      do i = 1, n
         arm = atoms(:, i) - centroid
         do k = 1, 3
            inertia(:, k) = inertia(:, k) - arm*arm(k)
            inertia(k, k) = inertia(k, k) + dot_product(arm, arm)
         end do
      end do

      moment = shift_rotational_gradient(rotational, translational, reference, centroid)
      trace = inertia(1, 1) + inertia(2, 2) + inertia(3, 3)
      det = dot_product(inertia(:, 1), cross_product(inertia(:, 2), inertia(:, 3)))
      turn = 0.0_dp
      if (det > SINGULAR*trace**3) then
         ! Cramer's rule on the columns of `J`.
         turn(1) = dot_product(moment, cross_product(inertia(:, 2), inertia(:, 3)))/det
         turn(2) = dot_product(inertia(:, 1), cross_product(moment, inertia(:, 3)))/det
         turn(3) = dot_product(inertia(:, 1), cross_product(inertia(:, 2), moment))/det
      end if

      do i = 1, n
         gradient(:, i) = translational/real(n, dp) + cross_product(turn, atoms(:, i) - centroid)
      end do
   end function spread_over_atoms

end module mqc_rigid_gradient
