!! The xTB interface of a build without tblite.
module frg_xtb
   !! Same names as `frg_xtb_tblite.f90`, and a refusal in place of a calculation.
   use pic_types, only: dp, default_int
   use pic_error, only: error_t, ERROR_VALIDATION
   use frg_structure, only: structure_t
   implicit none
   private

   public :: xtb_available, xtb_bond_orders

contains

   pure function xtb_available() result(available)
      !! Whether this build can run xTB.
      logical :: available

      available = .false.
   end function xtb_available

   subroutine xtb_bond_orders(structure, total_charge, bond, order, atomic_charge, err)
      !! Refuse: this build has no tblite.
      type(structure_t), intent(in) :: structure
      integer(default_int), intent(in) :: total_charge
      integer(default_int), intent(in) :: bond(:, :)
      real(dp), allocatable, intent(out) :: order(:)
      real(dp), allocatable, intent(out) :: atomic_charge(:)
      type(error_t), intent(inout) :: err

      allocate (order(size(bond, 2)), atomic_charge(structure%n_atoms))
      order = 0.0_dp
      atomic_charge = real(total_charge, dp)*0.0_dp
      call err%set(ERROR_VALIDATION, "xTB was asked for, but this build has no tblite; "// &
                   "configure with -DFRG_WITH_TBLITE=ON")
   end subroutine xtb_bond_orders

end module frg_xtb
