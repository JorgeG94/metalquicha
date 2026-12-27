!! Abstract base module for quantum chemistry method implementations
module mqc_method_base
   !! Common interface every quantum chemistry method implements: energy,
   !! gradient and Hessian for a single fragment.
   use pic_types, only: dp
   use mqc_result_types, only: calculation_result_t
   use mqc_physical_fragment, only: physical_fragment_t
   implicit none
   private

   public :: qc_method_t  !! Abstract base type for all QC methods

   type, abstract :: qc_method_t
      !! Abstract base type for all quantum chemistry methods
   contains
      procedure(calc_energy_interface), deferred :: calc_energy    !! Energy calculation interface
      procedure(calc_gradient_interface), deferred :: calc_gradient  !! Gradient calculation interface
      procedure(calc_hessian_interface), deferred :: calc_hessian  !! Hessian calculation interface
      procedure :: try_analytic_hessian      !! The analytic Hessian, or nothing
      procedure :: expects_analytic_hessian  !! Whether one is likely, without computing
   end type qc_method_t

   abstract interface
      subroutine calc_energy_interface(this, fragment, result)
         !! Electronic energy of a molecular fragment
         import :: qc_method_t, calculation_result_t, physical_fragment_t
         implicit none
         class(qc_method_t), intent(in) :: this      !! Method instance
         type(physical_fragment_t), intent(in) :: fragment  !! Molecular fragment
         type(calculation_result_t), intent(out) :: result  !! Calculation results
      end subroutine calc_energy_interface

      subroutine calc_gradient_interface(this, fragment, result)
         !! Electronic energy and nuclear gradient of a molecular fragment
         import :: qc_method_t, calculation_result_t, physical_fragment_t
         implicit none
         class(qc_method_t), intent(in) :: this      !! Method instance
         type(physical_fragment_t), intent(in) :: fragment  !! Molecular fragment
         type(calculation_result_t), intent(out) :: result
      end subroutine calc_gradient_interface

      subroutine calc_hessian_interface(this, fragment, result)
         !! Electronic energy, nuclear gradient and Hessian of a molecular fragment
         import :: qc_method_t, calculation_result_t, physical_fragment_t
         implicit none
         class(qc_method_t), intent(in) :: this      !! Method instance
         type(physical_fragment_t), intent(in) :: fragment  !! Molecular fragment
         type(calculation_result_t), intent(out) :: result
      end subroutine calc_hessian_interface
   end interface

contains

   subroutine try_analytic_hessian(this, fragment, result)
      !! The analytic Hessian where there is one, and never finite differences
      !!
      !! Declined when it returns with neither `has_error` nor `has_hessian`;
      !! nothing else in `result` is then to be used. A caller that spreads
      !! displacements over MPI ranks asks here first. A method that overrides
      !! nothing has no analytic Hessian, and this declines at no cost.
      class(qc_method_t), intent(in) :: this
      type(physical_fragment_t), intent(in) :: fragment
      type(calculation_result_t), intent(out) :: result

      call result%reset()
      associate (unused => this, also_unused => fragment)
      end associate
   end subroutine try_analytic_hessian

   function expects_analytic_hessian(this, fragment) result(expected)
      !! Whether `calc_hessian` is likely to be analytic for this fragment
      !!
      !! An estimate for scheduling. The backend decides, some of it only after
      !! the SCF, so `.true.` may still end in finite differences: those are
      !! correct, and all taken by the rank that has the fragment.
      class(qc_method_t), intent(in) :: this
      type(physical_fragment_t), intent(in) :: fragment
      logical :: expected

      expected = .false.
      associate (unused => this, also_unused => fragment)
      end associate
   end function expects_analytic_hessian

end module mqc_method_base
