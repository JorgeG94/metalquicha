!! Bond orders and atomic charges from a GFN2-xTB single point, through tblite.
module frg_xtb
   !! The computed counterpart of the geometric rules: one tight-binding
   !! calculation on the whole structure.
   !!
   !! This file is compiled when the build has tblite; `frg_xtb_stub.f90`
   !! holds the same interface for a build without it.
   use pic_types, only: dp, default_int
   use pic_error, only: error_t, ERROR_GENERIC
   use frg_structure, only: structure_t
   use mctc_env, only: wp, error_type
   use mctc_io, only: structure_type, new
   use mctc_io_convert, only: aatoau
   use tblite_context_type, only: context_type
   use tblite_wavefunction, only: wavefunction_type, new_wavefunction
   use tblite_xtb_calculator, only: xtb_calculator
   use tblite_xtb_gfn2, only: new_gfn2_calculator
   use tblite_xtb_singlepoint, only: xtb_singlepoint
   use tblite_post_processing_list, only: post_processing_list, add_post_processing
   use tblite_results, only: results_type
   implicit none
   private

   public :: xtb_available, xtb_bond_orders

   real(wp), parameter :: ELECTRONIC_TEMPERATURE = 300.0_wp*3.166808578545117e-06_wp
      !! 300 K in Hartree, tblite's own default
   real(wp), parameter :: ACCURACY = 1.0_wp
      !! tblite's convergence scale; 1 is its default

contains

   pure function xtb_available() result(available)
      !! Whether this build can run xTB.
      logical :: available

      available = .true.
   end function xtb_available

   subroutine xtb_bond_orders(structure, total_charge, bond, order, atomic_charge, err)
      !! Wiberg-Mayer bond orders of the listed bonds and Mulliken charges of every atom.
      type(structure_t), intent(in) :: structure
      integer(default_int), intent(in) :: total_charge
         !! Charge of the whole structure
      integer(default_int), intent(in) :: bond(:, :)
         !! Atoms of each bond, shape `(2, n_bonds)`, 1-based
      real(dp), allocatable, intent(out) :: order(:)
         !! Bond order of each listed bond
      real(dp), allocatable, intent(out) :: atomic_charge(:)
         !! Partial charge of each atom, in electrons
      type(error_t), intent(inout) :: err

      type(structure_type) :: mol
      type(xtb_calculator) :: calc
      type(wavefunction_type) :: wfn
      type(context_type) :: ctx
      type(post_processing_list) :: pproc
      type(results_type) :: results
      type(error_type), allocatable :: tb_error
      real(wp), allocatable :: matrix(:, :), by_spin(:, :, :)
      real(wp) :: energy
      character(len=:), allocatable :: request
      integer :: n_unpaired
      integer(default_int) :: b

      ! An odd electron count is run as a doublet; anything else as a singlet.
      n_unpaired = int(modulo(sum(structure%z) - total_charge, 2_default_int))
      call new(mol, int(structure%z), real(structure%xyz, wp)*aatoau, &
               charge=real(total_charge, wp), uhf=n_unpaired)
      call new_gfn2_calculator(calc, mol, tb_error)
      if (allocated(tb_error)) then
         call err%set(ERROR_GENERIC, "xtb: "//tb_error%message)
         return
      end if
      request = "bond-orders"
      call add_post_processing(pproc, mol, request, tb_error)
      if (allocated(tb_error)) then
         call err%set(ERROR_GENERIC, "xtb: "//tb_error%message)
         return
      end if

      call new_wavefunction(wfn, mol%nat, calc%bas%nsh, calc%bas%nao, 1, ELECTRONIC_TEMPERATURE)
      energy = 0.0_wp
      call xtb_singlepoint(ctx, mol, calc, wfn, ACCURACY, energy, verbosity=0, &
                           results=results, post_process=pproc)
      if (ctx%failed()) then
         call err%set(ERROR_GENERIC, "xtb: the self-consistent charges did not converge")
         return
      end if

      ! tblite stores the orders per pair, or per pair and spin.
      if (allocated(results%dict)) then
         call results%dict%get_entry("bond-orders", matrix)
         if (.not. allocated(matrix)) then
            call results%dict%get_entry("bond-orders", by_spin)
            if (allocated(by_spin)) matrix = sum(by_spin, dim=3)
         end if
      end if
      if (.not. allocated(matrix)) then
         call err%set(ERROR_GENERIC, "xtb: tblite returned no bond orders")
         return
      end if

      allocate (order(size(bond, 2)))
      do b = 1, int(size(bond, 2), default_int)
         order(b) = real(matrix(bond(1, b), bond(2, b)), dp)
      end do
      atomic_charge = real(wfn%qat(:, 1), dp)
   end subroutine xtb_bond_orders

end module frg_xtb
