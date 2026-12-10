!! Mayer bond orders over a converged ab initio density
module mqc_czt_bond_orders
   !! What this is, and what it is not.
   !!
   !! Mayer's bond order is a property of the density and the overlap: the
   !! block of `D S` spanning two atoms, squared and summed. It needs no
   !! parameters, no reference molecule and no distance criterion, so it says
   !! what the wave function that was just converged thinks the bonding is --
   !! in the basis it was converged in, which is the one thing it does depend
   !! on.
   !!
   !! Three things in this tree are called bond orders and none of them agree
   !! beyond a trend:
   !!
   !!   * **these**, from the ab initio density in the AO basis;
   !!   * the **xTB Wiberg-Mayer** orders (`mqc_method_xtb`), from a
   !!     semi-empirical Hamiltonian in its own minimal basis. Cheap enough to
   !!     drive a fragmentation search, which is what they are for;
   !!   * the **QUAO kinetic** bond orders (`mqc_czt_quao`), Ruedenberg's
   !!     definition in the orthonormal quasi-atomic basis, which is a
   !!     different quantity rather than a different approximation to this one.
   !!
   !! Comparing the first two on a system small enough to afford both is the
   !! reason this exists: it says whether the cheap ranking can be trusted.
   !!
   !! **Wiberg's index is here too, in Lowdin's basis.** Wiberg's order is
   !! this sum of squares in an *orthonormal* basis, where `S` is the identity
   !! and the product collapses. Computed over non-orthogonal AOs it is not
   !! Wiberg's quantity and not anybody else's, so that is never done:
   !! `wiberg_bond_orders` orthogonalises symmetrically first, which is the
   !! usual meaning of a Wiberg index out of an ab initio calculation. Over
   !! the quasi-atomic basis, which is orthonormal by construction,
   !! `mqc_czt_quao`'s `population_bond_order` is the same sum.
   use pic_types, only: dp
   use pic_logger, only: logger => global_logger
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_czt_integrals, only: czt_molecule_t
   use mqc_czt_charges, only: ao_to_atom
   use mqc_population_analysis, only: mayer_atomic_bond_orders, &
                                      mayer_atomic_bond_orders_open_shell, &
                                      mayer_atomic_valences, lowdin_density, &
                                      identity_overlap
   implicit none
   private

   public :: mayer_bond_orders
   public :: mayer_bond_orders_open_shell
   public :: wiberg_bond_orders
   public :: wiberg_bond_orders_open_shell
   public :: mayer_valences
   public :: print_mayer_report
   public :: scheme_bond_orders
   public :: bond_order_heading

   ! Pairs weaker than this are not printed. Not a cutoff on the numbers --
   ! the JSON carries the whole matrix -- only on the table, which is
   ! unreadable at N^2 rows and where everything below a tenth is either a
   ! weak interaction the table cannot rank or basis-set noise.
   real(dp), parameter :: REPORT_THRESHOLD = 0.1_dp

contains

   subroutine mayer_bond_orders(mol, density, overlap, orders, error)
      !! B_AB from a closed-shell total density
      !!
      !! `density` is the *total* density, which for a restricted build
      !! already carries its factor of two. An unrestricted density must not
      !! come through here even summed -- see `mayer_bond_orders_open_shell`.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: density(:, :), overlap(:, :)
      real(dp), allocatable, intent(out) :: orders(:, :)
      type(error_t), intent(inout) :: error

      integer, allocatable :: owner(:)

      call ao_to_atom(mol, owner)
      call mayer_atomic_bond_orders(owner, mol%natm, density, overlap, orders, error)
   end subroutine mayer_bond_orders

   subroutine mayer_bond_orders_open_shell(mol, density_alpha, density_beta, overlap, &
                                           orders, error)
      !! B_AB from two spin densities, which is not the closed-shell formula
      !!
      !! It reduces to it when the two are equal, so this is the general entry
      !! and the other is the cheaper special case rather than a different
      !! definition.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: density_alpha(:, :), density_beta(:, :)
      real(dp), intent(in) :: overlap(:, :)
      real(dp), allocatable, intent(out) :: orders(:, :)
      type(error_t), intent(inout) :: error

      integer, allocatable :: owner(:)

      call ao_to_atom(mol, owner)
      call mayer_atomic_bond_orders_open_shell(owner, mol%natm, density_alpha, &
                                               density_beta, overlap, orders, error)
   end subroutine mayer_bond_orders_open_shell

   subroutine wiberg_bond_orders(mol, density, overlap, orders, error)
      !! W_AB = sum_{mu in A, nu in B} (S^1/2 D S^1/2)_mu,nu^2, closed shell
      !!
      !! Wiberg's index in Lowdin's orthonormal basis. `density` is the total
      !! density, as for `mayer_bond_orders`.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: density(:, :), overlap(:, :)
      real(dp), allocatable, intent(out) :: orders(:, :)
      type(error_t), intent(inout) :: error

      integer, allocatable :: owner(:)
      real(dp), allocatable :: lowdin(:, :)

      call lowdin_density(density, overlap, lowdin, error)
      if (error%has_error()) return
      call ao_to_atom(mol, owner)
      call mayer_atomic_bond_orders(owner, mol%natm, lowdin, &
                                    identity_overlap(size(lowdin, 1)), orders, error)
   end subroutine wiberg_bond_orders

   subroutine wiberg_bond_orders_open_shell(mol, density_alpha, density_beta, overlap, &
                                            orders, error)
      !! The same index from two spin densities, summed over spin and doubled
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: density_alpha(:, :), density_beta(:, :)
      real(dp), intent(in) :: overlap(:, :)
      real(dp), allocatable, intent(out) :: orders(:, :)
      type(error_t), intent(inout) :: error

      integer, allocatable :: owner(:)
      real(dp), allocatable :: lowdin_a(:, :), lowdin_b(:, :)

      call lowdin_density(density_alpha, overlap, lowdin_a, error)
      call lowdin_density(density_beta, overlap, lowdin_b, error)
      if (error%has_error()) return
      call ao_to_atom(mol, owner)
      call mayer_atomic_bond_orders_open_shell(owner, mol%natm, lowdin_a, lowdin_b, &
                                               identity_overlap(size(lowdin_a, 1)), &
                                               orders, error)
   end subroutine wiberg_bond_orders_open_shell

   subroutine scheme_bond_orders(mol, scheme, density, overlap, orders, error, density_beta)
      !! The bond orders `properties.bond_orders.scheme` names, 'mayer' or
      !! 'wiberg_lowdin'
      !!
      !! Without `density_beta`, `density` is the closed-shell total density.
      !! With it, `density` is the alpha density and the open-shell formula of
      !! the scheme is used. Any other scheme is refused in `error` by name.
      type(czt_molecule_t), intent(in) :: mol
      character(len=*), intent(in) :: scheme
      real(dp), intent(in) :: density(:, :), overlap(:, :)
      real(dp), allocatable, intent(out) :: orders(:, :)
      type(error_t), intent(inout) :: error
      real(dp), intent(in), optional :: density_beta(:, :)

      select case (trim(scheme))
      case ("mayer")
         if (present(density_beta)) then
            call mayer_bond_orders_open_shell(mol, density, density_beta, overlap, orders, error)
         else
            call mayer_bond_orders(mol, density, overlap, orders, error)
         end if
      case ("wiberg_lowdin")
         if (present(density_beta)) then
            call wiberg_bond_orders_open_shell(mol, density, density_beta, overlap, orders, error)
         else
            call wiberg_bond_orders(mol, density, overlap, orders, error)
         end if
      case default
         call error%set(ERROR_VALIDATION, "unknown bond order scheme '"//trim(scheme)// &
                        "'; expected 'mayer' or 'wiberg_lowdin'.")
      end select
   end subroutine scheme_bond_orders

   function bond_order_heading(scheme) result(heading)
      !! The scheme's name as `print_mayer_report` prints it
      character(len=*), intent(in) :: scheme
      character(len=:), allocatable :: heading

      select case (trim(scheme))
      case ("wiberg_lowdin")
         heading = "Wiberg (Lowdin basis)"
      case default
         heading = "Mayer"
      end select
   end function bond_order_heading

   subroutine mayer_valences(orders, valences)
      !! V_A = sum_{B /= A} B_AB
      !!
      !! Re-exported from `mqc_population_analysis` so a caller that has the
      !! matrix from here does not have to reach past this module for the one
      !! line that sums it.
      real(dp), intent(in) :: orders(:, :)
      real(dp), allocatable, intent(out) :: valences(:)

      call mayer_atomic_valences(orders, valences)
   end subroutine mayer_valences

   subroutine print_mayer_report(orders, valences, element_symbols, threshold, scheme)
      !! The bonded pairs, then the valence each atom's orders add up to
      !!
      !! Printed whatever the verbosity, like every other analysis a deck asks
      !! for by name: a run that was asked for bond orders and says nothing has
      !! reported that it found no bonds.
      real(dp), intent(in) :: orders(:, :)
      real(dp), intent(in) :: valences(:)
      character(len=*), intent(in) :: element_symbols(:)
      real(dp), intent(in), optional :: threshold   !! Weakest pair to print
      character(len=*), intent(in), optional :: scheme
         !! Which definition these are, for the heading. Absent is Mayer's.

      character(len=160) :: line
      character(len=16) :: label, partner
      real(dp) :: cutoff
      integer :: natm, iatom, jatom, shown

      cutoff = REPORT_THRESHOLD
      if (present(threshold)) cutoff = threshold
      natm = size(valences)

      call logger%info("")
      if (present(scheme)) then
         call logger%info("  ==== "//trim(scheme)//" bond orders ====")
      else
         call logger%info("  ==== Mayer bond orders =================================")
      end if
      call logger%info("")
      ! The basis is not named here because this routine does not know it; the
      ! header of the calculation does. It matters: a Mayer order moves with
      ! the basis, if far less violently than a Mulliken charge.
      write (line, "(4x,a,f6.2,a)") "pairs above ", cutoff, ":"
      call logger%info(trim(line))
      shown = 0
      do iatom = 1, natm
         do jatom = iatom + 1, natm
            if (orders(iatom, jatom) < cutoff) cycle
            write (label, "(a,i0)") trim(adjustl(element_symbols(iatom)))//" ", iatom
            write (partner, "(a,i0)") trim(adjustl(element_symbols(jatom)))//" ", jatom
            write (line, "(6x,a8,a3,a8,f12.4)") label, "--", partner, &
               orders(iatom, jatom)
            call logger%info(trim(line))
            shown = shown + 1
         end do
      end do
      if (shown == 0) call logger%info("      none")

      call logger%info("")
      call logger%info("     atom         valence")
      do iatom = 1, natm
         write (label, "(a,i0)") trim(adjustl(element_symbols(iatom)))//" ", iatom
         write (line, "(4x,a8,f12.4)") label, valences(iatom)
         call logger%info(trim(line))
      end do
      call logger%info("")
   end subroutine print_mayer_report

end module mqc_czt_bond_orders
