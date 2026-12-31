!! Effective core potential integrals, over libfint's ECP entry points
module mqc_czt_ecp
   !! An ECP replaces an atom's core electrons with a potential, which buys two
   !! things at once: the core is gone from the SCF, and the potential can be
   !! fitted to reproduce a relativistic calculation. Below about the fourth
   !! row the second matters more than the first.
   !!
   !! **The integrals are libfint's own.** libcint has no ECP code at all. The
   !! `libcint_ecp_mol_*` routines take the whole molecule at once, which lets
   !! the shell pairs share their functions and radial grids; the shell-pair
   !! entry points give the same numbers and take many times longer.
   !!
   !! **How the potential reaches the library.** Not as an argument. libcint's
   !! entry points take `atm`, `bas`, `nbas` and `env` and nothing else, so
   !! PySCF's convention -- which libfint follows -- puts the ECP shells in
   !! `bas` after the orbital shells and records where in two otherwise unused
   !! `env` slots:
   !!
   !!     env(AS_ECPBAS_OFFSET) = the first ECP row, 0-based
   !!     env(AS_NECPBAS)       = how many there are
   !!
   !! `nbas` stays the orbital count. `mqc_czt_integrals` lays that out;
   !! this module only reads it.
   !!
   !! **What an ECP changes elsewhere, and this module does not do.** The
   !! nuclear charge an atom presents to everything else drops by the number of
   !! core electrons replaced, which changes the nuclear attraction, the nuclear
   !! repulsion and the electron count. Those belong to the molecule and the
   !! fragment respectively.
   use pic_types, only: dp
   ! Through `libcint_fortran`, the same shim the rest of this backend uses,
   ! rather than a hand-written `bind(C)` interface. The marshalling -- the env
   ! extent, the `bas` extent past `nbas`, the dims -- lives once in the shim
   ! instead of once per caller.
   use libcint_fortran, only: libcint_ecp_mol_t, libcint_ecp_mol_init, &
                              libcint_ecp_mol_parts, libcint_ecp_mol_matrix, &
                              libcint_ecp_mol_gradient, &
                              libcint_ecp_mol_atom_parts, &
                              libcint_ecp_mol_row_derivatives, &
                              LIBCINT_ATOM_OF
   use mqc_error, only: error_t, ERROR_VALIDATION
   implicit none
   private

   public :: ecp_matrix
   public :: ecp_deriv_matrix
   public :: ecp_gradient
   public :: ecp_on_atom
   public :: ecp_refuses_derivatives
   public :: ecp_refuses_auto_frozen_core
   public :: ECP_MAX_RADIAL_POWER

   integer, parameter :: ECP_MAX_RADIAL_POWER = 4
      !! Highest r exponent the integrals take, as an ECP file tabulates it: the
      !! potential itself carries r to this less two. `czt_molecule_t` refuses
      !! anything above it. No set in the bundle goes higher.

contains

   function ecp_refuses_auto_frozen_core(core_electrons, error) result(refused)
      !! Refuse an *automatically counted* frozen core when an ECP is present
      !!
      !! `core_orbital_count` counts filled shells below the valence one from the
      !! atomic number. An ECP has already removed a core, so those orbitals are
      !! not there to freeze and the count would silently freeze valence instead.
      !!
      !! The two cores are not the same size either -- iodine's def2-ECP replaces
      !! 28 electrons where the usual frozen core is 36 -- so this refuses rather
      !! than subtracting one from the other. An explicit `n_frozen_core` is
      !! honoured.
      integer, allocatable, intent(in) :: core_electrons(:)
      type(error_t), intent(inout) :: error
      logical :: refused

      refused = .false.
      if (.not. allocated(core_electrons)) return
      if (.not. any(core_electrons /= 0)) return

      refused = .true.
      call error%set(ERROR_VALIDATION, "a frozen core cannot be counted automatically "// &
                     "for a calculation with an effective core potential: the potential "// &
                     "has already replaced a core, and the two are not the same size -- "// &
                     "iodine's def2-ECP replaces 28 electrons where the usual frozen "// &
                     "core is 36. Set keywords.correlation.n_frozen_core explicitly, "// &
                     "or turn freeze_core off.")
   end function ecp_refuses_auto_frozen_core

   function ecp_refuses_derivatives(core_electrons, what, error) result(refused)
      !! Refuse an analytic second derivative when an ECP is present
      !!
      !! First derivatives of the potential are implemented (`ecp_gradient` and
      !! `ecp_deriv_matrix`) and every analytic gradient carries them. Second
      !! derivatives are not, although libfint has them
      !! (`libcint_ecp_mol_hessian`), so an analytic Hessian would be missing a
      !! term.
      !!
      !! **Why refuse rather than omit.** Every check a user can make passes: the
      !! SCF converges, the energy and the gradient agree with PySCF, and the
      !! Hessian is missing a term, so a frequency built from it looks like a
      !! physical result.
      integer, allocatable, intent(in) :: core_electrons(:)
      character(len=*), intent(in) :: what   !! Named in the message, e.g. "nuclear Hessian"
      type(error_t), intent(inout) :: error
      logical :: refused

      refused = .false.
      if (.not. allocated(core_electrons)) return
      if (.not. any(core_electrons /= 0)) return

      refused = .true.
      call error%set(ERROR_VALIDATION, "this calculation uses an effective core "// &
                     "potential, whose contribution to the "//what//" is not "// &
                     "implemented. Refused rather than returning a derivative "// &
                     "missing it. Energies and gradients are unaffected, and a "// &
                     "Hessian by differences of the gradient carries it in full.")
   end function ecp_refuses_derivatives

   subroutine ecp_table(nbas, natm, cartesian, atm, bas, env, table)
      !! What libfint wants to know about the molecule before any ECP integral
      integer, intent(in) :: nbas, natm
      logical, intent(in) :: cartesian
      integer, intent(in) :: atm(:, :)
      integer, intent(in) :: bas(:, :)     !! (BAS_SLOTS, nbas + necpbas)
      real(dp), intent(in) :: env(:)
      type(libcint_ecp_mol_t), intent(out) :: table

      logical :: ok

      call libcint_ecp_mol_init(table, atm, natm, bas, nbas, env,.not. cartesian, ok)
      ! Only a radial power out of range, and the molecule was refused for that.
      if (.not. ok) error stop "an ECP with an unsupported radial power reached its integrals"
   end subroutine ecp_table

   subroutine ecp_matrix(nao, nbas, natm, cartesian, atm, bas, env, necpbas, matrix)
      !! The ECP contribution to the core Hamiltonian, (nao, nao)
      !!
      !! Comes back zero when `necpbas` is zero, rather than refusing: the
      !! caller adds this unconditionally and a zero matrix is the right answer
      !! for a molecule no potential touches.
      !!
      !! **Plain arrays rather than `czt_molecule_t`**:
      !! `molecule_core_hamiltonian` has to add this term, and taking the type
      !! here would make the two modules mutually dependent.
      !!
      !! `bas` is the table *with* the ECP rows appended, while `nbas` is the
      !! orbital count alone. Those disagreeing is the whole convention.
      integer, intent(in) :: nao, nbas, natm
      logical, intent(in) :: cartesian
      integer, intent(in) :: atm(:, :)
      integer, intent(in) :: bas(:, :)     !! (BAS_SLOTS, nbas + necpbas)
      real(dp), intent(in) :: env(:)
      integer, intent(in) :: necpbas
      real(dp), allocatable, intent(out) :: matrix(:, :)

      type(libcint_ecp_mol_t) :: table
      real(dp), allocatable :: mine(:, :)
      integer :: part

      allocate (matrix(nao, nao))
      matrix = 0.0_dp
      if (necpbas <= 0) return

      call ecp_table(nbas, natm, cartesian, atm, bas, env, table)

      !$omp parallel default(none) shared(table, matrix, nao) private(part, mine)
      allocate (mine(nao, nao))
      mine = 0.0_dp
      !$omp do schedule(dynamic)
      do part = 1, libcint_ecp_mol_parts(table)
         call libcint_ecp_mol_matrix(table, mine, part)
      end do
      !$omp end do nowait
      !$omp critical(ecp_matrix_sum)
      matrix = matrix + mine
      !$omp end critical(ecp_matrix_sum)
      deallocate (mine)
      !$omp end parallel
   end subroutine ecp_matrix

   subroutine ecp_gradient(nbas, natm, cartesian, atm, bas, env, necpbas, &
                           density, gradient)
      !! Add `sum_ij D_ij dU_ij/dR` for every atom, at a fixed density
      !!
      !! The whole derivative: an atom moves the functions on it and its own
      !! potential. Contracting inside the library stores no derivative matrix.
      integer, intent(in) :: nbas, natm
      logical, intent(in) :: cartesian
      integer, intent(in) :: atm(:, :)
      integer, intent(in) :: bas(:, :)     !! (BAS_SLOTS, nbas + necpbas)
      real(dp), intent(in) :: env(:)
      integer, intent(in) :: necpbas
      real(dp), intent(in) :: density(:, :)       !! (nao, nao), symmetric
      real(dp), intent(inout) :: gradient(:, :)   !! (3, natm), hartree/bohr, added to

      type(libcint_ecp_mol_t) :: table
      real(dp), allocatable :: mine(:, :)
      integer :: part

      if (necpbas <= 0) return

      call ecp_table(nbas, natm, cartesian, atm, bas, env, table)

      !$omp parallel default(none) shared(table, density, gradient, natm) private(part, mine)
      allocate (mine(3, natm))
      mine = 0.0_dp
      !$omp do schedule(dynamic)
      do part = 1, libcint_ecp_mol_parts(table)
         call libcint_ecp_mol_gradient(table, density, mine, part)
      end do
      !$omp end do nowait
      !$omp critical(ecp_gradient_sum)
      gradient = gradient + mine
      !$omp end critical(ecp_gradient_sum)
      deallocate (mine)
      !$omp end parallel
   end subroutine ecp_gradient

   pure function ecp_on_atom(nbas, necpbas, bas, atom) result(present_here)
      !! Whether `atom` (1-based) carries any of the ECP rows
      integer, intent(in) :: nbas, necpbas
      integer, intent(in) :: bas(:, :)     !! (BAS_SLOTS, nbas + necpbas)
      integer, intent(in) :: atom
      logical :: present_here
      integer :: row

      present_here = .false.
      do row = nbas + 1, nbas + necpbas
         ! `LIBCINT_ATOM_OF` is the row of `bas` itself, one-based, unlike the
         ! `env` slots; the atom it holds is zero-based.
         if (bas(LIBCINT_ATOM_OF, row) == atom - 1) present_here = .true.
      end do
   end function ecp_on_atom

   subroutine ecp_deriv_matrix(nbas, natm, cartesian, atm, bas, env, &
                               necpbas, atom, matrix)
      !! `<nabla mu| U |nu>`, the ECP's first-derivative integrals, (nao, nao, 3)
      !!
      !! `atom` zero takes `U` over every ECP centre; a 1-based atom takes that
      !! atom's potential alone, which is zero for an atom without one. The
      !! nabla acts on the electron, as in libcint's `ip` integrals, so the
      !! derivative with respect to the centre of `mu` is minus this.
      !!
      !! **Rows of functions on the potential's own atom are left out**, for
      !! that potential: the two move together, so the derivative by that atom
      !! subtracts from its potential's rows exactly what its functions' rows
      !! add. Both forms leave out the same numbers, so a derivative put
      !! together from the two is complete, and one form alone is not.
      !!
      !! Arguments are `ecp_matrix`'s without `nao`, which `matrix` already
      !! carries, and plain arrays for its reason.
      integer, intent(in) :: nbas, natm
      logical, intent(in) :: cartesian
      integer, intent(in) :: atm(:, :)
      integer, intent(in) :: bas(:, :)     !! (BAS_SLOTS, nbas + necpbas)
      real(dp), intent(in) :: env(:)
      integer, intent(in) :: necpbas
      integer, intent(in) :: atom
      real(dp), intent(out) :: matrix(:, :, :)

      type(libcint_ecp_mol_t) :: table
      real(dp), allocatable :: mine(:, :, :)
      integer :: centre, part, first, last

      matrix = 0.0_dp
      if (necpbas <= 0) return
      first = 1
      last = natm
      if (atom > 0) then
         if (.not. ecp_on_atom(nbas, necpbas, bas, atom)) return
         first = atom
         last = atom
      end if

      call ecp_table(nbas, natm, cartesian, atm, bas, env, table)

      !$omp parallel default(none) shared(table, matrix, first, last) &
      !$omp    private(centre, part, mine)
      allocate (mine(size(matrix, 1), size(matrix, 2), 3))
      mine = 0.0_dp
      do centre = first, last
         !$omp do schedule(dynamic)
         do part = 1, libcint_ecp_mol_atom_parts(table, centre)
            call libcint_ecp_mol_row_derivatives(table, centre, mine, part)
         end do
         !$omp end do nowait
      end do
      ! Minus: the library differentiates by the centre of the row.
      !$omp critical(ecp_deriv_matrix_sum)
      matrix = matrix - mine
      !$omp end critical(ecp_deriv_matrix_sum)
      deallocate (mine)
      !$omp end parallel
   end subroutine ecp_deriv_matrix

end module mqc_czt_ecp
