!! The EFP2 energy and gradient of rigid fragments, on terco
module mqc_terco_efp
   !! The terco counterpart of `run_czt_efp`, with its arguments and its units.
   !!
   !! terco keeps the potentials and the placed fragments on the device from one
   !! call to the next, so the context is kept as well: it is a module variable,
   !! reused while the potentials are the same ones, which in dynamics is every
   !! step after the first. `release_terco_efp` lets go of it.
   use, intrinsic :: iso_c_binding, only: c_int, c_double, c_ptr, c_char, &
                                                                             c_null_ptr, c_null_char, c_associated
   use pic_types, only: dp
   use pic_io, only: to_char
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_program_limits, only: N_EFP_TERMS
   use mqc_rigid_gradient, only: rigid_gradient_t, shift_rotational_gradient, spread_over_atoms
   use mqc_czt_efp_read, only: efp_fragment_t, read_efp_potential
   use mqc_terco_driver, only: select_device
   use trc_c_interfaces, only: trc_create, trc_destroy, trc_message, trc_efp_add_potential, &
                               trc_efp_set_fragments, trc_run_efp, trc_efp_energies, &
                               trc_efp_fragment_gradient, TRC_OK
   implicit none
   private

   public :: run_terco_efp
   public :: release_terco_efp

   integer, parameter :: MSG_LEN = 512   !! terco's message buffer

   type :: efp_session_t
      !! One terco context, and what it was given
      type(c_ptr) :: handle = c_null_ptr
      character(len=:), allocatable :: potentials(:)
         !! The files, one per fragment, as the caller named them
      integer, allocatable :: type_of(:)
         !! Which of `mass` a fragment has
      type(mass_t), allocatable :: mass(:)
         !! One per file read
   end type efp_session_t

   type :: mass_t
      !! The atoms' masses in one potential
      real(dp), allocatable :: atoms(:)   !! amu, in the potential's order
   end type mass_t

   type(efp_session_t), save :: session

contains

   subroutine run_terco_efp(potentials, fragment_sizes, fragment_atoms, coordinates, terms, &
                            error, gradient, atom_gradient)
      !! The interaction energy, and what each rigid fragment feels
      character(len=*), intent(in) :: potentials(:)     !! One file per fragment
      integer, intent(in) :: fragment_sizes(:)
      integer, intent(in) :: fragment_atoms(:, :)       !! (max atoms, fragments), 0-based
      real(dp), intent(in) :: coordinates(:, :)         !! (3, n_atoms), Bohr
      real(dp), intent(out) :: terms(N_EFP_TERMS)       !! Hartree, the total last
      type(error_t), intent(inout) :: error
      type(rigid_gradient_t), intent(out), optional :: gradient
         !! About each fragment's centre of mass
      real(dp), allocatable, intent(out), optional :: atom_gradient(:, :)
         !! (3, n_atoms), Hartree/Bohr

      real(c_double), allocatable :: placed(:, :), shift(:, :), turn(:, :), origin(:, :)
      real(c_double) :: energies(N_EFP_TERMS)
      type(rigid_gradient_t) :: rigid
      real(dp), allocatable :: spread_gradient(:, :), own(:, :)
      logical :: want_gradient
      integer :: k, i, a, n, at, natom

      terms = 0.0_dp
      n = size(potentials)
      want_gradient = present(gradient) .or. present(atom_gradient)
      call open_session(potentials, fragment_sizes, error)
      if (error%has_error()) return

      allocate (placed(3, sum(fragment_sizes(1:n))))
      at = 0
      do k = 1, n
         do i = 1, fragment_sizes(k)
            at = at + 1
            placed(:, at) = coordinates(:, fragment_atoms(i, k) + 1)
         end do
      end do

      call check_terco(trc_run_efp(session%handle, int(at, c_int), reshape(placed, [3*at]), &
                                   merge(1_c_int, 0_c_int, want_gradient)), error)
      if (error%has_error()) return
      call check_terco(trc_efp_energies(session%handle, energies), error)
      if (error%has_error()) return
      terms = energies
      if (.not. want_gradient) return

      allocate (shift(3, n), turn(3, n), origin(3, n))
      call check_terco(trc_efp_fragment_gradient(session%handle, int(n, c_int), shift, turn, &
                                                 origin), error)
      if (error%has_error()) return

      allocate (rigid%reference(3, n), rigid%rotational(3, n))
      allocate (spread_gradient(3, size(coordinates, 2)))
      rigid%translational = shift
      spread_gradient = 0.0_dp
      at = 0
      do k = 1, n
         natom = fragment_sizes(k)
         own = placed(:, at + 1:at + natom)
         rigid%reference(:, k) = centre_of_mass(own, session%mass(session%type_of(k))%atoms)
         rigid%rotational(:, k) = &
            shift_rotational_gradient(turn(:, k), shift(:, k), origin(:, k), rigid%reference(:, k))
         own = spread_over_atoms(own, rigid%translational(:, k), rigid%rotational(:, k), &
                                 rigid%reference(:, k))
         do i = 1, natom
            a = fragment_atoms(i, k) + 1
            spread_gradient(:, a) = spread_gradient(:, a) + own(:, i)
         end do
         at = at + natom
      end do
      if (present(gradient)) gradient = rigid
      if (present(atom_gradient)) call move_alloc(spread_gradient, atom_gradient)
   end subroutine run_terco_efp

   subroutine open_session(potentials, fragment_sizes, error)
      !! Give terco the potentials, unless it has these already
      character(len=*), intent(in) :: potentials(:)
      integer, intent(in) :: fragment_sizes(:)
      type(error_t), intent(inout) :: error

      type(efp_fragment_t) :: fragment
      integer, allocatable :: type_of(:)
      integer :: k, n, n_read, earlier

      n = size(potentials)
      if (.not. holds(potentials)) then
         call release_terco_efp()
         ! EFP runs on rank zero alone, which is also the first of its node.
         call select_device(0)
         call check_terco(trc_create(session%handle), error)
         if (error%has_error()) return

         allocate (type_of(n), session%mass(n))
         n_read = 0
         do k = 1, n
            if (len_trim(potentials(k)) == 0) then
               call error%set(ERROR_VALIDATION, "efp: a fragment carries no potential. "// &
                              "A mixed quantum/EFP system is not supported yet -- every "// &
                              "fragment needs one.")
               exit
            end if
            earlier = findloc(potentials(1:k - 1) == potentials(k), .true., dim=1)
            if (earlier > 0) then
               type_of(k) = type_of(earlier)
               cycle
            end if
            ! Read here too: terco reads everything but hands no mass back.
            call read_efp_potential(trim(potentials(k)), fragment, error)
            if (error%has_error()) exit
            n_read = n_read + 1
            type_of(k) = n_read
            session%mass(n_read)%atoms = fragment%mass(1:fragment%n_atoms)
            call fragment%destroy()
            call check_terco(trc_efp_add_potential(session%handle, &
                                                   trim(potentials(k))//c_null_char), error)
            if (error%has_error()) exit
         end do
         if (.not. error%has_error()) then
            call check_terco(trc_efp_set_fragments(session%handle, int(n, c_int), &
                                                   int(type_of, c_int)), error)
         end if
         if (error%has_error()) then
            call release_terco_efp()
            return
         end if
         session%type_of = type_of
         session%potentials = potentials
      end if

      do k = 1, n
         if (size(session%mass(session%type_of(k))%atoms) == fragment_sizes(k)) cycle
         call error%set(ERROR_VALIDATION, "efp: fragment "//to_char(k)//" has "// &
                        to_char(fragment_sizes(k))//" atoms in the deck but its potential "// &
                        "describes "//to_char(size(session%mass(session%type_of(k))%atoms)))
         return
      end do
   end subroutine open_session

   pure function holds(potentials) result(same)
      !! Whether the open context has these potentials, fragment by fragment
      character(len=*), intent(in) :: potentials(:)
      logical :: same

      same = allocated(session%potentials)
      if (same) same = size(session%potentials) == size(potentials)
      if (same) same = all(session%potentials == potentials)
   end function holds

   subroutine release_terco_efp()
      !! Free the device arrays. Safe without a context, and to call twice.
      integer(c_int) :: rc

      if (c_associated(session%handle)) rc = trc_destroy(session%handle)
      session%handle = c_null_ptr
      if (allocated(session%potentials)) deallocate (session%potentials)
      if (allocated(session%type_of)) deallocate (session%type_of)
      if (allocated(session%mass)) deallocate (session%mass)
   end subroutine release_terco_efp

   subroutine check_terco(rc, error)
      !! An error with terco's own message, unless `rc` says all is well
      integer(c_int), intent(in) :: rc
      type(error_t), intent(inout) :: error

      character(kind=c_char) :: msg_c(MSG_LEN)
      character(len=:), allocatable :: text
      integer :: i

      if (rc == TRC_OK) return
      text = ""
      if (c_associated(session%handle)) then
         if (trc_message(session%handle, msg_c, int(MSG_LEN, c_int)) == TRC_OK) then
            do i = 1, MSG_LEN
               if (msg_c(i) == c_null_char) exit
               text = text//msg_c(i)
            end do
         end if
      end if
      call error%set(ERROR_VALIDATION, "efp: terco failed (status "//to_char(int(rc))//"): "//text)
   end subroutine check_terco

   pure function centre_of_mass(points, mass) result(centre)
      !! Falls back on the centroid when the potential carries no mass
      real(dp), intent(in) :: points(:, :)     !! (3, n), Bohr
      real(dp), intent(in) :: mass(:)
      real(dp) :: centre(3)

      if (sum(mass) > 0.0_dp) then
         centre = matmul(points, mass)/sum(mass)
      else
         centre = sum(points, dim=2)/real(size(points, 2), dp)
      end if
   end function centre_of_mass

end module mqc_terco_efp
