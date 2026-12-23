!! The C entry point that actually computes something
module mqc_capi_run
   !! Runs a calculation on a system handle, optionally with a supplied term
   !! list, across every rank of the session.
   !!
   !! This is where the three handles meet. A caller builds a system, builds or
   !! screens a term list, says what to compute in a JSON settings document,
   !! and hands all three over; the job's other ranks -- which have seen none
   !! of it -- are brought up to date and take part.
   !!
   !! **The settings travel as JSON text rather than as a struct.** Text has no
   !! field list to keep in step, where a broadcast `method_config_t` that
   !! missed one would leave the workers running a slightly different method
   !! than rank 0 asked for and still report a number. It also puts the workers
   !! through the same validator as any input deck.
   !!
   !! The system does *not* travel that way: it carries conventions -- the
   !! monomer padding, 0-based atoms against 1-based monomers -- that a
   !! document would have to re-derive on arrival.
   use, intrinsic :: iso_c_binding, only: c_int, c_double, c_char, c_ptr, &
                                                                             c_null_char, c_f_pointer, c_associated
   use pic_types, only: int64, default_int
   use mqc_capi_system, only: system_handle_t
   use mqc_capi_session, only: current_session
   use mqc_fraglist, only: fraglist_t
   use mqc_session, only: mqc_session_t
   use mqc_result_types, only: calculation_result_t
   use mqc_error, only: error_t
   use mqc_rigid_gradient, only: rigid_gradient_t
   use mqc_config_types, only: bond_t
   use mqc_bond_perception, only: missing_broken_bonds
   use mqc_capi_status, only: MQC_OK, MQC_FAIL, MQC_BAD_HANDLE
   implicit none
   private

   public :: mqc_run, mqc_run_last_error, mqc_run_fragment_gradient
   integer, parameter :: MESSAGE_LEN = 512
   character(len=MESSAGE_LEN), save :: last_message = ""
   type(rigid_gradient_t), save :: last_gradient
      !! What the most recent run's rigid fragments feel; empty after a run
      !! that had none

contains

   function mqc_run(system, terms, settings_len, settings, label_len, label, &
                    write_output, energy) result(status) bind(C, name="mqc_run")
      !! Compute, and give the caller back a number
      !!
      !! `terms` may be null, which means "generate the list yourself" -- the
      !! ordinary fragmented run, with distance screening and sorting. A list
      !! that *is* supplied is taken as given, in the order given, and must be
      !! closed under subsets; `run_calculation` refuses one that is not.
      !!
      !! `energy` is the total. The per-term breakdown is not returned; it goes
      !! to the fragment breakdown file, which is why `write_output` and the
      !! returned energy are independent rather than one switch.
      integer(c_int), value :: settings_len, label_len
      type(c_ptr), value :: system
      type(c_ptr), value :: terms  !! May be null: generate the list instead
      character(kind=c_char), intent(in) :: settings(settings_len)
      character(kind=c_char), intent(in) :: label(label_len)
      integer(c_int), value :: write_output
      real(c_double), intent(out) :: energy
      integer(c_int) :: status

      type(system_handle_t), pointer :: h
      type(fraglist_t), pointer :: list
      type(mqc_session_t), pointer :: session
      type(calculation_result_t) :: result
      type(error_t) :: error
      integer, allocatable :: supplied(:, :)
      integer(int64) :: n_supplied, iterm

      energy = 0.0_c_double
      call last_gradient%destroy()
      status = MQC_BAD_HANDLE
      if (.not. c_associated(system)) then
         last_message = "mqc_run: null system handle"
         return
      end if
      call c_f_pointer(system, h)

      ! A caller who never mentioned bonds is not a caller with no bonds, and
      ! the difference is invisible further down: `validate_system` audits the
      ! declared list against the geometry, and an empty list has nothing to
      ! audit. `bonds_declared` is the only place the distinction survives, so
      ! this is the only place the check can be made.
      if (.not. h%bonds_declared) then
         call refuse_undeclared_cuts(h, status)
         if (status /= MQC_OK) return
      end if

      session => current_session()
      if (.not. session%active) then
         last_message = "mqc_run: no session; call mqc_session_begin first"
         status = MQC_FAIL
         return
      end if

      ! An empty list still has to be an allocated array of some shape --
      ! `run_calculation` takes it by assumed shape, and n_supplied is what
      ! says how much of it means anything.
      if (c_associated(terms)) then
         call c_f_pointer(terms, list)
         n_supplied = list%n_terms
         allocate (supplied(max(list%n_terms, 1_int64), max(list%max_level, 1)))
         supplied = 0
         do iterm = 1, list%n_terms
            supplied(iterm, 1:list%max_level) = int(list%terms(iterm, 1:list%max_level))
         end do
      else
         n_supplied = 0
         allocate (supplied(1, 1))
         supplied = 0
      end if

      call session%run(chars_to_string(settings_len, settings), h%geom, &
                       supplied, n_supplied, chars_to_string(label_len, label), &
                       write_output /= 0_c_int, result, error)
      deallocate (supplied)

      if (error%has_error()) then
         last_message = error%get_message()
         status = MQC_FAIL
         return
      end if

      ! A failure inside a fragment lands on the result, not on the session
      ! error: the driver keeps going so it can report every bad term at the
      ! end rather than the first. Checking `error` alone would hand back
      ! whatever total had accumulated, as a success.
      if (result%has_error) then
         last_message = result%error%get_message()
         status = MQC_FAIL
         return
      end if

      if (result%has_fragment_gradient) last_gradient = result%fragment_gradient
      energy = real(result%energy%total(), c_double)
      status = MQC_OK
   end function mqc_run

   function mqc_run_fragment_gradient(capacity, translational, rotational, reference) &
      result(n_fragments) bind(C, name="mqc_run_fragment_gradient")
      !! Copy out the rigid-fragment gradient of the most recent run
      !!
      !! Returns how many fragments it holds: zero unless that run was an EFP2
      !! gradient which succeeded. Nothing is copied when `capacity` is less
      !! than that, so a caller may ask with zero first. Each array is
      !! `3*capacity` doubles, x, y, z contiguous per fragment, in the units
      !! `rigid_gradient_t` states. They are gradients, not forces.
      integer(c_int), value :: capacity
      real(c_double), intent(inout) :: translational(3, capacity)
      real(c_double), intent(inout) :: rotational(3, capacity)
      real(c_double), intent(inout) :: reference(3, capacity)
      integer(c_int) :: n_fragments

      integer :: n

      n_fragments = 0_c_int
      if (.not. allocated(last_gradient%translational)) return
      n = size(last_gradient%translational, 2)
      n_fragments = int(n, c_int)
      if (n > int(capacity)) return
      translational(:, 1:n) = real(last_gradient%translational, c_double)
      rotational(:, 1:n) = real(last_gradient%rotational, c_double)
      reference(:, 1:n) = real(last_gradient%reference, c_double)
   end function mqc_run_fragment_gradient

   subroutine mqc_run_last_error(buffer_len, buffer) bind(C, name="mqc_run_last_error")
      !! Copy the most recent failure message out as a C string
      integer(c_int), value :: buffer_len
      character(kind=c_char), intent(inout) :: buffer(buffer_len)

      integer :: n, i

      if (buffer_len <= 0) return
      n = min(len_trim(last_message), int(buffer_len) - 1)
      do i = 1, n
         buffer(i) = last_message(i:i)
      end do
      buffer(n + 1) = c_null_char
   end subroutine mqc_run_last_error

   subroutine refuse_undeclared_cuts(h, status)
      !! Refuse a partition that cuts bonds nobody declared
      !!
      !! Perception against an empty declared list, so every cross-monomer bond
      !! the geometry implies comes back as missing. Costs one `O(N^2)` sweep.
      type(system_handle_t), intent(in) :: h
      integer(c_int), intent(out) :: status

      type(bond_t), allocatable :: none(:)
      integer, allocatable :: missing_i(:), missing_j(:)
      integer :: n_missing

      status = MQC_OK
      if (h%geom%total_atoms <= 0 .or. h%geom%n_monomers <= 0) return

      allocate (none(0))
      call missing_broken_bonds(h%geom, none, 0, missing_i, missing_j, n_missing)
      deallocate (none)
      if (n_missing <= 0) return

      write (last_message, "(A,I0,A,I0,A,I0,A)") &
         "the monomers cut ", n_missing, " bond(s) that were never declared, "// &
         "starting with atoms ", missing_i(1), " and ", missing_j(1), &
         "; declare them with mqc_system_set_bonds so the fragments are capped, "// &
         "or set unchecked_input if the partition is deliberate"
      status = MQC_FAIL
   end subroutine refuse_undeclared_cuts

   pure function chars_to_string(n, chars) result(text)
      !! A C character array as a Fortran string
      !!
      !! Length-counted rather than null-terminated, so a JSON payload is never
      !! scanned for a terminator it might legitimately not carry.
      integer(c_int), intent(in) :: n
      character(kind=c_char), intent(in) :: chars(n)
      character(len=:), allocatable :: text

      integer :: i

      allocate (character(len=max(int(n), 0)) :: text)
      do i = 1, int(n)
         text(i:i) = chars(i)
      end do
   end function chars_to_string

end module mqc_capi_run
