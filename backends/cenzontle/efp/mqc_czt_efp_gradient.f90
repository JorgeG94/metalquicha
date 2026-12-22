!! The gradient of the EFP2 interaction energy
module mqc_czt_efp_gradient
   !! What each rigid fragment feels, as the derivative of the energy with
   !! respect to shifting it and turning it.
   !!
   !! `efp_gradient` is the one to call. Electrostatics and polarization
   !! (`mqc_czt_efp_multipole_gradient`), exchange repulsion and dispersion
   !! (`mqc_czt_efp_overlap_gradient`) are analytic; charge transfer is
   !! differenced one fragment pair at a time.
   !!
   !! `efp_numerical_gradient` differences the whole energy and is the reference
   !! the rest is held to. Both keep the terms apart, in the slot order
   !! `N_EFP_TERMS` fixes.
   !!
   !! Both kinds of derivative are taken about the point the fragment's
   !! translation puts the potential's origin at, since a placed point is
   !! `stored + translation` and `rotate_fragment` turns `stored` about zero.
   !! `mqc_rigid_gradient` moves the result to another point.
   use pic_types, only: dp
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_math_utils, only: cross_product
   use mqc_program_limits, only: N_EFP_TERMS
   use mqc_czt_efp_read, only: efp_fragment_t
   use mqc_czt_efp_rotate, only: rotate_fragment
   use mqc_czt_efp_energy, only: efp_energy_t, efp_interaction_energy
   use mqc_czt_efp_pair, only: charge_transfer
   use mqc_czt_efp_interaction, only: efp_system_t, build_efp_system
   use mqc_czt_efp_multipole_gradient, only: electrostatic_gradient, polarization_gradient
   use mqc_czt_efp_overlap_gradient, only: overlap_term_gradients
   implicit none
   private

   public :: efp_gradient
   public :: efp_numerical_gradient
   public :: efp_term_values

   real(dp), parameter, public :: EFP_GRADIENT_STEP = 5.0e-4_dp
      !! Bohr for a shift and radian for a turn
   ! Exchange repulsion sets it: `S^2 sqrt(-ln|S|)` has no bounded higher
   ! derivative where an orbital overlap passes through zero. Three waters
   ! 4.5 Bohr apart lose 2e-10 to that at 1e-3, 1e-11 here, and rounding
   ! takes over below 2.5e-4.

   integer, parameter :: N_POINTS = 4
   real(dp), parameter :: OFFSET(N_POINTS) = [-2.0_dp, -1.0_dp, 1.0_dp, 2.0_dp]
   real(dp), parameter :: WEIGHT(N_POINTS) = [1.0_dp, -8.0_dp, 8.0_dp, -1.0_dp]/12.0_dp
      !! The four-point central difference, per step

   integer, parameter :: ELECTROSTATICS = 1
   integer, parameter :: POLARIZATION = 2
   integer, parameter :: EXCHANGE = 3
   integer, parameter :: DISPERSION = 4
   integer, parameter :: TRANSFER = 5
      !! The slots of `N_EFP_TERMS`, whose last is the total

contains

   pure function efp_term_values(energy) result(terms)
      !! The energy's terms in the slot order `N_EFP_TERMS` fixes
      type(efp_energy_t), intent(in) :: energy
      real(dp) :: terms(N_EFP_TERMS)

      terms = [energy%electrostatics, energy%polarization, energy%exchange_repulsion, &
               energy%dispersion, energy%charge_transfer, energy%total]
   end function efp_term_values

   subroutine efp_gradient(fragments, translations, translational, rotational, error)
      !! The gradient of every term of `efp_interaction_energy`
      type(efp_fragment_t), intent(in) :: fragments(:)
         !! Already turned into place, as `efp_interaction_energy` takes them
      real(dp), intent(in) :: translations(:, :)   !! (3, n_fragments), Bohr
      real(dp), allocatable, intent(out) :: translational(:, :, :)
         !! (3, N_EFP_TERMS, n_fragments), Hartree/Bohr
      real(dp), allocatable, intent(out) :: rotational(:, :, :)
         !! (3, N_EFP_TERMS, n_fragments), Hartree/radian, about `translations`
      type(error_t), intent(inout) :: error

      type(efp_system_t) :: system
      real(dp) :: shift(3, N_EFP_TERMS), turn(3, N_EFP_TERMS), apart(3)
      integer :: n, a, b, term

      n = size(fragments)
      if (size(translations, 1) /= 3 .or. size(translations, 2) /= n) then
         call error%set(ERROR_VALIDATION, "efp: one translation per fragment is "// &
                        "needed, as (3, n_fragments)")
         return
      end if
      allocate (translational(3, N_EFP_TERMS, n), rotational(3, N_EFP_TERMS, n))
      translational = 0.0_dp
      rotational = 0.0_dp
      if (n < 2) return      ! a single fragment interacts with nothing

      call build_efp_system(fragments, translations, system, error)
      if (error%has_error()) return
      call electrostatic_gradient(system, translational(:, ELECTROSTATICS, :), &
                                  rotational(:, ELECTROSTATICS, :))
      call polarization_gradient(system, fragments, translational(:, POLARIZATION, :), &
                                 rotational(:, POLARIZATION, :), error)
      call system%destroy()
      if (error%has_error()) return

      do a = 1, n - 1
         do b = a + 1, n
            shift = 0.0_dp
            turn = 0.0_dp
            call overlap_term_gradients(fragments(a), fragments(b), translations(:, a), &
                                        translations(:, b), shift(:, EXCHANGE), &
                                        turn(:, EXCHANGE), shift(:, DISPERSION), &
                                        turn(:, DISPERSION), error)
            if (error%has_error()) return
            call numerical_transfer_gradient(fragments(a), fragments(b), translations(:, a), &
                                             translations(:, b), shift(:, TRANSFER), &
                                             turn(:, TRANSFER), error)
            if (error%has_error()) return
            ! Moving the pair as a whole changes nothing, which gives `b` its
            ! half from that of `a`.
            apart = translations(:, a) - translations(:, b)
            translational(:, :, a) = translational(:, :, a) + shift
            translational(:, :, b) = translational(:, :, b) - shift
            rotational(:, :, a) = rotational(:, :, a) + turn
            do term = 1, N_EFP_TERMS
               rotational(:, term, b) = rotational(:, term, b) - turn(:, term) &
                                        - cross_product(apart, shift(:, term))
            end do
         end do
      end do

      translational(:, N_EFP_TERMS, :) = sum(translational(:, 1:N_EFP_TERMS - 1, :), dim=2)
      rotational(:, N_EFP_TERMS, :) = sum(rotational(:, 1:N_EFP_TERMS - 1, :), dim=2)
   end subroutine efp_gradient

   subroutine numerical_transfer_gradient(frag_a, frag_b, translation_a, translation_b, &
                                          shift, turn, error)
      !! What the first fragment of a pair feels through the charge transfer, by
      !! moving it alone: 24 energies
      type(efp_fragment_t), intent(in) :: frag_a, frag_b
      real(dp), intent(in) :: translation_a(3), translation_b(3)   !! Bohr
      real(dp), intent(out) :: shift(3)   !! `dE/dX`, Hartree/Bohr
      real(dp), intent(out) :: turn(3)    !! `dE/dw`, Hartree/radian
      type(error_t), intent(inout) :: error

      real(dp), parameter :: H = EFP_GRADIENT_STEP
      type(efp_fragment_t) :: turned
      real(dp) :: at(3)
      integer :: axis, p

      shift = 0.0_dp
      turn = 0.0_dp
      if (.not. (frag_a%has_ctvec .and. frag_b%has_ctvec .and. &
                 frag_a%has_ctfok .and. frag_b%has_ctfok)) return
      do axis = 1, 3
         do p = 1, N_POINTS
            at = translation_a
            at(axis) = at(axis) + OFFSET(p)*H
            shift(axis) = shift(axis) + WEIGHT(p)/H &
                          *charge_transfer(frag_a, frag_b, at, translation_b, error)
            if (error%has_error()) return

            turned = frag_a
            call rotate_fragment(turned, axis_rotation(axis, OFFSET(p)*H), error)
            if (error%has_error()) return
            turn(axis) = turn(axis) + WEIGHT(p)/H &
                         *charge_transfer(turned, frag_b, translation_a, translation_b, error)
            if (error%has_error()) return
         end do
      end do
   end subroutine numerical_transfer_gradient

   subroutine efp_numerical_gradient(fragments, translations, translational, rotational, &
                                     error, step)
      !! Four-point central differences over every fragment's six coordinates
      !!
      !! 24 energies per fragment. Every fragment is moved, the last one
      !! included, although the two invariances of the energy would give it from
      !! the others: that they come out satisfied is then a check.
      type(efp_fragment_t), intent(in) :: fragments(:)
         !! Already turned into place, as `efp_interaction_energy` takes them
      real(dp), intent(in) :: translations(:, :)   !! (3, n_fragments), Bohr
      real(dp), allocatable, intent(out) :: translational(:, :, :)
         !! (3, N_EFP_TERMS, n_fragments), Hartree/Bohr
      real(dp), allocatable, intent(out) :: rotational(:, :, :)
         !! (3, N_EFP_TERMS, n_fragments), Hartree/radian, about `translations`
      type(error_t), intent(inout) :: error
      real(dp), intent(in), optional :: step
         !! Default `EFP_GRADIENT_STEP`

      type(efp_fragment_t), allocatable :: moved(:)
      real(dp), allocatable :: shifts(:, :)
      real(dp) :: h
      integer :: n, f, axis, p

      n = size(fragments)
      if (size(translations, 1) /= 3 .or. size(translations, 2) /= n) then
         call error%set(ERROR_VALIDATION, "efp: one translation per fragment is "// &
                        "needed, as (3, n_fragments)")
         return
      end if
      h = EFP_GRADIENT_STEP
      if (present(step)) h = step
      if (h <= 0.0_dp) then
         call error%set(ERROR_VALIDATION, "efp: the gradient's difference step must "// &
                        "be positive")
         return
      end if

      allocate (translational(3, N_EFP_TERMS, n), rotational(3, N_EFP_TERMS, n))
      translational = 0.0_dp
      rotational = 0.0_dp
      if (n < 2) return      ! a single fragment interacts with nothing

      allocate (moved(n), shifts(3, n))
      moved = fragments
      shifts = translations
      do f = 1, n
         do axis = 1, 3
            do p = 1, N_POINTS
               shifts(axis, f) = translations(axis, f) + OFFSET(p)*h
               translational(:, :, f) = translational(:, :, f) &
                                        + contribution(axis, WEIGHT(p)/h)
               shifts(axis, f) = translations(axis, f)
               if (error%has_error()) return

               ! From the undisturbed fragment every time, so that no rounding
               ! builds up over the turns.
               call rotate_fragment(moved(f), axis_rotation(axis, OFFSET(p)*h), error)
               if (error%has_error()) return
               rotational(:, :, f) = rotational(:, :, f) + contribution(axis, WEIGHT(p)/h)
               moved(f) = fragments(f)
               if (error%has_error()) return
            end do
         end do
      end do

   contains

      function contribution(row, factor) result(block)
         !! The displaced energy's share of one row, `(3, N_EFP_TERMS)`
         integer, intent(in) :: row
         real(dp), intent(in) :: factor
         real(dp) :: block(3, N_EFP_TERMS)

         block = 0.0_dp
         block(row, :) = factor*efp_term_values(efp_interaction_energy(moved, shifts, error))
      end function contribution

   end subroutine efp_numerical_gradient

   pure function axis_rotation(axis, angle) result(rot)
      !! The right-handed turn by `angle` about one coordinate axis
      integer, intent(in) :: axis       !! 1, 2 or 3
      real(dp), intent(in) :: angle     !! Radian
      real(dp) :: rot(3, 3)

      integer :: j, k

      j = mod(axis, 3) + 1
      k = mod(axis + 1, 3) + 1
      rot = 0.0_dp
      rot(axis, axis) = 1.0_dp
      rot(j, j) = cos(angle)
      rot(k, k) = cos(angle)
      rot(k, j) = sin(angle)
      rot(j, k) = -sin(angle)
   end function axis_rotation

end module mqc_czt_efp_gradient
