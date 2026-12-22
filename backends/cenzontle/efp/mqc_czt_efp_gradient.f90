!! The gradient of the EFP2 interaction energy
module mqc_czt_efp_gradient
   !! What each rigid fragment feels, as the derivative of the energy with
   !! respect to shifting it and turning it.
   !!
   !! **By differences of the energy.** Every term is differenced at once and
   !! kept apart, in the slot order `N_EFP_TERMS` fixes, so an analytic
   !! derivative of one term has a reference of its own.
   !!
   !! Both kinds of derivative are taken about the point the fragment's
   !! translation puts the potential's origin at, since a placed point is
   !! `stored + translation` and `rotate_fragment` turns `stored` about zero.
   !! `mqc_rigid_gradient` moves the result to another point.
   use pic_types, only: dp
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_program_limits, only: N_EFP_TERMS
   use mqc_czt_efp_read, only: efp_fragment_t
   use mqc_czt_efp_rotate, only: rotate_fragment
   use mqc_czt_efp_energy, only: efp_energy_t, efp_interaction_energy
   implicit none
   private

   public :: efp_numerical_gradient
   public :: efp_term_values

   real(dp), parameter, public :: EFP_GRADIENT_STEP = 1.0e-3_dp
      !! Bohr for a shift and radian for a turn

contains

   pure function efp_term_values(energy) result(terms)
      !! The energy's terms in the slot order `N_EFP_TERMS` fixes
      type(efp_energy_t), intent(in) :: energy
      real(dp) :: terms(N_EFP_TERMS)

      terms = [energy%electrostatics, energy%polarization, energy%exchange_repulsion, &
               energy%dispersion, energy%charge_transfer, energy%total]
   end function efp_term_values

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

      integer, parameter :: N_POINTS = 4
      real(dp), parameter :: OFFSET(N_POINTS) = [-2.0_dp, -1.0_dp, 1.0_dp, 2.0_dp]
      real(dp), parameter :: WEIGHT(N_POINTS) = [1.0_dp, -8.0_dp, 8.0_dp, -1.0_dp]/12.0_dp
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
