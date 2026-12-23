!! Newton's equations, and the thermostats that act beside them
module mqc_md_integrator
   !! Takes a gradient and moves the atoms, and knows nothing about where the
   !! gradient came from: no MPI, no deck, no quantum chemistry. Atomic units
   !! throughout -- Bohr, Hartree, electron masses, `hbar/E_h`.
   !!
   !! A step is `md_first_half`, a new gradient at the moved coordinates, and
   !! `md_second_half`:
   !!
   !!   * no thermostat: velocity Verlet
   !!   * Langevin: the BAOAB splitting, B. Leimkuhler and C. Matthews,
   !!     J. Chem. Phys. 138, 174102 (2013)
   !!   * Bussi: velocity Verlet, then the stochastic velocity rescaling of
   !!     G. Bussi, D. Donadio and M. Parrinello, J. Chem. Phys. 126, 014101
   !!     (2007)
   !!
   !! The centre of mass stays at rest. Overall rotation is left alone: it is
   !! three thermal degrees of freedom of a molecule in the gas phase.
   use pic_types, only: dp
   use mqc_calculation_keywords, only: MD_THERMOSTAT_NONE, MD_THERMOSTAT_LANGEVIN, &
                                       MD_THERMOSTAT_BUSSI
   use mqc_md_random, only: md_random_t
   use mqc_physical_constants, only: KB_HARTREE
   implicit none
   private

   public :: md_state_t
   public :: md_propagator_t
   public :: md_draw_velocities
   public :: md_first_half, md_second_half
   public :: md_kinetic_energy, md_temperature, md_conserved_energy
   public :: md_degrees_of_freedom

   type :: md_state_t
      !! Where the trajectory is. All of it, but for the gradient, goes in a
      !! restart file.
      integer :: step = 0
      real(dp) :: time = 0.0_dp
      real(dp), allocatable :: coordinates(:, :)  !! (3, n_atoms)
      real(dp), allocatable :: velocities(:, :)   !! (3, n_atoms)
      real(dp), allocatable :: gradient(:, :)     !! (3, n_atoms), dE/dx: minus the force
      real(dp), allocatable :: masses(:)          !! (n_atoms)
      real(dp) :: potential = 0.0_dp
      real(dp) :: thermostat_work = 0.0_dp
         !! Energy the thermostat has put in since the trajectory began;
         !! negative when it has taken heat out.
      type(md_random_t) :: random
   end type md_state_t

   type :: md_propagator_t
      !! How the trajectory moves
      real(dp) :: timestep = 0.0_dp
      integer :: thermostat = MD_THERMOSTAT_NONE  !! One of `MD_THERMOSTAT_*`
      real(dp) :: temperature = 0.0_dp            !! The thermostat's, Kelvin
      real(dp) :: relaxation_time = 0.0_dp
         !! Positive wherever there is a thermostat. The friction of Langevin
         !! is its inverse; for Bussi it is the decay time of the kinetic
         !! energy's deviation.
   end type md_propagator_t

contains

   pure function md_degrees_of_freedom(n_atoms) result(ndof)
      !! `3N - 3`: the centre of mass does not move
      integer, intent(in) :: n_atoms
      integer :: ndof

      ndof = 3*n_atoms - 3
   end function md_degrees_of_freedom

   pure function md_kinetic_energy(state) result(kinetic)
      type(md_state_t), intent(in) :: state
      real(dp) :: kinetic

      integer :: i

      kinetic = 0.0_dp
      do i = 1, size(state%masses)
         kinetic = kinetic + 0.5_dp*state%masses(i)*sum(state%velocities(:, i)**2)
      end do
   end function md_kinetic_energy

   pure function md_temperature(state) result(temperature)
      !! Instantaneous kinetic temperature, Kelvin
      type(md_state_t), intent(in) :: state
      real(dp) :: temperature

      temperature = 2.0_dp*md_kinetic_energy(state)/ &
                    (real(md_degrees_of_freedom(size(state%masses)), dp)*KB_HARTREE)
   end function md_temperature

   pure function md_conserved_energy(state) result(conserved)
      !! What an exact integrator would hold constant, Hartree
      !!
      !! The total energy, less what the thermostat has put in. Its drift is
      !! the integration error whether or not there is a thermostat.
      type(md_state_t), intent(in) :: state
      real(dp) :: conserved

      conserved = state%potential + md_kinetic_energy(state) - state%thermostat_work
   end function md_conserved_energy

   pure subroutine remove_drift(state)
      !! Bring the centre of mass to rest
      type(md_state_t), intent(inout) :: state

      real(dp) :: drift(3)
      integer :: i

      drift = matmul(state%velocities, state%masses)/sum(state%masses)
      do i = 1, size(state%masses)
         state%velocities(:, i) = state%velocities(:, i) - drift
      end do
   end subroutine remove_drift

   subroutine md_draw_velocities(state, temperature)
      !! Maxwell-Boltzmann velocities, at exactly the temperature asked for
      !!
      !! Exactly, because the draw is rescaled once the drift is out: a single
      !! draw for a small molecule would otherwise land tens of per cent away.
      type(md_state_t), intent(inout) :: state
      real(dp), intent(in) :: temperature   !! Kelvin

      real(dp) :: drawn
      integer :: i, k

      if (.not. allocated(state%velocities)) allocate (state%velocities(3, size(state%masses)))
      state%velocities = 0.0_dp
      if (temperature <= 0.0_dp) return

      do i = 1, size(state%masses)
         do k = 1, 3
            state%velocities(k, i) = state%random%normal()*sqrt(KB_HARTREE*temperature/state%masses(i))
         end do
      end do
      call remove_drift(state)

      drawn = md_temperature(state)
      if (drawn > 0.0_dp) state%velocities = state%velocities*sqrt(temperature/drawn)
   end subroutine md_draw_velocities

   subroutine md_first_half(state, propagator)
      !! Everything before the new gradient: coordinates end where it is wanted
      type(md_state_t), intent(inout) :: state
      type(md_propagator_t), intent(in) :: propagator

      real(dp) :: half

      half = 0.5_dp*propagator%timestep
      call kick(state, half)
      if (propagator%thermostat == MD_THERMOSTAT_LANGEVIN) then
         state%coordinates = state%coordinates + half*state%velocities
         call langevin_friction(state, propagator)
         state%coordinates = state%coordinates + half*state%velocities
      else
         state%coordinates = state%coordinates + propagator%timestep*state%velocities
      end if
   end subroutine md_first_half

   subroutine md_second_half(state, propagator)
      !! Everything after it: `state%gradient` must be the new one by now
      type(md_state_t), intent(inout) :: state
      type(md_propagator_t), intent(in) :: propagator

      call kick(state, 0.5_dp*propagator%timestep)
      if (propagator%thermostat == MD_THERMOSTAT_BUSSI) call bussi_rescale(state, propagator)

      state%step = state%step + 1
      state%time = state%time + propagator%timestep
   end subroutine md_second_half

   pure subroutine kick(state, dt)
      !! Change the velocities by the force over `dt`
      type(md_state_t), intent(inout) :: state
      real(dp), intent(in) :: dt

      integer :: i

      do i = 1, size(state%masses)
         state%velocities(:, i) = state%velocities(:, i) - dt*state%gradient(:, i)/state%masses(i)
      end do
   end subroutine kick

   subroutine langevin_friction(state, propagator)
      !! The Ornstein-Uhlenbeck part of BAOAB, exact over a whole step
      !!
      !! The drift is projected out of the result, which is the same process
      !! restricted to a centre of mass at rest.
      type(md_state_t), intent(inout) :: state
      type(md_propagator_t), intent(in) :: propagator

      real(dp) :: decay, spread, before
      integer :: i, k

      before = md_kinetic_energy(state)
      decay = exp(-propagator%timestep/propagator%relaxation_time)
      do i = 1, size(state%masses)
         spread = sqrt((1.0_dp - decay**2)*KB_HARTREE*propagator%temperature/state%masses(i))
         do k = 1, 3
            state%velocities(k, i) = decay*state%velocities(k, i) + spread*state%random%normal()
         end do
      end do
      call remove_drift(state)
      state%thermostat_work = state%thermostat_work + md_kinetic_energy(state) - before
   end subroutine langevin_friction

   subroutine bussi_rescale(state, propagator)
      !! Scale every velocity by one stochastic factor
      !!
      !! Equation A7 of the paper, with the sign of the factor from A8. Does
      !! nothing to a system at rest, which has nothing to scale.
      type(md_state_t), intent(inout) :: state
      type(md_propagator_t), intent(in) :: propagator

      real(dp) :: before, decay, ratio, first, others, factor_squared, factor
      integer :: ndof, i

      call remove_drift(state)
      before = md_kinetic_energy(state)
      if (before <= 0.0_dp) return

      ndof = md_degrees_of_freedom(size(state%masses))
      decay = exp(-propagator%timestep/propagator%relaxation_time)
      ! Mean kinetic energy per degree of freedom at the target, over the
      ! kinetic energy there is.
      ratio = 0.5_dp*KB_HARTREE*propagator%temperature/before

      first = state%random%normal()
      others = 0.0_dp
      do i = 2, ndof
         others = others + state%random%normal()**2
      end do

      factor_squared = decay + ratio*(1.0_dp - decay)*(first**2 + others) &
                       + 2.0_dp*first*sqrt(decay*(1.0_dp - decay)*ratio)
      factor = sqrt(max(factor_squared, 0.0_dp))
      if (sqrt(decay) + first*sqrt((1.0_dp - decay)*ratio) < 0.0_dp) factor = -factor

      state%velocities = factor*state%velocities
      state%thermostat_work = state%thermostat_work + md_kinetic_energy(state) - before
   end subroutine bussi_rescale

end module mqc_md_integrator
