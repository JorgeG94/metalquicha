!! Newton's equations, and the thermostats and barostats that act beside them
module mqc_md_integrator
   !! Takes a gradient and moves the atoms, and knows nothing about where the
   !! gradient came from: no MPI, no deck, no quantum chemistry. Atomic units
   !! throughout -- Bohr, Hartree, electron masses, `hbar/E_h`.
   !!
   !! `md_prepare` once, with the first gradient in the state, and then the steps.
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
   !!   * Nose-Hoover: a chain of thermostats, half on either side of the step,
   !!     G. J. Martyna, M. E. Tuckerman, D. J. Tobias and M. L. Klein,
   !!     Mol. Phys. 87, 1117 (1996)
   !!   * Andersen: J. Chem. Phys. 72, 2384 (1980), each atom on its own
   !!   * Berendsen: J. Chem. Phys. 81, 3684 (1984). Brings a system to its
   !!     temperature or pressure; the fluctuations are those of no ensemble.
   !!
   !! and for the volume of a periodic cell, whose shape is kept:
   !!
   !!   * stochastic cell rescaling, M. Bernetti and G. Bussi, J. Chem. Phys.
   !!     153, 114107 (2020)
   !!   * the piston of the Martyna paper above, which gives constant enthalpy
   !!     alone and constant temperature with Nose-Hoover chains
   !!   * Berendsen
   !!
   !! Atoms in `state%bodies` move as rigid bodies. Every change of a velocity is
   !! made atom by atom and then projected on rigid motion, which leaves the
   !! force and torque of each body, and thermal velocities thermal. A body is
   !! not strained, so there is no barostat with them.
   !!
   !! The centre of mass stays at rest. Overall rotation is left alone: it is
   !! three thermal degrees of freedom of a molecule in the gas phase.
   use pic_types, only: dp
   use mqc_calculation_keywords, only: MD_THERMOSTAT_NONE, MD_THERMOSTAT_LANGEVIN, &
                                       MD_THERMOSTAT_BUSSI, MD_THERMOSTAT_NOSE_HOOVER, &
                                       MD_THERMOSTAT_ANDERSEN, MD_THERMOSTAT_BERENDSEN, &
                                       MD_BAROSTAT_NONE, MD_BAROSTAT_CRESCALE, &
                                       MD_BAROSTAT_MTTK, MD_BAROSTAT_BERENDSEN
   use mqc_md_random, only: md_random_t
   use mqc_md_rigid, only: rigid_bodies_t
   use mqc_periodic_cell, only: periodic_cell_t
   use mqc_physical_constants, only: KB_HARTREE
   implicit none
   private

   public :: md_state_t
   public :: md_propagator_t
   public :: md_prepare
   public :: md_draw_velocities
   public :: md_first_half, md_second_half
   public :: md_kinetic_energy, md_temperature, md_conserved_energy
   public :: md_pressure
   public :: target_temperature
   public :: md_degrees_of_freedom
   public :: md_state_freedom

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
      type(periodic_cell_t) :: cell
      real(dp) :: virial(3, 3) = 0.0_dp
         !! dE/d(strain) at `coordinates`, Hartree. Read only by a barostat and
         !! by `md_pressure`.
      logical :: has_virial = .false.
      real(dp) :: strain_rate = 0.0_dp
         !! Rate of change of the logarithm of the cell's edges: the velocity of
         !! the MTTK piston.
      real(dp) :: barostat_energy = 0.0_dp
         !! What the MTTK piston holds: its kinetic energy and `p V`.
      real(dp) :: barostat_work = 0.0_dp
         !! Energy the other two barostats have put in since the trajectory began
      real(dp) :: surface_work = 0.0_dp
         !! Sum of the jumps in the potential where the expansion's terms were
         !! chosen again. Whoever chooses them adds to it.
      real(dp), allocatable :: chain(:)
         !! Velocities of the Nose-Hoover thermostats on the atoms
      real(dp), allocatable :: piston_chain(:)
         !! Velocities of those on the MTTK piston
      type(md_random_t) :: random
      type(rigid_bodies_t) :: bodies
         !! Set for a system of rigid fragments, and then holding every atom.
         !! Not in a restart file.

      ! Only within a step, from its first half to its second.
      real(dp) :: step_strain = 0.0_dp   !! Change in the logarithm of the edges
      real(dp) :: trace_before = 0.0_dp  !! Trace of `virial` before it
   end type md_state_t

   type :: md_propagator_t
      !! How the trajectory moves
      real(dp) :: timestep = 0.0_dp
      integer :: thermostat = MD_THERMOSTAT_NONE  !! One of `MD_THERMOSTAT_*`
      real(dp) :: temperature = 0.0_dp            !! The thermostat's, Kelvin
      real(dp) :: relaxation_time = 0.0_dp
         !! Positive wherever there is a thermostat. The friction of Langevin
         !! is its inverse, as is the rate at which Andersen redraws an atom;
         !! for Bussi and Berendsen it is the decay time of the kinetic energy's
         !! deviation; for Nose-Hoover it is the period of the thermostat over
         !! `2 pi`.
      real(dp) :: final_temperature = -1.0_dp
         !! Kelvin, approached linearly over `ramp_steps` steps from step 0 and
         !! kept after. Negative: `temperature` throughout.
      integer :: ramp_steps = 0
      integer :: chain_length = 3                 !! Nose-Hoover thermostats
      integer :: barostat = MD_BAROSTAT_NONE      !! One of `MD_BAROSTAT_*`
      real(dp) :: pressure = 0.0_dp               !! The barostat's, Hartree/Bohr^3
      real(dp) :: barostat_time = 0.0_dp          !! Its relaxation time
      real(dp) :: compressibility = 0.0_dp
         !! Isothermal, Bohr^3/Hartree. Not read by MTTK.
   end type md_propagator_t

contains

   pure function md_degrees_of_freedom(n_atoms) result(ndof)
      !! `3N - 3`: the centre of mass does not move
      integer, intent(in) :: n_atoms
      integer :: ndof

      ndof = 3*n_atoms - 3
   end function md_degrees_of_freedom

   pure function md_state_freedom(state) result(ndof)
      !! The degrees of freedom the temperature is measured over
      type(md_state_t), intent(in) :: state
      integer :: ndof

      if (state%bodies%n > 0) then
         ndof = state%bodies%degrees_of_freedom() - 3
      else
         ndof = md_degrees_of_freedom(size(state%masses))
      end if
   end function md_state_freedom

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
                    (real(md_state_freedom(state), dp)*KB_HARTREE)
   end function md_temperature

   pure function md_conserved_energy(state) result(conserved)
      !! What an exact integrator would hold constant, Hartree
      !!
      !! The total energy, less what the thermostat and barostat have put in.
      !! Its drift is the integration error whatever the ensemble.
      type(md_state_t), intent(in) :: state
      real(dp) :: conserved

      conserved = state%potential + md_kinetic_energy(state) + state%barostat_energy &
                  - state%thermostat_work - state%barostat_work - state%surface_work
   end function md_conserved_energy

   pure function md_pressure(state) result(pressure)
      !! Instantaneous pressure, Hartree/Bohr^3. Needs a cell and a virial.
      type(md_state_t), intent(in) :: state
      real(dp) :: pressure

      pressure = (2.0_dp*md_kinetic_energy(state) - trace(state%virial)) &
                 /(3.0_dp*state%cell%volume())
   end function md_pressure

   pure function trace(matrix) result(total)
      real(dp), intent(in) :: matrix(3, 3)
      real(dp) :: total

      total = matrix(1, 1) + matrix(2, 2) + matrix(3, 3)
   end function trace

   pure function target_temperature(propagator, step) result(temperature)
      !! The thermostat's temperature during the step after `step`, Kelvin
      type(md_propagator_t), intent(in) :: propagator
      integer, intent(in) :: step
      real(dp) :: temperature

      temperature = propagator%temperature
      if (propagator%final_temperature < 0.0_dp .or. propagator%ramp_steps <= 0) return
      temperature = temperature + (propagator%final_temperature - temperature) &
                    *min(1.0_dp, real(step + 1, dp)/real(propagator%ramp_steps, dp))
   end function target_temperature

   subroutine md_prepare(state, propagator)
      !! Give the state what this propagator keeps in it
      !!
      !! What a restart brought is kept where it fits: chains of another length
      !! start from rest.
      type(md_state_t), intent(inout) :: state
      type(md_propagator_t), intent(in) :: propagator

      logical :: chains, piston

      chains = propagator%thermostat == MD_THERMOSTAT_NOSE_HOOVER
      piston = propagator%barostat == MD_BAROSTAT_MTTK
      call fit_chain(state%chain, chains, propagator%chain_length)
      call fit_chain(state%piston_chain, chains .and. piston, propagator%chain_length)
      if (.not. piston) state%strain_rate = 0.0_dp
      call hold_piston_energy(state, propagator)
   end subroutine md_prepare

   pure subroutine fit_chain(chain, wanted, length)
      !! `length` thermostats, or none
      real(dp), allocatable, intent(inout) :: chain(:)
      logical, intent(in) :: wanted
      integer, intent(in) :: length

      if (allocated(chain)) then
         if (wanted .and. size(chain) == length) return
         deallocate (chain)
      end if
      if (wanted) allocate (chain(length), source=0.0_dp)
   end subroutine fit_chain

   pure subroutine drift(state, dt)
      !! Move the coordinates over `dt` at the velocities they have
      !!
      !! A rigid body turns on the way, and its atoms' velocities with it.
      type(md_state_t), intent(inout) :: state
      real(dp), intent(in) :: dt

      if (state%bodies%n > 0) then
         call state%bodies%drift(state%coordinates, state%velocities, dt)
      else
         state%coordinates = state%coordinates + dt*state%velocities
      end if
   end subroutine drift

   pure subroutine keep_rigid(state)
      !! Leave the velocities of rigid bodies only what does not deform them
      type(md_state_t), intent(inout) :: state

      if (state%bodies%n > 0) call state%bodies%project(state%coordinates, state%velocities)
   end subroutine keep_rigid

   pure subroutine remove_drift(state)
      !! Bring the centre of mass to rest
      type(md_state_t), intent(inout) :: state

      real(dp) :: mean(3)
      integer :: i

      mean = matmul(state%velocities, state%masses)/sum(state%masses)
      do i = 1, size(state%masses)
         state%velocities(:, i) = state%velocities(:, i) - mean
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
      call keep_rigid(state)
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
      if (propagator%thermostat == MD_THERMOSTAT_NOSE_HOOVER) call nose_hoover(state, propagator)
      if (propagator%barostat == MD_BAROSTAT_MTTK) then
         call kick_piston(state, propagator, half)
         call kick_beside_piston(state, half)
         call drift_with_piston(state, propagator%timestep)
         return
      end if

      if (propagator%barostat /= MD_BAROSTAT_NONE) call choose_strain(state, propagator)
      call kick(state, half)
      if (propagator%thermostat == MD_THERMOSTAT_LANGEVIN .or. &
          propagator%barostat /= MD_BAROSTAT_NONE) then
         call drift(state, half)
         if (propagator%thermostat == MD_THERMOSTAT_LANGEVIN) call langevin_friction(state, propagator)
         if (propagator%barostat /= MD_BAROSTAT_NONE) call apply_strain(state)
         call drift(state, half)
      else
         call drift(state, propagator%timestep)
      end if
   end subroutine md_first_half

   subroutine md_second_half(state, propagator)
      !! Everything after it: `state%gradient` must be the new one by now, and
      !! `state%virial` with a barostat
      type(md_state_t), intent(inout) :: state
      type(md_propagator_t), intent(in) :: propagator

      real(dp) :: half

      half = 0.5_dp*propagator%timestep
      if (propagator%barostat == MD_BAROSTAT_MTTK) then
         call kick_beside_piston(state, half)
         call kick_piston(state, propagator, half)
      else
         call kick(state, half)
      end if

      select case (propagator%barostat)
      case (MD_BAROSTAT_CRESCALE, MD_BAROSTAT_BERENDSEN)
         ! The work done on the potential by the strain, from the virial on
         ! either side of it.
         state%barostat_work = state%barostat_work + 0.5_dp*state%step_strain* &
                               (state%trace_before + trace(state%virial))
      case default
         ! No barostat, or the piston, whose work is its own kinetic energy.
      end select

      select case (propagator%thermostat)
      case (MD_THERMOSTAT_BUSSI)
         call bussi_rescale(state, propagator)
      case (MD_THERMOSTAT_NOSE_HOOVER)
         call nose_hoover(state, propagator)
      case (MD_THERMOSTAT_ANDERSEN)
         call andersen_redraw(state, propagator)
      case (MD_THERMOSTAT_BERENDSEN)
         call berendsen_rescale(state, propagator)
      case default
         ! Langevin has acted already, in the middle of the step.
      end select
      call hold_piston_energy(state, propagator)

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
      call keep_rigid(state)
   end subroutine kick

   subroutine langevin_friction(state, propagator)
      !! The Ornstein-Uhlenbeck part of BAOAB, exact over a whole step
      !!
      !! The drift is projected out of the result, which is the same process
      !! restricted to a centre of mass at rest.
      type(md_state_t), intent(inout) :: state
      type(md_propagator_t), intent(in) :: propagator

      real(dp) :: decay, spread, before, thermal
      integer :: i, k

      before = md_kinetic_energy(state)
      thermal = KB_HARTREE*target_temperature(propagator, state%step)
      decay = exp(-propagator%timestep/propagator%relaxation_time)
      do i = 1, size(state%masses)
         spread = sqrt((1.0_dp - decay**2)*thermal/state%masses(i))
         do k = 1, 3
            state%velocities(k, i) = decay*state%velocities(k, i) + spread*state%random%normal()
         end do
      end do
      call keep_rigid(state)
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

      ndof = md_state_freedom(state)
      decay = exp(-propagator%timestep/propagator%relaxation_time)
      ! Mean kinetic energy per degree of freedom at the target, over the
      ! kinetic energy there is.
      ratio = 0.5_dp*KB_HARTREE*target_temperature(propagator, state%step)/before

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

   subroutine berendsen_rescale(state, propagator)
      !! Bring the kinetic energy a step's worth closer to its target
      !!
      !! Bussi's rescaling without the noise, exact over the step where the
      !! paper has its first order.
      type(md_state_t), intent(inout) :: state
      type(md_propagator_t), intent(in) :: propagator

      real(dp) :: before, decay, wanted

      call remove_drift(state)
      before = md_kinetic_energy(state)
      if (before <= 0.0_dp) return
      wanted = 0.5_dp*real(md_state_freedom(state), dp)*KB_HARTREE &
               *target_temperature(propagator, state%step)
      decay = exp(-propagator%timestep/propagator%relaxation_time)
      state%velocities = state%velocities*sqrt(decay + (1.0_dp - decay)*wanted/before)
      state%thermostat_work = state%thermostat_work + md_kinetic_energy(state) - before
   end subroutine berendsen_rescale

   subroutine andersen_redraw(state, propagator)
      !! Give each atom or rigid body, with the chance of a collision, a new thermal velocity
      !!
      !! The centre of mass is first given a thermal velocity of its own. All
      !! `3N` velocities are then distributed as for free atoms before the redraw
      !! and after it, and with the drift out again the internal ones are too;
      !! redrawing against a centre of mass at rest would come out cold.
      type(md_state_t), intent(inout) :: state
      type(md_propagator_t), intent(in) :: propagator

      real(dp) :: before, thermal, chance
      real(dp) :: common(3)
      integer :: i, j, k

      before = md_kinetic_energy(state)
      thermal = KB_HARTREE*target_temperature(propagator, state%step)
      chance = 1.0_dp - exp(-propagator%timestep/propagator%relaxation_time)
      do k = 1, 3
         common(k) = state%random%normal()*sqrt(thermal/sum(state%masses))
      end do
      do i = 1, size(state%masses)
         state%velocities(:, i) = state%velocities(:, i) + common
      end do
      if (state%bodies%n > 0) then
         do j = 1, state%bodies%n
            if (state%random%uniform() >= chance) cycle
            do i = state%bodies%first(j), state%bodies%first(j + 1) - 1
               call redraw(state%bodies%atoms(i))
            end do
         end do
         call keep_rigid(state)
      else
         do i = 1, size(state%masses)
            if (state%random%uniform() < chance) call redraw(i)
         end do
      end if
      call remove_drift(state)
      state%thermostat_work = state%thermostat_work + md_kinetic_energy(state) - before

   contains

      subroutine redraw(atom)
         integer, intent(in) :: atom

         integer :: axis

         do axis = 1, 3
            state%velocities(axis, atom) = state%random%normal()*sqrt(thermal/state%masses(atom))
         end do
      end subroutine redraw

   end subroutine andersen_redraw

   subroutine nose_hoover(state, propagator)
      !! The chains over half a step: on the atoms, and on an MTTK piston
      type(md_state_t), intent(inout) :: state
      type(md_propagator_t), intent(in) :: propagator

      real(dp) :: before, thermal, factor, piston, ndof

      thermal = KB_HARTREE*target_temperature(propagator, state%step)
      call remove_drift(state)
      before = md_kinetic_energy(state)
      ndof = real(md_state_freedom(state), dp)
      call sweep_chain(state%chain, 2.0_dp*before, ndof, thermal, &
                       propagator%relaxation_time, 0.5_dp*propagator%timestep, factor)
      state%velocities = factor*state%velocities
      state%thermostat_work = state%thermostat_work + md_kinetic_energy(state) - before

      if (propagator%barostat /= MD_BAROSTAT_MTTK) return
      piston = piston_mass(state, propagator)*state%strain_rate**2
      call sweep_chain(state%piston_chain, piston, 1.0_dp, thermal, &
                       propagator%barostat_time, 0.5_dp*propagator%timestep, factor)
      state%strain_rate = factor*state%strain_rate
      state%thermostat_work = state%thermostat_work + 0.5_dp*piston*(factor**2 - 1.0_dp)
   end subroutine nose_hoover

   subroutine sweep_chain(chain, twice_kinetic, ndof, thermal, relaxation_time, dt, factor)
      !! Move a chain over `dt`, and say what it scales the velocities by
      !!
      !! The palindrome of the Martyna paper, three times with the fourth-order
      !! weights of Suzuki and Yoshida.
      real(dp), intent(inout) :: chain(:)
      real(dp), intent(in) :: twice_kinetic     !! Of what the chain acts on, Hartree
      real(dp), intent(in) :: ndof              !! and its degrees of freedom
      real(dp), intent(in) :: thermal           !! `k T`, Hartree. Positive.
      real(dp), intent(in) :: relaxation_time
      real(dp), intent(in) :: dt
      real(dp), intent(out) :: factor

      real(dp), parameter :: OUTER = 1.0_dp/(2.0_dp - 2.0_dp**(1.0_dp/3.0_dp))
      real(dp), parameter :: WEIGHTS(3) = [OUTER, 1.0_dp - 2.0_dp*OUTER, OUTER]
      real(dp) :: mass, piece
      integer :: i, j

      ! Every thermostat's mass but the first's, which is `ndof` times it.
      mass = thermal*relaxation_time**2
      factor = 1.0_dp
      do i = 1, size(WEIGHTS)
         piece = WEIGHTS(i)*dt
         do j = size(chain), 1, -1
            call push(j)
         end do
         factor = factor*exp(-chain(1)*piece)
         do j = 1, size(chain)
            call push(j)
         end do
      end do

   contains

      subroutine push(j)
         !! Half of `piece` for one thermostat
         integer, intent(in) :: j

         real(dp) :: force, damping

         if (j == 1) then
            force = (twice_kinetic*factor**2 - ndof*thermal)/(ndof*mass)
         else if (j == 2) then
            force = (ndof*mass*chain(1)**2 - thermal)/mass
         else
            force = (mass*chain(j - 1)**2 - thermal)/mass
         end if
         damping = 1.0_dp
         if (j < size(chain)) damping = exp(-0.25_dp*piece*chain(j + 1))
         chain(j) = (chain(j)*damping + 0.5_dp*piece*force)*damping
      end subroutine push

   end subroutine sweep_chain

   subroutine choose_strain(state, propagator)
      !! How far this step stretches the cell, from the pressure as it begins
      type(md_state_t), intent(inout) :: state
      type(md_propagator_t), intent(in) :: propagator

      real(dp) :: rate, change

      rate = propagator%compressibility*propagator%timestep/propagator%barostat_time
      change = rate*(md_pressure(state) - propagator%pressure)
      if (propagator%barostat == MD_BAROSTAT_CRESCALE) then
         change = change + state%random%normal()*sqrt( &
                  2.0_dp*KB_HARTREE*target_temperature(propagator, state%step)*rate/state%cell%volume())
      end if
      ! From the logarithm of the volume to that of the edges.
      state%step_strain = change/3.0_dp
      state%trace_before = trace(state%virial)
   end subroutine choose_strain

   pure subroutine apply_strain(state)
      !! Stretch the cell and everything in it, and slow the atoms to match
      type(md_state_t), intent(inout) :: state

      real(dp) :: before, factor

      before = md_kinetic_energy(state)
      factor = exp(state%step_strain)
      call state%cell%scale(factor)
      state%coordinates = state%coordinates*factor
      state%velocities = state%velocities/factor
      state%barostat_work = state%barostat_work + md_kinetic_energy(state) - before
   end subroutine apply_strain

   pure function piston_mass(state, propagator) result(mass)
      !! From the starting temperature even in a ramp, so that it is constant
      type(md_state_t), intent(in) :: state
      type(md_propagator_t), intent(in) :: propagator
      real(dp) :: mass

      mass = real(3*size(state%masses), dp)*KB_HARTREE*propagator%temperature &
             *propagator%barostat_time**2
   end function piston_mass

   pure subroutine hold_piston_energy(state, propagator)
      !! Bring `barostat_energy` up to date
      type(md_state_t), intent(inout) :: state
      type(md_propagator_t), intent(in) :: propagator

      state%barostat_energy = 0.0_dp
      if (propagator%barostat /= MD_BAROSTAT_MTTK) return
      state%barostat_energy = 0.5_dp*piston_mass(state, propagator)*state%strain_rate**2 &
                              + propagator%pressure*state%cell%volume()
   end subroutine hold_piston_energy

   pure subroutine kick_piston(state, propagator, dt)
      !! Change the strain rate by the pressure's excess over `dt`
      type(md_state_t), intent(inout) :: state
      type(md_propagator_t), intent(in) :: propagator
      real(dp), intent(in) :: dt

      real(dp) :: force

      force = piston_coupling(state)*2.0_dp*md_kinetic_energy(state) - trace(state%virial) &
              - 3.0_dp*propagator%pressure*state%cell%volume()
      state%strain_rate = state%strain_rate + dt*force/piston_mass(state, propagator)
   end subroutine kick_piston

   pure function piston_coupling(state) result(coupling)
      !! `1 + 3/ndof`, the correction that makes the ensemble the right one
      type(md_state_t), intent(in) :: state
      real(dp) :: coupling

      coupling = 1.0_dp + 3.0_dp/real(md_state_freedom(state), dp)
   end function piston_coupling

   pure subroutine kick_beside_piston(state, dt)
      !! `kick`, with the drag of a cell that is changing size
      type(md_state_t), intent(inout) :: state
      real(dp), intent(in) :: dt

      real(dp) :: half_drag, scaling, reach
      integer :: i

      half_drag = 0.5_dp*dt*piston_coupling(state)*state%strain_rate
      scaling = exp(-2.0_dp*half_drag)
      reach = dt*exp(-half_drag)*sinhc(half_drag)
      do i = 1, size(state%masses)
         state%velocities(:, i) = scaling*state%velocities(:, i) &
                                  - reach*state%gradient(:, i)/state%masses(i)
      end do
   end subroutine kick_beside_piston

   pure subroutine drift_with_piston(state, dt)
      !! Move the atoms and the cell together
      type(md_state_t), intent(inout) :: state
      real(dp), intent(in) :: dt

      real(dp) :: half_strain

      half_strain = 0.5_dp*dt*state%strain_rate
      state%coordinates = exp(2.0_dp*half_strain)*state%coordinates &
                          + dt*exp(half_strain)*sinhc(half_strain)*state%velocities
      call state%cell%scale(exp(2.0_dp*half_strain))
   end subroutine drift_with_piston

   pure function sinhc(x) result(ratio)
      !! `sinh(x)/x`, right through zero
      real(dp), intent(in) :: x
      real(dp) :: ratio

      if (abs(x) < 1.0e-3_dp) then
         ratio = 1.0_dp + x**2/6.0_dp*(1.0_dp + x**2/20.0_dp)
      else
         ratio = sinh(x)/x
      end if
   end function sinhc

end module mqc_md_integrator
