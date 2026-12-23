module test_mqc_molecular_dynamics
   !! The integrator, its thermostats and its files, on potentials with answers
   !!
   !! No quantum chemistry: the gradients are springs, so what is checked is
   !! the motion. Whole runs of the program are the `mqc_dynamics_*` tests in
   !! CMakeLists.txt.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp, int64
   use mqc_calc_types, only: calc_type_from_string, calc_type_to_string, CALC_TYPE_DYNAMICS
   use mqc_calculation_keywords, only: md_thermostat_from_string, md_thermostat_to_string, &
                                       MD_THERMOSTAT_UNKNOWN, MD_THERMOSTAT_NONE, &
                                       MD_THERMOSTAT_LANGEVIN, MD_THERMOSTAT_BUSSI, &
                                       MD_THERMOSTAT_NOSE_HOOVER, MD_THERMOSTAT_ANDERSEN, &
                                       MD_THERMOSTAT_BERENDSEN, &
                                       md_barostat_from_string, md_barostat_to_string, &
                                       MD_BAROSTAT_UNKNOWN, MD_BAROSTAT_NONE, &
                                       MD_BAROSTAT_CRESCALE, MD_BAROSTAT_MTTK, &
                                       MD_BAROSTAT_BERENDSEN
   use mqc_config_adapter, only: driver_config_t, config_to_driver
   use mqc_config_types, only: mqc_config_t
   use mqc_error, only: error_t
   use mqc_md_integrator, only: md_state_t, md_propagator_t, md_draw_velocities, &
                                md_first_half, md_second_half, md_kinetic_energy, &
                                md_temperature, md_conserved_energy, md_degrees_of_freedom, &
                                md_prepare, md_pressure
   use mqc_md_confinement, only: add_confinement
   use mqc_md_output, only: open_md_trajectory, write_md_frame
   use mqc_md_random, only: md_random_t
   use mqc_md_restart, only: write_md_restart, read_md_restart, md_reference_t
   use mqc_physical_constants, only: KB_HARTREE, AMU_TO_AU
   implicit none
   private
   public :: collect_mqc_molecular_dynamics_tests

   real(dp), parameter :: SPRING = 0.3_dp     !! Hartree/Bohr^2, about a strong bond
   real(dp), parameter :: REST_LENGTH = 1.4_dp

contains

   subroutine collect_mqc_molecular_dynamics_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("random_matches_reference", test_random_reference), &
                  new_unittest("random_moments", test_random_moments), &
                  new_unittest("velocities_are_thermal_and_at_rest", test_draw), &
                  new_unittest("oscillator_matches_exact", test_oscillator), &
                  new_unittest("verlet_is_second_order", test_order), &
                  new_unittest("verlet_is_reversible", test_reversible), &
                  new_unittest("langevin_is_canonical", test_langevin), &
                  new_unittest("bussi_is_canonical", test_bussi), &
                  new_unittest("thermostats_keep_the_books", test_conserved), &
                  new_unittest("andersen_is_not_cold", test_andersen), &
                  new_unittest("nose_hoover_is_canonical", test_nose_hoover), &
                  new_unittest("berendsen_relaxes_as_it_says", test_berendsen), &
                  new_unittest("temperature_ramp", test_ramp), &
                  new_unittest("crescale_samples_the_ideal_gas", test_ideal_gas_crescale), &
                  new_unittest("barostats_agree_on_a_soft_gas", test_soft_gas), &
                  new_unittest("piston_conserves_to_second_order", test_piston_order), &
                  new_unittest("piston_is_reversible", test_piston_reversible), &
                  new_unittest("berendsen_barostat_finds_the_volume", test_berendsen_barostat), &
                  new_unittest("wall_is_smooth_and_pulls_nothing", test_wall), &
                  new_unittest("restart_is_exact", test_restart_exact), &
                  new_unittest("restart_is_exact_with_a_piston", test_restart_piston), &
                  new_unittest("restart_is_exact_with_crescale", test_restart_crescale), &
                  new_unittest("restart_refuses_other_atoms", test_restart_atoms), &
                  new_unittest("restart_refuses_damage", test_restart_damage), &
                  new_unittest("trajectory_drops_frames_past_the_restart", test_trajectory), &
                  new_unittest("thermostat_names", test_names), &
                  new_unittest("driver_names", test_driver), &
                  new_unittest("adapter_resolves_thermostat", test_adapter), &
                  new_unittest("adapter_resolves_barostat", test_adapter_barostat) &
                  ]
   end subroutine collect_mqc_molecular_dynamics_tests

   ! --- potentials -----------------------------------------------------------

   subroutine bond_gradient(state)
      !! Two atoms on one spring of length `REST_LENGTH`
      type(md_state_t), intent(inout) :: state
      real(dp) :: r(3), length

      r = state%coordinates(:, 2) - state%coordinates(:, 1)
      length = norm2(r)
      state%potential = 0.5_dp*SPRING*(length - REST_LENGTH)**2
      state%gradient(:, 2) = SPRING*(length - REST_LENGTH)*r/length
      state%gradient(:, 1) = -state%gradient(:, 2)
   end subroutine bond_gradient

   subroutine cluster_gradient(state, k)
      !! Every pair of atoms on a spring of no length: harmonic in all `3N - 3`
      type(md_state_t), intent(inout) :: state
      real(dp), intent(in) :: k
      real(dp) :: r(3)
      integer :: i, j

      state%potential = 0.0_dp
      state%gradient = 0.0_dp
      do i = 1, size(state%masses)
         do j = i + 1, size(state%masses)
            r = state%coordinates(:, j) - state%coordinates(:, i)
            state%potential = state%potential + 0.5_dp*k*sum(r**2)
            state%gradient(:, j) = state%gradient(:, j) + k*r
            state%gradient(:, i) = state%gradient(:, i) - k*r
         end do
      end do
   end subroutine cluster_gradient

   subroutine stretched_bond(state, stretch)
      !! A diatomic at rest, `stretch` Bohr too long
      type(md_state_t), intent(out) :: state
      real(dp), intent(in) :: stretch

      allocate (state%masses, source=[12.0_dp, 16.0_dp]*AMU_TO_AU)
      allocate (state%coordinates(3, 2), state%velocities(3, 2), state%gradient(3, 2), &
                source=0.0_dp)
      state%coordinates(1, 2) = REST_LENGTH + stretch
      call bond_gradient(state)
   end subroutine stretched_bond

   subroutine cluster(state, k, temperature, seed)
      type(md_state_t), intent(out) :: state
      real(dp), intent(in) :: k, temperature
      integer, intent(in) :: seed

      allocate (state%masses, source=[1.0_dp, 12.0_dp, 16.0_dp, 1.0_dp, 14.0_dp, 1.0_dp]*AMU_TO_AU)
      allocate (state%coordinates(3, 6), state%gradient(3, 6), source=0.0_dp)
      call state%random%seed(seed)
      call md_draw_velocities(state, temperature)
      call cluster_gradient(state, k)
   end subroutine cluster

   subroutine soft_gas_gradient(state)
      !! Balls that push once they overlap, in the state's cell
      !!
      !! `STRENGTH (1 - r/WIDTH)^4`, which is smooth where it ends, between
      !! nearest images. Chaotic and without any symmetry a thermostat could
      !! get stuck on.
      type(md_state_t), intent(inout) :: state
      real(dp), parameter :: STRENGTH = 0.02_dp, WIDTH = 3.5_dp
      real(dp) :: r(3), length, overlap, slope
      integer :: i, j, k

      state%potential = 0.0_dp
      state%gradient = 0.0_dp
      state%virial = 0.0_dp
      state%has_virial = .true.
      do i = 1, size(state%masses)
         do j = i + 1, size(state%masses)
            r = state%coordinates(:, j) - state%coordinates(:, i)
            r = r + state%cell%shift(state%cell%nearest_image(r))
            length = norm2(r)
            if (length >= WIDTH) cycle
            overlap = 1.0_dp - length/WIDTH
            state%potential = state%potential + STRENGTH*overlap**4
            slope = -4.0_dp*STRENGTH*overlap**3/WIDTH
            state%gradient(:, j) = state%gradient(:, j) + slope*r/length
            state%gradient(:, i) = state%gradient(:, i) - slope*r/length
            do k = 1, 3
               state%virial(:, k) = state%virial(:, k) + slope*r(:)*r(k)/length
            end do
         end do
      end do
   end subroutine soft_gas_gradient

   subroutine gas(state, n_side, edge, temperature, seed)
      !! `n_side**3` atoms on a lattice in a cubic box, moving
      type(md_state_t), intent(out) :: state
      integer, intent(in) :: n_side, seed
      real(dp), intent(in) :: edge, temperature
      type(error_t) :: io_error
      integer :: i, j, k, n

      allocate (state%masses(n_side**3), source=20.0_dp*AMU_TO_AU)
      allocate (state%coordinates(3, n_side**3), state%gradient(3, n_side**3), source=0.0_dp)
      n = 0
      do k = 1, n_side
         do j = 1, n_side
            do i = 1, n_side
               n = n + 1
               state%coordinates(:, n) = real([i, j, k], dp)*edge/real(n_side, dp)
               if (modulo(n, 2) == 0) state%masses(n) = 40.0_dp*AMU_TO_AU
            end do
         end do
      end do
      call state%cell%set_from_numbers([edge, edge, edge], 1.0_dp, io_error)
      call state%random%seed(seed)
      call md_draw_velocities(state, temperature)
      state%has_virial = .true.
   end subroutine gas

   ! --- random numbers -------------------------------------------------------

   subroutine test_random_reference(error)
      !! L'Ecuyer's own first values, from every seed word at 12345
      type(error_type), allocatable, intent(out) :: error
      type(md_random_t) :: random
      real(dp) :: u

      u = random%uniform()
      call check(error, abs(u - 0.127011122046577_dp) < 1.0e-14_dp, "first value of MRG32k3a")
      if (allocated(error)) return
      u = random%uniform()
      call check(error, abs(u - 0.318527565396794_dp) < 1.0e-14_dp, "second value of MRG32k3a")
   end subroutine test_random_reference

   subroutine test_random_moments(error)
      type(error_type), allocatable, intent(out) :: error
      type(md_random_t) :: random, other
      integer, parameter :: N = 200000
      real(dp) :: z, moment(4)
      integer :: i

      call random%seed(0)
      call check(error, random%is_valid(), "a zero seed has to give a usable stream")
      if (allocated(error)) return
      call other%seed(1)
      call check(error, any(random%state /= other%state), "seeds have to give different streams")
      if (allocated(error)) return

      moment = 0.0_dp
      do i = 1, N
         z = random%normal()
         moment = moment + [z, z**2, z**3, z**4]
      end do
      moment = moment/real(N, dp)
      ! Five standard errors of each: 1, sqrt(2), sqrt(15), sqrt(96) over sqrt(N)
      call check(error, all(abs(moment - [0.0_dp, 1.0_dp, 0.0_dp, 3.0_dp]) < &
                            5.0_dp*[1.0_dp, 1.4142_dp, 3.873_dp, 9.798_dp]/sqrt(real(N, dp))), &
                 "the first four moments are not those of a normal")
   end subroutine test_random_moments

   subroutine test_draw(error)
      type(error_type), allocatable, intent(out) :: error
      type(md_state_t) :: state

      call cluster(state, 0.0_dp, 350.0_dp, 7)
      call check(error, md_temperature(state), 350.0_dp, thr=1.0e-10_dp, &
                 message="the draw is rescaled to the temperature asked for")
      if (allocated(error)) return
      call check(error, maxval(abs(matmul(state%velocities, state%masses))) < 1.0e-12_dp, &
                 "the centre of mass should be at rest")
      if (allocated(error)) return
      call md_draw_velocities(state, 0.0_dp)
      call check(error, all(abs(state%velocities) <= 0.0_dp), "zero Kelvin is at rest")
   end subroutine test_draw

   ! --- constant energy ------------------------------------------------------

   subroutine run_bond(state, dt, n_steps, largest)
      !! Run the diatomic and return the largest departure of its energy
      type(md_state_t), intent(inout) :: state
      real(dp), intent(in) :: dt
      integer, intent(in) :: n_steps
      real(dp), intent(out) :: largest
      type(md_propagator_t) :: propagator
      real(dp) :: start
      integer :: i

      propagator%timestep = dt
      start = md_conserved_energy(state)
      largest = 0.0_dp
      do i = 1, n_steps
         call md_first_half(state, propagator)
         call bond_gradient(state)
         call md_second_half(state, propagator)
         largest = max(largest, abs(md_conserved_energy(state) - start))
      end do
   end subroutine run_bond

   subroutine test_oscillator(error)
      !! A stretched bond let go is a cosine at `sqrt(k/mu)`
      type(error_type), allocatable, intent(out) :: error
      type(md_state_t) :: state
      real(dp), parameter :: STRETCH = 0.1_dp, DT = 1.0_dp
      integer, parameter :: N_STEPS = 2000
      real(dp) :: omega, exact, bond, largest

      call stretched_bond(state, STRETCH)
      omega = sqrt(SPRING*sum(1.0_dp/state%masses))
      call run_bond(state, DT, N_STEPS, largest)

      call check(error, state%step, N_STEPS)
      if (allocated(error)) return
      call check(error, state%time, real(N_STEPS, dp)*DT, thr=1.0e-9_dp)
      if (allocated(error)) return
      bond = state%coordinates(1, 2) - state%coordinates(1, 1)
      exact = REST_LENGTH + STRETCH*cos(omega*real(N_STEPS, dp)*DT)
      ! Verlet's phase error is omega^3 dt^2 t / 24, about 1e-4 rad here.
      call check(error, abs(bond - exact) < 5.0e-5_dp, "bond length against the exact cosine")
      if (allocated(error)) return
      call check(error, maxval(abs(matmul(state%coordinates, state%masses) - &
                                   [16.0_dp*AMU_TO_AU*(REST_LENGTH + STRETCH), 0.0_dp, 0.0_dp])) &
                 < 1.0e-6_dp, "the centre of mass should not have moved")
   end subroutine test_oscillator

   subroutine test_order(error)
      !! Half the step, a quarter of the energy error
      type(error_type), allocatable, intent(out) :: error
      type(md_state_t) :: coarse, fine
      real(dp) :: coarse_error, fine_error

      call stretched_bond(coarse, 0.1_dp)
      call stretched_bond(fine, 0.1_dp)
      call run_bond(coarse, 20.0_dp, 1000, coarse_error)
      call run_bond(fine, 10.0_dp, 2000, fine_error)
      call check(error, coarse_error/fine_error, 4.0_dp, thr=0.1_dp, &
                 message="the energy error should fall as the square of the timestep")
   end subroutine test_order

   subroutine test_reversible(error)
      type(error_type), allocatable, intent(out) :: error
      type(md_state_t) :: state, start
      real(dp) :: ignored

      call stretched_bond(state, 0.1_dp)
      call state%random%seed(3)
      call md_draw_velocities(state, 300.0_dp)
      start = state
      call run_bond(state, 20.0_dp, 500, ignored)
      call check(error, maxval(abs(state%coordinates - start%coordinates)) > 1.0e-3_dp, &
                 "it should have gone somewhere")
      if (allocated(error)) return
      state%velocities = -state%velocities
      call run_bond(state, 20.0_dp, 500, ignored)
      call check(error, maxval(abs(state%coordinates - start%coordinates)) < 1.0e-10_dp, &
                 "turned round, it should come back")
   end subroutine test_reversible

   ! --- constant temperature -------------------------------------------------

   subroutine test_langevin(error)
      !! Mean kinetic and potential energy, and the spread of the kinetic
      !!
      !! In a harmonic well each is `ndof kT/2`, and the kinetic energy's
      !! variance is `ndof (kT)^2/2`. Starts cold, so a thermostat that did
      !! nothing would fail.
      type(error_type), allocatable, intent(out) :: error
      type(md_state_t) :: state
      type(md_propagator_t) :: propagator
      real(dp), parameter :: K = 0.002_dp, T = 300.0_dp
      integer, parameter :: SETTLE = 5000, N = 200000
      real(dp) :: kt, ke, sums(3), ndof
      integer :: i

      call cluster(state, K, 10.0_dp, 11)
      propagator = md_propagator_t(timestep=20.0_dp, thermostat=MD_THERMOSTAT_LANGEVIN, &
                                   temperature=T, relaxation_time=1000.0_dp)
      sums = 0.0_dp
      do i = 1, SETTLE + N
         call md_first_half(state, propagator)
         call cluster_gradient(state, K)
         call md_second_half(state, propagator)
         if (i <= SETTLE) cycle
         ke = md_kinetic_energy(state)
         sums = sums + [ke, ke**2, state%potential]
      end do
      sums = sums/real(N, dp)

      ndof = real(md_degrees_of_freedom(6), dp)
      kt = KB_HARTREE*T
      call check(error, sums(1)/(0.5_dp*ndof*kt), 1.0_dp, thr=0.03_dp, message="mean kinetic energy")
      if (allocated(error)) return
      call check(error, sums(3)/(0.5_dp*ndof*kt), 1.0_dp, thr=0.03_dp, message="mean potential energy")
      if (allocated(error)) return
      call check(error, (sums(2) - sums(1)**2)/(0.5_dp*ndof*kt**2), 1.0_dp, thr=0.08_dp, &
                 message="spread of the kinetic energy")
      if (allocated(error)) return
      call check(error, maxval(abs(matmul(state%velocities, state%masses))) < 1.0e-10_dp, &
                 "the noise should not push the centre of mass")
   end subroutine test_langevin

   subroutine test_bussi(error)
      !! Free particles, whose kinetic energy the thermostat alone decides
      type(error_type), allocatable, intent(out) :: error
      type(md_state_t) :: state
      type(md_propagator_t) :: propagator
      real(dp), parameter :: T = 300.0_dp
      integer, parameter :: SETTLE = 5000, N = 200000
      real(dp) :: kt, ke, sums(2), ndof
      integer :: i

      call cluster(state, 0.0_dp, 10.0_dp, 5)
      propagator = md_propagator_t(timestep=20.0_dp, thermostat=MD_THERMOSTAT_BUSSI, &
                                   temperature=T, relaxation_time=200.0_dp)
      sums = 0.0_dp
      do i = 1, SETTLE + N
         call md_first_half(state, propagator)
         call md_second_half(state, propagator)
         if (i <= SETTLE) cycle
         ke = md_kinetic_energy(state)
         sums = sums + [ke, ke**2]
      end do
      sums = sums/real(N, dp)

      ndof = real(md_degrees_of_freedom(6), dp)
      kt = KB_HARTREE*T
      call check(error, sums(1)/(0.5_dp*ndof*kt), 1.0_dp, thr=0.03_dp, message="mean kinetic energy")
      if (allocated(error)) return
      call check(error, (sums(2) - sums(1)**2)/(0.5_dp*ndof*kt**2), 1.0_dp, thr=0.08_dp, &
                 message="spread of the kinetic energy")
   end subroutine test_bussi

   subroutine test_conserved(error)
      !! Heat goes in from 10 K to 300 K, and the conserved energy knows it did
      type(error_type), allocatable, intent(out) :: error
      type(md_state_t) :: state
      type(md_propagator_t) :: propagator
      real(dp), parameter :: K = 0.002_dp
      integer, parameter :: KINDS(2) = [MD_THERMOSTAT_LANGEVIN, MD_THERMOSTAT_BUSSI]
      real(dp) :: start
      integer :: i, which

      do which = 1, 2
         call cluster(state, K, 10.0_dp, 11)
         propagator = md_propagator_t(timestep=5.0_dp, thermostat=KINDS(which), &
                                      temperature=300.0_dp, relaxation_time=1000.0_dp)
         start = md_conserved_energy(state)
         do i = 1, 4000
            call md_first_half(state, propagator)
            call cluster_gradient(state, K)
            call md_second_half(state, propagator)
         end do
         call check(error, state%thermostat_work > 1.0e-3_dp, "the thermostat should have heated it")
         if (allocated(error)) return
         call check(error, abs(md_conserved_energy(state) - start) < 2.0e-3_dp*state%thermostat_work, &
                    "the conserved energy should have held under "// &
                    md_thermostat_to_string(KINDS(which)))
         if (allocated(error)) return
      end do
   end subroutine test_conserved

   subroutine test_andersen(error)
      !! Three free atoms: redrawing against a drift of zero would lose a third
      !! of the heat, and more
      type(error_type), allocatable, intent(out) :: error
      type(md_state_t) :: state
      type(md_propagator_t) :: propagator
      real(dp), parameter :: T = 300.0_dp
      integer, parameter :: N_STEPS = 400000
      real(dp) :: mean, square, expected, kinetic
      integer :: i

      allocate (state%masses, source=[1.0_dp, 16.0_dp, 35.0_dp]*AMU_TO_AU)
      allocate (state%coordinates(3, 3), state%gradient(3, 3), source=0.0_dp)
      call state%random%seed(8)
      call md_draw_velocities(state, T)
      propagator = md_propagator_t(timestep=20.0_dp, thermostat=MD_THERMOSTAT_ANDERSEN, &
                                   temperature=T, relaxation_time=100.0_dp)
      mean = 0.0_dp
      square = 0.0_dp
      do i = 1, N_STEPS
         call md_first_half(state, propagator)
         call md_second_half(state, propagator)
         kinetic = md_kinetic_energy(state)
         mean = mean + kinetic/N_STEPS
         square = square + kinetic**2/N_STEPS
      end do
      expected = 0.5_dp*6.0_dp*KB_HARTREE*T
      call check(error, mean/expected, 1.0_dp, thr=0.01_dp, message="mean kinetic energy")
      if (allocated(error)) return
      call check(error, (square - mean**2)/(3.0_dp*(KB_HARTREE*T)**2), 1.0_dp, thr=0.03_dp, &
                 message="its variance")
      if (allocated(error)) return
      call check(error, norm2(matmul(state%velocities, state%masses)) < 1.0e-10_dp, &
                 "the centre of mass should be at rest")
   end subroutine test_andersen

   subroutine sample_gas(state, propagator, n_steps, kinetic, spread, volume, pressure, largest)
      !! Averages over a soft gas, the first tenth left out
      type(md_state_t), intent(inout) :: state
      type(md_propagator_t), intent(in) :: propagator
      integer, intent(in) :: n_steps
      real(dp), intent(out) :: kinetic, spread, volume, pressure
      real(dp), intent(out) :: largest   !! Drift of the conserved energy
      real(dp) :: start, now, square
      integer :: i, n

      call soft_gas_gradient(state)
      call md_prepare(state, propagator)
      start = md_conserved_energy(state)
      kinetic = 0.0_dp
      square = 0.0_dp
      volume = 0.0_dp
      pressure = 0.0_dp
      largest = 0.0_dp
      n = 0
      do i = 1, n_steps
         call md_first_half(state, propagator)
         call soft_gas_gradient(state)
         call md_second_half(state, propagator)
         largest = max(largest, abs(md_conserved_energy(state) - start))
         if (i <= n_steps/10) cycle
         n = n + 1
         now = md_kinetic_energy(state)
         kinetic = kinetic + now
         square = square + now**2
         volume = volume + state%cell%volume()
         pressure = pressure + md_pressure(state)
      end do
      kinetic = kinetic/n
      spread = square/n - kinetic**2
      volume = volume/n
      pressure = pressure/n
   end subroutine sample_gas

   subroutine test_nose_hoover(error)
      !! Mean and variance of the kinetic energy, and the books
      type(error_type), allocatable, intent(out) :: error
      type(md_state_t) :: state
      type(md_propagator_t) :: propagator
      real(dp), parameter :: T = 300.0_dp
      real(dp) :: kinetic, spread, volume, pressure, largest, half_ndof

      call gas(state, 2, 10.0_dp, 100.0_dp, 4)
      propagator = md_propagator_t(timestep=60.0_dp, thermostat=MD_THERMOSTAT_NOSE_HOOVER, &
                                   temperature=T, relaxation_time=1500.0_dp)
      call sample_gas(state, propagator, 600000, kinetic, spread, volume, pressure, largest)
      half_ndof = 0.5_dp*real(md_degrees_of_freedom(8), dp)
      call check(error, kinetic/(half_ndof*KB_HARTREE*T), 1.0_dp, thr=0.01_dp, &
                 message="mean kinetic energy")
      if (allocated(error)) return
      call check(error, spread/(half_ndof*(KB_HARTREE*T)**2), 1.0_dp, thr=0.06_dp, &
                 message="its variance")
      if (allocated(error)) return
      call check(error, largest < 0.02_dp*kinetic, "the conserved energy should have held")
   end subroutine test_nose_hoover

   subroutine test_berendsen(error)
      !! Without forces the kinetic energy decays to its target as one exponential
      type(error_type), allocatable, intent(out) :: error
      type(md_state_t) :: state
      type(md_propagator_t) :: propagator
      real(dp) :: start, target, start_energy
      integer :: i

      call gas(state, 2, 10.0_dp, 900.0_dp, 4)
      propagator = md_propagator_t(timestep=20.0_dp, thermostat=MD_THERMOSTAT_BERENDSEN, &
                                   temperature=300.0_dp, relaxation_time=400.0_dp)
      start = md_kinetic_energy(state)
      target = start/3.0_dp
      start_energy = md_conserved_energy(state)
      do i = 1, 40
         call md_first_half(state, propagator)
         call md_second_half(state, propagator)
      end do
      call check(error, md_kinetic_energy(state)/start, &
                 (target + (start - target)*exp(-2.0_dp))/start, thr=1.0e-12_dp)
      if (allocated(error)) return
      call check(error, md_conserved_energy(state)/start, start_energy/start, thr=1.0e-12_dp, &
                 message="the heat taken out should be on the books")
   end subroutine test_berendsen

   subroutine test_ramp(error)
      !! A coupling with no memory follows the target, which goes 100 K to 500 K
      type(error_type), allocatable, intent(out) :: error
      type(md_state_t) :: state
      type(md_propagator_t) :: propagator
      real(dp) :: halfway
      integer :: i

      call gas(state, 2, 10.0_dp, 100.0_dp, 4)
      propagator = md_propagator_t(timestep=20.0_dp, thermostat=MD_THERMOSTAT_BERENDSEN, &
                                   temperature=100.0_dp, relaxation_time=1.0e-3_dp, &
                                   final_temperature=500.0_dp, ramp_steps=10)
      halfway = 0.0_dp
      do i = 1, 12
         call md_first_half(state, propagator)
         call md_second_half(state, propagator)
         if (i == 5) halfway = md_temperature(state)
      end do
      call check(error, halfway, 300.0_dp, thr=1.0e-8_dp, message="halfway")
      if (allocated(error)) return
      call check(error, md_temperature(state), 500.0_dp, thr=1.0e-8_dp, message="and held at the end")
   end subroutine test_ramp

   subroutine test_ideal_gas_crescale(error)
      !! Atoms that do not meet: the volume is gamma distributed
      !!
      !! `V^(N-1) exp(-p V/kT)`, one power below the textbook's for the centre of
      !! mass at rest, with mean `N kT/p` and variance `N (kT/p)^2`.
      type(error_type), allocatable, intent(out) :: error
      type(md_state_t) :: state
      type(md_propagator_t) :: propagator
      integer, parameter :: N_STEPS = 1200000
      real(dp), parameter :: T = 300.0_dp
      real(dp) :: mean, square, unit_volume, volume
      integer :: i

      call gas(state, 2, 20.0_dp, T, 21)
      unit_volume = 1000.0_dp
      propagator = md_propagator_t(timestep=20.0_dp, thermostat=MD_THERMOSTAT_BUSSI, &
                                   temperature=T, relaxation_time=200.0_dp, &
                                   barostat=MD_BAROSTAT_CRESCALE, &
                                   pressure=KB_HARTREE*T/unit_volume, barostat_time=1000.0_dp, &
                                   compressibility=unit_volume/(KB_HARTREE*T)/8.0_dp)
      mean = 0.0_dp
      square = 0.0_dp
      do i = 1, N_STEPS
         call md_first_half(state, propagator)
         call md_second_half(state, propagator)
         volume = state%cell%volume()/unit_volume
         mean = mean + volume/N_STEPS
         square = square + volume**2/N_STEPS
      end do
      call check(error, mean, 8.0_dp, thr=0.16_dp, message="mean volume")
      if (allocated(error)) return
      call check(error, square - mean**2, 8.0_dp, thr=0.6_dp, message="variance of the volume")
   end subroutine test_ideal_gas_crescale

   subroutine test_soft_gas(error)
      !! Two barostats with nothing in common but their ensemble
      type(error_type), allocatable, intent(out) :: error
      type(md_state_t) :: state
      type(md_propagator_t) :: propagator
      real(dp), parameter :: T = 300.0_dp, P = 4.0e-5_dp
      real(dp) :: kinetic, spread, volume(2), pressure, largest, half_ndof
      integer :: which

      half_ndof = 0.5_dp*real(md_degrees_of_freedom(8), dp)
      do which = 1, 2
         call gas(state, 2, 10.0_dp, T, 31)
         propagator = md_propagator_t(timestep=60.0_dp, temperature=T, relaxation_time=1500.0_dp, &
                                      pressure=P, barostat_time=3000.0_dp)
         if (which == 1) then
            propagator%thermostat = MD_THERMOSTAT_LANGEVIN
            propagator%barostat = MD_BAROSTAT_CRESCALE
            propagator%compressibility = 0.4_dp/P
         else
            propagator%thermostat = MD_THERMOSTAT_NOSE_HOOVER
            propagator%barostat = MD_BAROSTAT_MTTK
         end if
         call sample_gas(state, propagator, 800000, kinetic, spread, volume(which), pressure, largest)
         call check(error, kinetic/(half_ndof*KB_HARTREE*T), 1.0_dp, thr=0.01_dp, &
                    message="mean kinetic energy under "//md_barostat_to_string(propagator%barostat))
         if (allocated(error)) return
         call check(error, spread/(half_ndof*(KB_HARTREE*T)**2), 1.0_dp, thr=0.06_dp, &
                    message="its variance under "//md_barostat_to_string(propagator%barostat))
         if (allocated(error)) return
         call check(error, pressure/P, 1.0_dp, thr=0.02_dp, &
                    message="mean pressure under "//md_barostat_to_string(propagator%barostat))
         if (allocated(error)) return
      end do
      call check(error, volume(1)/volume(2), 1.0_dp, thr=0.02_dp, message="the two mean volumes")
   end subroutine test_soft_gas

   subroutine test_piston_order(error)
      !! Half the timestep, a quarter of the error, with and without a thermostat
      type(error_type), allocatable, intent(out) :: error
      type(md_state_t) :: state
      type(md_propagator_t) :: propagator
      real(dp) :: ignored(4), largest(2)
      integer :: thermostat, halving
      integer, parameter :: KINDS(2) = [MD_THERMOSTAT_NONE, MD_THERMOSTAT_NOSE_HOOVER]

      do thermostat = 1, 2
         do halving = 1, 2
            call gas(state, 2, 9.5_dp, 300.0_dp, 5)
            propagator = md_propagator_t(timestep=60.0_dp/halving, thermostat=KINDS(thermostat), &
                                         temperature=300.0_dp, relaxation_time=1500.0_dp, &
                                         barostat=MD_BAROSTAT_MTTK, pressure=4.0e-5_dp, &
                                         barostat_time=2000.0_dp)
            call sample_gas(state, propagator, 600*halving, ignored(1), ignored(2), ignored(3), &
                            ignored(4), largest(halving))
         end do
         call check(error, abs(state%cell%volume()/9.5_dp**3 - 1.0_dp) > 0.01_dp, &
                    "the cell should have moved")
         if (allocated(error)) return
         call check(error, largest(1)/largest(2) > 3.2_dp .and. largest(1)/largest(2) < 4.8_dp, &
                    "the conserved energy should be good to second order")
         if (allocated(error)) return
      end do
   end subroutine test_piston_order

   subroutine test_piston_reversible(error)
      !! Out, turn everything round, and back
      type(error_type), allocatable, intent(out) :: error
      type(md_state_t) :: state, start
      type(md_propagator_t) :: propagator
      integer :: i, way

      call gas(state, 2, 9.5_dp, 300.0_dp, 5)
      propagator = md_propagator_t(timestep=60.0_dp, thermostat=MD_THERMOSTAT_NOSE_HOOVER, &
                                   temperature=300.0_dp, relaxation_time=1500.0_dp, &
                                   barostat=MD_BAROSTAT_MTTK, pressure=4.0e-5_dp, &
                                   barostat_time=2000.0_dp)
      call soft_gas_gradient(state)
      call md_prepare(state, propagator)
      start = state
      do way = 1, 2
         do i = 1, 200
            call md_first_half(state, propagator)
            call soft_gas_gradient(state)
            call md_second_half(state, propagator)
         end do
         if (way == 1) then
            call check(error, maxval(abs(state%coordinates - start%coordinates)) > 0.5_dp, &
                       "it should have gone somewhere")
            if (allocated(error)) return
         end if
         state%velocities = -state%velocities
         state%strain_rate = -state%strain_rate
         state%chain = -state%chain
         state%piston_chain = -state%piston_chain
      end do
      call check(error, maxval(abs(state%coordinates - start%coordinates)) < 1.0e-7_dp, &
                 "the atoms should be back")
      if (allocated(error)) return
      call check(error, state%cell%volume()/start%cell%volume(), 1.0_dp, thr=1.0e-9_dp, &
                 message="and so should the cell")
   end subroutine test_piston_reversible

   subroutine test_berendsen_barostat(error)
      !! A gas at constant kinetic energy settles where `p V = 2K/3`
      type(error_type), allocatable, intent(out) :: error
      type(md_state_t) :: state
      type(md_propagator_t) :: propagator
      real(dp), parameter :: P = 1.0e-6_dp
      real(dp) :: volume, start
      integer :: i

      call gas(state, 2, 14.0_dp, 300.0_dp, 9)
      volume = 2.0_dp*md_kinetic_energy(state)/(3.0_dp*P)
      propagator = md_propagator_t(timestep=20.0_dp, thermostat=MD_THERMOSTAT_BERENDSEN, &
                                   temperature=300.0_dp, relaxation_time=1.0e-3_dp, &
                                   barostat=MD_BAROSTAT_BERENDSEN, pressure=P, &
                                   barostat_time=400.0_dp, compressibility=1.0_dp/P)
      start = md_conserved_energy(state)
      do i = 1, 2000
         call md_first_half(state, propagator)
         call md_second_half(state, propagator)
      end do
      call check(error, state%cell%volume()/volume, 1.0_dp, thr=1.0e-6_dp)
      if (allocated(error)) return
      call check(error, state%barostat_work < 0.0_dp, "a gas that expands does work")
      if (allocated(error)) return
      call check(error, md_conserved_energy(state)/start, 1.0_dp, thr=1.0e-10_dp, &
                 message="and it should be on the books")
   end subroutine test_berendsen_barostat

   subroutine test_wall(error)
      !! The gradient against the energy's differences, and no net force
      type(error_type), allocatable, intent(out) :: error
      type(md_state_t) :: state
      real(dp), parameter :: K = 0.01_dp, RADIUS = 4.0_dp, H = 1.0e-4_dp
      real(dp) :: gradient(3, 8), ignored(3, 8), energy, up, down
      integer :: i, c

      call gas(state, 2, 10.0_dp, 300.0_dp, 3)
      state%coordinates(1, 8) = state%coordinates(1, 8) + 3.0_dp
      gradient = 0.0_dp
      call add_confinement(state%coordinates, state%masses, RADIUS, K, energy, gradient)
      call check(error, energy > 0.0_dp, "some atoms should be past the wall")
      if (allocated(error)) return
      call check(error, norm2(sum(gradient, dim=2)) < 1.0e-14_dp, "the wall must not push the whole")
      if (allocated(error)) return
      do i = 1, 8
         do c = 1, 3
            state%coordinates(c, i) = state%coordinates(c, i) + H
            call add_confinement(state%coordinates, state%masses, RADIUS, K, up, ignored)
            state%coordinates(c, i) = state%coordinates(c, i) - 2.0_dp*H
            call add_confinement(state%coordinates, state%masses, RADIUS, K, down, ignored)
            state%coordinates(c, i) = state%coordinates(c, i) + H
            call check(error, gradient(c, i), (up - down)/(2.0_dp*H), thr=1.0e-9_dp)
            if (allocated(error)) return
         end do
      end do
      call add_confinement(state%coordinates, state%masses, 100.0_dp, K, energy, gradient)
      call check(error, energy, 0.0_dp, thr=0.0_dp, message="and nothing inside")
   end subroutine test_wall

   ! --- files ----------------------------------------------------------------

   subroutine restart_gas(propagator, path, error)
      !! `test_restart_exact`, for what a cell and its barostat add
      type(md_propagator_t), intent(in) :: propagator
      character(len=*), intent(in) :: path
      type(error_type), allocatable, intent(out) :: error
      type(md_state_t) :: whole, resumed
      type(md_reference_t) :: reference, read_back
      type(error_t) :: io_error
      integer, parameter :: Z(8) = 10
      real(dp) :: conserved
      integer :: i, unit

      call gas(whole, 2, 9.5_dp, 300.0_dp, 12)
      reference%coordinates = whole%coordinates + 0.125_dp
      reference%cell = whole%cell
      call soft_gas_gradient(whole)
      call md_prepare(whole, propagator)
      do i = 1, 40
         if (i == 21) call write_md_restart(path, whole, Z, reference, io_error)
         call md_first_half(whole, propagator)
         call soft_gas_gradient(whole)
         call md_second_half(whole, propagator)
      end do

      allocate (resumed%masses, source=whole%masses)
      allocate (resumed%gradient(3, 8))
      resumed%cell = reference%cell
      call read_md_restart(path, Z, resumed, read_back, conserved, io_error)
      open (newunit=unit, file=path, status="old")
      close (unit, status="delete")
      call check(error,.not. io_error%has_error(), "the restart file should be read")
      if (allocated(error)) return
      call check(error, maxval(abs(read_back%coordinates - reference%coordinates)) <= 0.0_dp .and. &
                 maxval(abs(read_back%cell%vectors - reference%cell%vectors)) <= 0.0_dp, &
                 "the reference should come back")
      if (allocated(error)) return

      call soft_gas_gradient(resumed)
      call md_prepare(resumed, propagator)
      call check(error, md_conserved_energy(resumed), conserved, thr=0.0_dp, &
                 message="the conserved energy should come back")
      if (allocated(error)) return
      do i = 21, 40
         call md_first_half(resumed, propagator)
         call soft_gas_gradient(resumed)
         call md_second_half(resumed, propagator)
      end do
      call check(error, maxval(abs(resumed%coordinates - whole%coordinates)) <= 0.0_dp .and. &
                 maxval(abs(resumed%velocities - whole%velocities)) <= 0.0_dp .and. &
                 maxval(abs(resumed%cell%vectors - whole%cell%vectors)) <= 0.0_dp .and. &
                 abs(md_conserved_energy(resumed) - md_conserved_energy(whole)) <= 0.0_dp, &
                 "a continued trajectory should be the uninterrupted one to the bit")
   end subroutine restart_gas

   subroutine test_restart_piston(error)
      type(error_type), allocatable, intent(out) :: error

      call restart_gas(md_propagator_t(timestep=60.0_dp, thermostat=MD_THERMOSTAT_NOSE_HOOVER, &
                                       temperature=300.0_dp, relaxation_time=1500.0_dp, &
                                       barostat=MD_BAROSTAT_MTTK, pressure=4.0e-5_dp, &
                                       barostat_time=2000.0_dp), "test_md_piston.restart", error)
   end subroutine test_restart_piston

   subroutine test_restart_crescale(error)
      type(error_type), allocatable, intent(out) :: error

      call restart_gas(md_propagator_t(timestep=60.0_dp, thermostat=MD_THERMOSTAT_ANDERSEN, &
                                       temperature=300.0_dp, relaxation_time=1500.0_dp, &
                                       barostat=MD_BAROSTAT_CRESCALE, pressure=4.0e-5_dp, &
                                       barostat_time=2000.0_dp, compressibility=1.0e4_dp), &
                       "test_md_crescale.restart", error)
   end subroutine test_restart_crescale

   subroutine test_restart_exact(error)
      !! Stop, write, read, go on: the same bits as never having stopped
      type(error_type), allocatable, intent(out) :: error
      type(md_state_t) :: whole, resumed
      type(md_propagator_t) :: propagator
      type(error_t) :: io_error
      integer, parameter :: Z(6) = [1, 6, 8, 1, 7, 1]
      character(len=*), parameter :: PATH = "test_md_exact.restart"
      real(dp), parameter :: K = 0.002_dp
      type(md_reference_t) :: reference, read_back
      real(dp) :: ignored
      integer :: i, unit

      propagator = md_propagator_t(timestep=20.0_dp, thermostat=MD_THERMOSTAT_LANGEVIN, &
                                   temperature=300.0_dp, relaxation_time=1000.0_dp)
      call cluster(whole, K, 300.0_dp, 2)
      reference%conserved_start = -1.25_dp
      reference%target_temperature = 300.5_dp
      reference%coordinates = whole%coordinates
      do i = 1, 40
         if (i == 21) then
            call write_md_restart(PATH, whole, Z, reference, io_error)
            call check(error,.not. io_error%has_error(), "the restart file should be written")
            if (allocated(error)) return
         end if
         call md_first_half(whole, propagator)
         call cluster_gradient(whole, K)
         call md_second_half(whole, propagator)
      end do

      allocate (resumed%masses, source=whole%masses)
      allocate (resumed%gradient(3, 6))
      call read_md_restart(PATH, Z, resumed, read_back, ignored, io_error)
      open (newunit=unit, file=PATH, status="old")
      close (unit, status="delete")
      call check(error,.not. io_error%has_error(), "the restart file should be read")
      if (allocated(error)) return
      call check(error, resumed%step, 20)
      if (allocated(error)) return
      call check(error, read_back%conserved_start, -1.25_dp, thr=0.0_dp)
      if (allocated(error)) return
      call check(error, read_back%target_temperature, 300.5_dp, thr=0.0_dp)
      if (allocated(error)) return

      call cluster_gradient(resumed, K)
      do i = 21, 40
         call md_first_half(resumed, propagator)
         call cluster_gradient(resumed, K)
         call md_second_half(resumed, propagator)
      end do
      call check(error, maxval(abs(resumed%coordinates - whole%coordinates)) <= 0.0_dp .and. &
                 maxval(abs(resumed%velocities - whole%velocities)) <= 0.0_dp .and. &
                 abs(resumed%thermostat_work - whole%thermostat_work) <= 0.0_dp .and. &
                 all(resumed%random%state == whole%random%state), &
                 "a continued trajectory should be the uninterrupted one to the bit")
   end subroutine test_restart_exact

   subroutine test_restart_atoms(error)
      type(error_type), allocatable, intent(out) :: error
      type(md_state_t) :: state
      type(md_reference_t) :: reference
      type(error_t) :: io_error
      character(len=*), parameter :: PATH = "test_md_atoms.restart"
      real(dp) :: ignored
      integer :: unit
      logical :: swapped_refused, short_refused

      call stretched_bond(state, 0.1_dp)
      reference%coordinates = state%coordinates
      call write_md_restart(PATH, state, [6, 8], reference, io_error)
      call read_md_restart(PATH, [8, 6], state, reference, ignored, io_error)
      swapped_refused = io_error%has_error()
      call io_error%clear()
      call read_md_restart(PATH, [6, 8, 1], state, reference, ignored, io_error)
      short_refused = io_error%has_error()
      open (newunit=unit, file=PATH, status="old")
      close (unit, status="delete")
      call check(error, swapped_refused, "atoms in another order must be refused")
      if (allocated(error)) return
      call check(error, short_refused, "another number of atoms must be refused")
   end subroutine test_restart_atoms

   subroutine test_restart_damage(error)
      !! Cut short, not a restart file at all, and not there
      type(error_type), allocatable, intent(out) :: error
      type(md_state_t) :: state
      type(md_reference_t) :: reference
      type(error_t) :: io_error
      character(len=*), parameter :: PATH = "test_md_damage.restart"
      character(len=256) :: line(40)
      real(dp) :: ignored
      integer :: unit, n, i, stat
      logical :: cut_refused, other_refused, missing_refused

      call stretched_bond(state, 0.1_dp)
      reference%coordinates = state%coordinates
      call write_md_restart(PATH, state, [6, 8], reference, io_error)
      open (newunit=unit, file=PATH, status="old", action="read")
      n = 0
      do
         read (unit, "(a)", iostat=stat) line(n + 1)
         if (stat /= 0) exit
         n = n + 1
      end do
      close (unit)

      open (newunit=unit, file=PATH, status="replace", action="write")
      do i = 1, n - 1
         write (unit, "(a)") trim(line(i))
      end do
      close (unit)
      call read_md_restart(PATH, [6, 8], state, reference, ignored, io_error)
      cut_refused = io_error%has_error()
      call io_error%clear()

      open (newunit=unit, file=PATH, status="replace", action="write")
      write (unit, "(a)") "2"
      close (unit)
      call read_md_restart(PATH, [6, 8], state, reference, ignored, io_error)
      other_refused = io_error%has_error()
      call io_error%clear()

      open (newunit=unit, file=PATH, status="old")
      close (unit, status="delete")
      call read_md_restart(PATH, [6, 8], state, reference, ignored, io_error)
      missing_refused = io_error%has_error()

      call check(error, cut_refused, "a file cut short must be refused")
      if (allocated(error)) return
      call check(error, other_refused, "some other file must be refused")
      if (allocated(error)) return
      call check(error, missing_refused, "a missing file must be refused")
   end subroutine test_restart_damage

   subroutine test_trajectory(error)
      !! Frames 0 to 5, resumed at 3, then at 4 with nothing to drop
      type(error_type), allocatable, intent(out) :: error
      type(md_state_t) :: state
      type(error_t) :: io_error
      character(len=*), parameter :: PATH = "test_md_trajectory.xyz"
      character(len=512) :: line
      integer :: unit, i, stat, step, mark, steps(12), n

      call stretched_bond(state, 0.1_dp)
      call open_md_trajectory(PATH, -1, unit, io_error)
      do i = 0, 5
         state%step = i
         call write_md_frame(unit, state, [6, 8], io_error)
      end do
      close (unit)

      do i = 3, 4
         call open_md_trajectory(PATH, i, unit, io_error)
         call check(error,.not. io_error%has_error(), "the trajectory should be continued")
         if (allocated(error)) return
         state%step = i + 1
         call write_md_frame(unit, state, [6, 8], io_error)
         close (unit)
      end do

      n = 0
      open (newunit=unit, file=PATH, status="old", action="read")
      do
         read (unit, "(a)", iostat=stat) line
         if (stat /= 0) exit
         mark = index(line, "step=")
         if (mark == 0) cycle
         read (line(mark + 5:), *) step
         n = n + 1
         steps(n) = step
      end do
      close (unit, status="delete")
      call check(error, n, 6)
      if (allocated(error)) return
      call check(error, all(steps(1:6) == [0, 1, 2, 3, 4, 5]), "one frame per step, in order")
      if (allocated(error)) return
      call check(error,.not. io_error%has_error(), "no write should have failed")
   end subroutine test_trajectory

   ! --- the deck -------------------------------------------------------------

   subroutine test_names(error)
      type(error_type), allocatable, intent(out) :: error
      integer :: i

      call check(error, md_thermostat_from_string("None"), MD_THERMOSTAT_NONE)
      if (allocated(error)) return
      call check(error, md_thermostat_from_string("LANGEVIN"), MD_THERMOSTAT_LANGEVIN)
      if (allocated(error)) return
      call check(error, md_thermostat_from_string("csvr"), MD_THERMOSTAT_BUSSI)
      if (allocated(error)) return
      call check(error, md_thermostat_from_string("maxwell-demon"), MD_THERMOSTAT_UNKNOWN)
      if (allocated(error)) return
      call check(error, md_thermostat_from_string(md_thermostat_to_string(MD_THERMOSTAT_BUSSI)), &
                 MD_THERMOSTAT_BUSSI)
      if (allocated(error)) return
      do i = MD_THERMOSTAT_NONE, MD_THERMOSTAT_BERENDSEN
         call check(error, md_thermostat_from_string(md_thermostat_to_string(i)), i)
         if (allocated(error)) return
      end do
      do i = MD_BAROSTAT_NONE, MD_BAROSTAT_BERENDSEN
         call check(error, md_barostat_from_string(md_barostat_to_string(i)), i)
         if (allocated(error)) return
      end do
      call check(error, md_barostat_from_string("thumb"), MD_BAROSTAT_UNKNOWN)
   end subroutine test_names

   subroutine test_driver(error)
      type(error_type), allocatable, intent(out) :: error

      call check(error, calc_type_from_string("Dynamics") == CALC_TYPE_DYNAMICS, "Dynamics")
      if (allocated(error)) return
      call check(error, calc_type_from_string("MolecularDynamics") == CALC_TYPE_DYNAMICS, &
                 "MolecularDynamics")
      if (allocated(error)) return
      call check(error, calc_type_from_string("aimd") == CALC_TYPE_DYNAMICS, "aimd")
      if (allocated(error)) return
      call check(error, calc_type_from_string(calc_type_to_string(CALC_TYPE_DYNAMICS)) &
                 == CALC_TYPE_DYNAMICS, "the name it gives itself has to parse")
   end subroutine test_driver

   subroutine test_adapter(error)
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(driver_config_t) :: driver
      type(error_t) :: refusal

      config%aimd_initial_temperature = 250.0_dp
      config%aimd_thermostat = "bussi"
      call config_to_driver(config, driver, error=refusal)
      call check(error,.not. refusal%has_error(), "a plain thermostat should be accepted")
      if (allocated(error)) return
      call check(error, driver%aimd%thermostat, MD_THERMOSTAT_BUSSI)
      if (allocated(error)) return
      call check(error, driver%aimd%thermostat_temperature, 250.0_dp, thr=0.0_dp, &
                 message="the thermostat defaults to the starting temperature")
      if (allocated(error)) return
      call check(error, driver%aimd%relaxation_time > 0.0_dp, "and to a usable time")
      if (allocated(error)) return

      ! A negative value is a mistake in the deck, not a request for the default.
      config%aimd_thermostat_temperature = -50.0_dp
      call config_to_driver(config, driver, error=refusal)
      call check(error, refusal%has_error(), "a negative thermostat temperature must be refused")
      if (allocated(error)) return
      call refusal%clear()
      deallocate (config%aimd_thermostat_temperature)

      config%aimd_relaxation_time = -10.0_dp
      call config_to_driver(config, driver, error=refusal)
      call check(error, refusal%has_error(), "a negative relaxation time must be refused")
      if (allocated(error)) return
      call refusal%clear()
      deallocate (config%aimd_relaxation_time)

      config%aimd_thermostat = "maxwell-demon"
      call config_to_driver(config, driver, error=refusal)
      call check(error, refusal%has_error(), "an unknown thermostat must be refused")
      if (allocated(error)) return
      call refusal%clear()

      deallocate (config%aimd_thermostat)
      config%aimd_thermostat_temperature = 300.0_dp
      call config_to_driver(config, driver, error=refusal)
      call check(error, refusal%has_error(), "a thermostat setting without one must be refused")
   end subroutine test_adapter

   subroutine test_adapter_barostat(error)
      type(error_type), allocatable, intent(out) :: error
      type(mqc_config_t) :: config
      type(driver_config_t) :: driver
      type(error_t) :: refusal

      config%aimd_thermostat = "nose-hoover"
      config%aimd_barostat = "mttk"
      config%aimd_pressure = 250.0_dp
      config%aimd_final_temperature = 500.0_dp
      config%aimd_chain_length = 5
      config%aimd_confinement_radius = 8.0_dp
      call config_to_driver(config, driver, error=refusal)
      call check(error,.not. refusal%has_error(), "a plain barostat should be accepted")
      if (allocated(error)) return
      call check(error, driver%aimd%barostat == MD_BAROSTAT_MTTK .and. &
                 driver%aimd%chain_length == 5, "the names and the chain")
      if (allocated(error)) return
      call check(error, driver%aimd%pressure, 250.0_dp, thr=0.0_dp)
      if (allocated(error)) return
      call check(error, driver%aimd%final_temperature, 500.0_dp, thr=0.0_dp)
      if (allocated(error)) return
      call check(error, driver%aimd%confinement_radius, 8.0_dp, thr=0.0_dp)
      if (allocated(error)) return

      config%aimd_compressibility = 1.0e-4_dp
      call config_to_driver(config, driver, error=refusal)
      call check(error, refusal%has_error(), "mttk has no use for a compressibility")
      if (allocated(error)) return
      call refusal%clear()

      config%aimd_barostat = "thumb"
      call config_to_driver(config, driver, error=refusal)
      call check(error, refusal%has_error(), "an unknown barostat must be refused")
      if (allocated(error)) return
      call refusal%clear()

      deallocate (config%aimd_barostat)
      call config_to_driver(config, driver, error=refusal)
      call check(error, refusal%has_error(), "a pressure with nothing to hold it must be refused")
      if (allocated(error)) return
      call refusal%clear()

      deallocate (config%aimd_pressure, config%aimd_compressibility)
      config%aimd_thermostat = "bussi"
      call config_to_driver(config, driver, error=refusal)
      call check(error, refusal%has_error(), "chain_length without a chain must be refused")
   end subroutine test_adapter_barostat

end module test_mqc_molecular_dynamics

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_molecular_dynamics, only: collect_mqc_molecular_dynamics_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0

   testsuites = [ &
                new_testsuite("mqc_molecular_dynamics", collect_mqc_molecular_dynamics_tests) &
                ]

   do is = 1, size(testsuites)
      write (*, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if

end program tester
