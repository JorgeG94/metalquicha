!! Rigid bodies in the integrator, on motions with answers
module test_mqc_md_rigid
   !! No quantum chemistry: the forces are springs between the atoms of
   !! different molecules. The `mqc_dynamics_efp_*` tests in CMakeLists.txt run
   !! the program on effective fragments.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use mqc_calculation_keywords, only: MD_THERMOSTAT_NONE, MD_THERMOSTAT_LANGEVIN, &
                                       MD_THERMOSTAT_BUSSI, MD_THERMOSTAT_NOSE_HOOVER, &
                                       MD_THERMOSTAT_ANDERSEN, md_thermostat_to_string
   use mqc_error, only: error_t
   use mqc_math_utils, only: cross_product
   use mqc_md_integrator, only: md_state_t, md_propagator_t, md_draw_velocities, &
                                md_first_half, md_second_half, md_kinetic_energy, &
                                md_temperature, md_conserved_energy, md_state_freedom, &
                                md_prepare
   use mqc_md_restart, only: write_md_restart, read_md_restart, md_reference_t
   use mqc_md_rigid, only: rigid_bodies_t
   use mqc_physical_constants, only: KB_HARTREE, AMU_TO_AU
   implicit none
   private

   public :: collect_mqc_md_rigid_tests

   real(dp), parameter :: SPRING = 0.002_dp   !! Hartree/Bohr^2
   real(dp), parameter :: WATER(3, 3) = reshape([ &
                                                0.0_dp, 0.0_dp, 0.0_dp, &
                                                1.43_dp, 1.11_dp, 0.0_dp, &
                                                -1.43_dp, 1.11_dp, 0.0_dp], [3, 3])   !! Bohr
   integer, parameter :: SIZES(3) = [3, 1, 3]
   integer, parameter :: MEMBERS(3, 3) = reshape([0, 2, 4, 1, -1, -1, 3, 5, 6], [3, 3])
      !! 0-based. The atoms of the two waters alternate with those of the other,
      !! and there is a single atom between them.
   integer, parameter :: ELEMENTS(7) = [8, 18, 1, 8, 1, 1, 1]
   real(dp), parameter :: MASSES(7) = [16.0_dp, 40.0_dp, 1.0_dp, 16.0_dp, 1.0_dp, 1.0_dp, 1.0_dp]

contains

   subroutine collect_mqc_md_rigid_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("symmetric_top_matches_exact", test_symmetric_top), &
                  new_unittest("free_asymmetric_top_conserves", test_asymmetric_top), &
                  new_unittest("projection_keeps_force_and_torque", test_projection), &
                  new_unittest("rigid_energy_is_second_order", test_order), &
                  new_unittest("rigid_motion_is_reversible", test_reversible), &
                  new_unittest("rigid_shapes_do_not_drift", test_shapes), &
                  new_unittest("rigid_thermostats_are_canonical", test_thermostats), &
                  new_unittest("rigid_restart_is_exact", test_restart), &
                  new_unittest("rigid_refuses_lines_and_shared_atoms", test_refusals) &
                  ]
   end subroutine collect_mqc_md_rigid_tests

   ! --- systems --------------------------------------------------------------

   subroutine single_body(state, points, masses, rate)
      !! One body turning at `rate` about its centre of mass, free
      type(md_state_t), intent(out) :: state
      real(dp), intent(in) :: points(:, :)   !! Bohr
      real(dp), intent(in) :: masses(:)      !! amu
      real(dp), intent(in) :: rate(3)        !! Radian per atomic unit of time
      type(error_t) :: err
      real(dp) :: centre(3)
      integer :: i, n

      n = size(masses)
      centre = matmul(points, masses)/sum(masses)
      allocate (state%masses, source=masses*AMU_TO_AU)
      allocate (state%coordinates(3, n), state%velocities(3, n), state%gradient(3, n), source=0.0_dp)
      do i = 1, n
         state%coordinates(:, i) = points(:, i) - centre
         state%velocities(:, i) = cross_product(rate, state%coordinates(:, i))
      end do
      call state%bodies%set([n], reshape([(i - 1, i=1, n)], [n, 1]), state%masses, &
                            state%coordinates, err)
   end subroutine single_body

   subroutine two_waters(state, temperature, seed)
      !! Two waters and an argon on springs, thermal
      type(md_state_t), intent(out) :: state
      real(dp), intent(in) :: temperature
      integer, intent(in) :: seed
      type(error_t) :: err
      integer :: i

      allocate (state%masses, source=MASSES*AMU_TO_AU)
      allocate (state%coordinates(3, 7), state%gradient(3, 7), source=0.0_dp)
      do i = 1, 3
         state%coordinates(:, MEMBERS(i, 1) + 1) = WATER(:, i)
         state%coordinates(:, MEMBERS(i, 3) + 1) = WATER([2, 3, 1], i) + [4.0_dp, 1.0_dp, 2.0_dp]
      end do
      state%coordinates(:, 2) = [-2.0_dp, -3.0_dp, 1.0_dp]
      call state%bodies%set(SIZES, MEMBERS, state%masses, state%coordinates, err)
      call state%random%seed(seed)
      call md_draw_velocities(state, temperature)
      call spring_gradient(state)
   end subroutine two_waters

   pure function molecule_of(atom) result(molecule)
      integer, intent(in) :: atom
      integer :: molecule

      integer, parameter :: MOLECULES(7) = [1, 2, 1, 3, 1, 3, 3]

      molecule = MOLECULES(atom)
   end function molecule_of

   pure subroutine spring_gradient(state)
      !! Every two atoms of different molecules on a spring of no length
      type(md_state_t), intent(inout) :: state
      real(dp) :: r(3)
      integer :: i, j

      state%potential = 0.0_dp
      state%gradient = 0.0_dp
      do i = 1, 7
         do j = i + 1, 7
            if (molecule_of(i) == molecule_of(j)) cycle
            r = state%coordinates(:, j) - state%coordinates(:, i)
            state%potential = state%potential + 0.5_dp*SPRING*sum(r**2)
            state%gradient(:, j) = state%gradient(:, j) + SPRING*r
            state%gradient(:, i) = state%gradient(:, i) - SPRING*r
         end do
      end do
   end subroutine spring_gradient

   subroutine advance(state, propagator, n_steps, largest)
      !! `n_steps` on the springs, and the largest departure of the conserved energy
      type(md_state_t), intent(inout) :: state
      type(md_propagator_t), intent(in) :: propagator
      integer, intent(in) :: n_steps
      real(dp), intent(out) :: largest
      real(dp) :: start
      integer :: i

      start = md_conserved_energy(state)
      largest = 0.0_dp
      do i = 1, n_steps
         call md_first_half(state, propagator)
         call spring_gradient(state)
         call md_second_half(state, propagator)
         largest = max(largest, abs(md_conserved_energy(state) - start))
      end do
   end subroutine advance

   pure function angular_momentum(state) result(total)
      type(md_state_t), intent(in) :: state
      real(dp) :: total(3)
      integer :: i

      total = 0.0_dp
      do i = 1, size(state%masses)
         total = total + state%masses(i)*cross_product(state%coordinates(:, i), state%velocities(:, i))
      end do
   end function angular_momentum

   ! --- free rotation --------------------------------------------------------

   subroutine test_symmetric_top(error)
      !! The axis of a free symmetric top goes round its angular momentum at
      !! `|L|/I`, `I` being the moment across the axis. Half the step, a quarter
      !! of the error.
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: S = 0.8660254037844386_dp
      real(dp), parameter :: AMMONIA(3, 4) = reshape([ &
                                                     0.0_dp, 0.0_dp, 0.0_dp, &
                                                     1.8_dp, 0.0_dp, 0.7_dp, &
                                                     -0.9_dp, 1.8_dp*S, 0.7_dp, &
                                                     -0.9_dp, -1.8_dp*S, 0.7_dp], [3, 4])
      real(dp), parameter :: LONG = 3000.0_dp
      real(dp) :: miss(2)
      integer :: i

      do i = 1, 2
         miss(i) = top_error(40.0_dp/real(2**(i - 1), dp))
      end do
      call check(error, miss(1) < 2.0e-3_dp, "the axis is not where the exact motion puts it")
      if (allocated(error)) return
      call check(error, miss(1)/miss(2), 4.0_dp, thr=0.2_dp, &
                 message="the error should fall as the square of the timestep")

   contains

      function top_error(dt) result(miss)
         !! How far the axis ends from where it should
         real(dp), intent(in) :: dt
         real(dp) :: miss

         type(md_state_t) :: state
         real(dp) :: momentum(3), about(3), axis(3), expected(3), angle, across, length
         integer :: k

         call single_body(state, AMMONIA, [14.0_dp, 1.0_dp, 1.0_dp, 1.0_dp], &
                          [2.0e-4_dp, 1.0e-4_dp, 4.0e-4_dp])
         momentum = angular_momentum(state)
         across = sum(state%masses*(state%coordinates(2, :)**2 + state%coordinates(3, :)**2))
         length = norm2(momentum)
         about = momentum/length
         axis = [0.0_dp, 0.0_dp, 1.0_dp]
         angle = length/across*LONG
         expected = axis*cos(angle) + cross_product(about, axis)*sin(angle) &
                    + about*dot_product(about, axis)*(1.0_dp - cos(angle))
         do k = 1, nint(LONG/dt)
            call state%bodies%drift(state%coordinates, state%velocities, dt)
         end do
         axis = cross_product(state%coordinates(:, 3) - state%coordinates(:, 2), &
                              state%coordinates(:, 4) - state%coordinates(:, 2))
         miss = norm2(axis/norm2(axis) - expected)
      end function top_error

   end subroutine test_symmetric_top

   subroutine test_asymmetric_top(error)
      !! Water tumbling about its middle axis: the momentum exactly, the energy
      !! without a trend
      type(error_type), allocatable, intent(out) :: error
      type(md_state_t) :: state
      real(dp) :: momentum(3), energy, largest
      integer :: i

      call single_body(state, WATER, [16.0_dp, 1.0_dp, 1.0_dp], [1.0e-6_dp, 5.0e-4_dp, 2.0e-6_dp])
      momentum = angular_momentum(state)
      energy = md_kinetic_energy(state)
      largest = 0.0_dp
      do i = 1, 20000
         call state%bodies%drift(state%coordinates, state%velocities, 40.0_dp)
         largest = max(largest, abs(md_kinetic_energy(state)/energy - 1.0_dp))
      end do
      call check(error, maxval(abs(angular_momentum(state) - momentum)) < 1.0e-10_dp*norm2(momentum), &
                 "a free body should keep its angular momentum")
      if (allocated(error)) return
      call check(error, largest < 1.0e-4_dp, "and its energy")
   end subroutine test_asymmetric_top

   subroutine test_projection(error)
      !! Arbitrary velocities lose nothing but what would deform the body
      type(error_type), allocatable, intent(out) :: error
      type(md_state_t) :: state
      real(dp) :: momentum(3), angular(3), apart(3), moving(3), again(3, 7)
      integer :: i, j, k, at, other

      call two_waters(state, 300.0_dp, 4)
      do i = 1, 7
         do k = 1, 3
            state%velocities(k, i) = 1.0e-3_dp*state%random%normal()
         end do
      end do
      momentum = matmul(state%velocities, state%masses)
      angular = angular_momentum(state)
      call state%bodies%project(state%coordinates, state%velocities)
      call check(error, maxval(abs(matmul(state%velocities, state%masses) - momentum)) < 1.0e-12_dp, &
                 "the momentum should be kept")
      if (allocated(error)) return
      call check(error, maxval(abs(angular_momentum(state) - angular)) < 1.0e-11_dp, &
                 "the angular momentum should be kept")
      if (allocated(error)) return
      do k = 1, 3, 2
         do i = 1, 3
            do j = i + 1, 3
               at = MEMBERS(i, k) + 1
               other = MEMBERS(j, k) + 1
               apart = state%coordinates(:, at) - state%coordinates(:, other)
               moving = state%velocities(:, at) - state%velocities(:, other)
               call check(error, abs(dot_product(apart, moving)) < 1.0e-16_dp, &
                          "no distance inside a molecule should be changing")
               if (allocated(error)) return
            end do
         end do
      end do
      again = state%velocities
      call state%bodies%project(state%coordinates, again)
      call check(error, maxval(abs(again - state%velocities)) < 1.0e-17_dp, &
                 "projecting twice should change nothing")
   end subroutine test_projection

   ! --- constant energy ------------------------------------------------------

   subroutine test_order(error)
      type(error_type), allocatable, intent(out) :: error
      type(md_state_t) :: coarse, fine
      real(dp) :: coarse_error, fine_error

      call two_waters(coarse, 300.0_dp, 5)
      call two_waters(fine, 300.0_dp, 5)
      call check(error, md_state_freedom(coarse), 6 + 3 + 6 - 3)
      if (allocated(error)) return
      call check(error, md_temperature(coarse), 300.0_dp, thr=1.0e-9_dp, &
                 message="the draw is rescaled to the temperature asked for")
      if (allocated(error)) return
      call advance(coarse, md_propagator_t(timestep=10.0_dp), 2000, coarse_error)
      call advance(fine, md_propagator_t(timestep=5.0_dp), 4000, fine_error)
      call check(error, coarse_error > 1.0e-9_dp, "these molecules barely move")
      if (allocated(error)) return
      call check(error, coarse_error/fine_error, 4.0_dp, thr=0.2_dp, &
                 message="the energy error should fall as the square of the timestep")
   end subroutine test_order

   subroutine test_reversible(error)
      type(error_type), allocatable, intent(out) :: error
      type(md_state_t) :: state, start
      real(dp) :: ignored

      call two_waters(state, 300.0_dp, 6)
      start = state
      call advance(state, md_propagator_t(timestep=20.0_dp), 200, ignored)
      call check(error, maxval(abs(state%coordinates - start%coordinates)) > 0.1_dp, &
                 "it should have gone somewhere")
      if (allocated(error)) return
      state%velocities = -state%velocities
      call advance(state, md_propagator_t(timestep=20.0_dp), 200, ignored)
      call check(error, maxval(abs(state%coordinates - start%coordinates)) < 1.0e-9_dp, &
                 "turned round, it should come back")
   end subroutine test_reversible

   subroutine test_shapes(error)
      !! The placement of an effective fragment is refused past 1e-6 Bohr
      type(error_type), allocatable, intent(out) :: error
      type(md_state_t) :: state
      real(dp) :: ignored
      integer :: i, j, k

      call two_waters(state, 300.0_dp, 7)
      call advance(state, md_propagator_t(timestep=20.0_dp), 50000, ignored)
      do k = 1, 3, 2
         do i = 1, 3
            do j = i + 1, 3
               call check(error, norm2(state%coordinates(:, MEMBERS(i, k) + 1) - &
                                       state%coordinates(:, MEMBERS(j, k) + 1)), &
                          norm2(WATER(:, i) - WATER(:, j)), thr=1.0e-12_dp, &
                          message="a molecule changed shape")
               if (allocated(error)) return
            end do
         end do
      end do
      call check(error, maxval(abs(matmul(state%velocities, state%masses))) < 1.0e-9_dp, &
                 "the centre of mass should be at rest")
   end subroutine test_shapes

   ! --- constant temperature -------------------------------------------------

   subroutine test_thermostats(error)
      !! `kT/2` in every degree of freedom, those of turning on their own too,
      !! and the spread of a canonical ensemble. Starts cold.
      type(error_type), allocatable, intent(out) :: error
      type(md_state_t) :: state
      type(md_propagator_t) :: propagator
      integer, parameter :: KINDS(4) = [MD_THERMOSTAT_LANGEVIN, MD_THERMOSTAT_BUSSI, &
                                        MD_THERMOSTAT_ANDERSEN, MD_THERMOSTAT_NOSE_HOOVER]
      integer, parameter :: SETTLE = 5000, N = 200000
      real(dp), parameter :: T = 300.0_dp
      character(len=:), allocatable :: name
      real(dp) :: kt, kinetic, sums(3), ndof
      integer :: i, which

      kt = KB_HARTREE*T
      do which = 1, size(KINDS)
         name = md_thermostat_to_string(KINDS(which))
         call two_waters(state, 30.0_dp, 11)
         propagator = md_propagator_t(timestep=20.0_dp, thermostat=KINDS(which), &
                                      temperature=T, relaxation_time=1000.0_dp)
         call md_prepare(state, propagator)
         sums = 0.0_dp
         do i = 1, SETTLE + N
            call md_first_half(state, propagator)
            call spring_gradient(state)
            call md_second_half(state, propagator)
            if (i <= SETTLE) cycle
            kinetic = md_kinetic_energy(state)
            sums = sums + [kinetic, kinetic**2, turning_energy(state)]/real(N, dp)
         end do
         ndof = real(md_state_freedom(state), dp)
         call check(error, sums(1)/(0.5_dp*ndof*kt), 1.0_dp, thr=0.03_dp, &
                    message="mean kinetic energy under "//name)
         if (allocated(error)) return
         call check(error, (sums(2) - sums(1)**2)/(0.5_dp*ndof*kt**2), 1.0_dp, thr=0.1_dp, &
                    message="spread of the kinetic energy under "//name)
         if (allocated(error)) return
         call check(error, sums(3)/(3.0_dp*kt), 1.0_dp, thr=0.05_dp, &
                    message="kinetic energy of the two waters' turning under "//name)
         if (allocated(error)) return
      end do
   end subroutine test_thermostats

   pure function turning_energy(state) result(energy)
      !! Kinetic energy of the waters about their own centres of mass
      type(md_state_t), intent(in) :: state
      real(dp) :: energy
      real(dp) :: common(3)
      integer :: k

      energy = 0.0_dp
      do k = 1, 3, 2
         associate (at => MEMBERS(:, k) + 1)
            common = matmul(state%velocities(:, at), state%masses(at))/sum(state%masses(at))
            energy = energy + 0.5_dp*sum(state%masses(at)*sum(state%velocities(:, at)**2, dim=1)) &
                     - 0.5_dp*sum(state%masses(at))*sum(common**2)
         end associate
      end do
   end function turning_energy

   ! --- files and refusals ---------------------------------------------------

   subroutine test_restart(error)
      !! Stop, write, read, go on: the same bits as never having stopped
      type(error_type), allocatable, intent(out) :: error
      type(md_state_t) :: whole, resumed
      type(md_propagator_t) :: propagator
      type(md_reference_t) :: reference, read_back
      type(error_t) :: err
      character(len=*), parameter :: PATH = "test_md_rigid.restart"
      real(dp) :: ignored
      integer :: unit

      propagator = md_propagator_t(timestep=20.0_dp, thermostat=MD_THERMOSTAT_LANGEVIN, &
                                   temperature=300.0_dp, relaxation_time=1000.0_dp)
      call two_waters(whole, 300.0_dp, 2)
      reference%coordinates = whole%coordinates
      call advance(whole, propagator, 20, ignored)
      call write_md_restart(PATH, whole, ELEMENTS, reference, err)
      call advance(whole, propagator, 20, ignored)

      allocate (resumed%masses, source=whole%masses)
      allocate (resumed%gradient(3, 7))
      call read_md_restart(PATH, ELEMENTS, resumed, read_back, ignored, err)
      open (newunit=unit, file=PATH, status="old")
      close (unit, status="delete")
      call check(error,.not. err%has_error(), "the restart file should be read")
      if (allocated(error)) return
      call resumed%bodies%set(SIZES, MEMBERS, resumed%masses, read_back%coordinates, err)
      call spring_gradient(resumed)
      call advance(resumed, propagator, 20, ignored)
      call check(error, maxval(abs(resumed%coordinates - whole%coordinates)) <= 0.0_dp .and. &
                 maxval(abs(resumed%velocities - whole%velocities)) <= 0.0_dp, &
                 "a continued trajectory should be the uninterrupted one to the bit")
   end subroutine test_restart

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      type(rigid_bodies_t) :: bodies
      type(error_t) :: err
      real(dp), parameter :: LINE(3, 3) = reshape([0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, &
                                                   -2.0_dp, -2.0_dp, 0.0_dp], [3, 3])

      call bodies%set([3], reshape([0, 1, 2], [3, 1]), [1.0_dp, 2.0_dp, 3.0_dp], LINE, err)
      call check(error, err%has_error(), "atoms on one line must be refused")
      if (allocated(error)) return
      call err%clear()
      call bodies%set([2], reshape([0, 1], [2, 1]), [1.0_dp, 2.0_dp], LINE(:, 1:2), err)
      call check(error, err%has_error(), "two atoms must be refused")
      if (allocated(error)) return
      call err%clear()
      call bodies%set([1, 2], reshape([0, -1, 0, 1], [2, 2]), [1.0_dp, 2.0_dp, 3.0_dp], WATER, err)
      call check(error, err%has_error(), "an atom in two fragments and one in none must be refused")
      if (allocated(error)) return
      call check(error, bodies%n, 0, "a refused set should leave no bodies")
   end subroutine test_refusals

end module test_mqc_md_rigid

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_md_rigid, only: collect_mqc_md_rigid_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0

   testsuites = [ &
                new_testsuite("mqc_md_rigid", collect_mqc_md_rigid_tests) &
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
