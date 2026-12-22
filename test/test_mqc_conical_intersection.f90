module test_mqc_conical_intersection
   !! The conical intersection search, on a model whose answer is known
   !!
   !! Two diabatic states of two "atoms" with a linear coupling between them.
   !! `u` is the atom-to-atom vector:
   !!
   !!     H11 = S + a (u_x - X0),   H22 = S - a (u_x - X0),   H12 = b u_y
   !!     S   = k/2 (|u| - R0)^2 + SHIFT (u_x - X0)
   !!
   !! The gap is `2 sqrt(a^2 (u_x - X0)^2 + b^2 u_y^2)`, so the states meet on
   !! the line `u = (X0, 0, z)` and on it the lowest point is where `|u| = R0`,
   !! `z = sqrt(R0^2 - X0^2)`, at mean energy zero. `SHIFT` slopes the mean
   !! energy across the seam, so the minimum of the seam is not a minimum of the
   !! mean: a search that only minimised that would end somewhere else.
   !!
   !! The model answers three questions an electronic structure cannot answer
   !! exactly: whether DL-FIND was handed the energies, gradients and coupling
   !! in the order it expects, whether the tolerance reaches the quantity it is
   !! about, and whether the sign of the coupling matters.
   use testdrive, only: new_unittest, unittest_type, error_type, check, skip_test
   use mqc_conical_intersection, only: seam_gradient, projection_gradient, penalty_gradient
   use mqc_dlfind_bridge, only: dlfind_optimize, dlfind_available
   use mqc_optimizer_types, only: optimizer_settings_t, OPT_TARGET_CONICAL, &
                                  CONICAL_METHOD_PENALTY, CONICAL_METHOD_PROJECTION, &
                                  OPT_COORDS_CARTESIAN
   use mqc_physical_constants, only: HARTREE_TO_KCALMOL
   use mqc_error, only: error_t
   use pic_types, only: dp
   implicit none
   private
   public :: collect_mqc_conical_intersection_tests

   real(dp), parameter :: SLOPE_A = 0.10_dp, SLOPE_B = 0.07_dp
   real(dp), parameter :: SPRING = 0.30_dp, R0 = 2.5_dp, X0 = 1.5_dp
   real(dp), parameter :: SHIFT = 0.04_dp
   real(dp), parameter :: Z_SEAM = 2.0_dp   !! sqrt(R0^2 - X0^2)

   integer :: n_calls = 0
      !! Evaluations of the model in the current search
   logical :: coupling_was_asked = .false.
   real(dp) :: last_gap = 0.0_dp

contains

   subroutine collect_mqc_conical_intersection_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("seam_gradient_projects_the_plane", test_seam_gradient), &
                  new_unittest("seam_gradient_ignores_sign_and_order", test_invariance), &
                  new_unittest("penalty_gradient_is_a_derivative", test_penalty_derivative), &
                  new_unittest("projection_gradient_at_the_model_seam", test_projection_at_seam), &
                  new_unittest("projection_search_finds_the_model_seam", test_projection_search), &
                  new_unittest("penalty_search_finds_the_model_seam", test_penalty_search) &
                  ]
   end subroutine collect_mqc_conical_intersection_tests

   subroutine two_state_model(n_atoms, coords, energies, gradients, coupling, &
                              need_coupling, status)
      !! The model above, as `state_pair_gradients_i`
      !!
      !! The sign of the coupling flips on every call, which is what a CI
      !! solver may do.
      integer, intent(in) :: n_atoms
      real(dp), intent(in) :: coords(3, n_atoms)
      real(dp), intent(out) :: energies(2)
      real(dp), intent(out) :: gradients(3, n_atoms, 2)
      real(dp), intent(out) :: coupling(3, n_atoms)
      logical, intent(in) :: need_coupling
      integer, intent(out) :: status

      real(dp) :: u(3), r, mean, dmean(3), delta, w, half, cosine, sine
      real(dp) :: d_delta(3), d_w(3), d_half(3), h(3)

      n_calls = n_calls + 1
      status = 0
      u = coords(:, 2) - coords(:, 1)
      r = norm2(u)
      mean = 0.5_dp*SPRING*(r - R0)**2 + SHIFT*(u(1) - X0)
      dmean = SPRING*(r - R0)*u/r
      dmean(1) = dmean(1) + SHIFT

      delta = SLOPE_A*(u(1) - X0)
      w = SLOPE_B*u(2)
      d_delta = [SLOPE_A, 0.0_dp, 0.0_dp]
      d_w = [0.0_dp, SLOPE_B, 0.0_dp]
      half = sqrt(delta**2 + w**2)
      ! cos and sin of twice the mixing angle. At the crossing itself any angle
      ! is an eigenvector pair, so take the unmixed one.
      cosine = 1.0_dp
      sine = 0.0_dp
      if (half > 0.0_dp) then
         cosine = delta/half
         sine = w/half
      end if
      d_half = cosine*d_delta + sine*d_w
      h = cosine*d_w - sine*d_delta
      if (mod(n_calls, 2) == 0) h = -h

      energies = [mean - half, mean + half]
      last_gap = 2.0_dp*half
      gradients(:, 2, 1) = dmean - d_half
      gradients(:, 2, 2) = dmean + d_half
      gradients(:, 1, :) = -gradients(:, 2, :)
      coupling = 0.0_dp
      if (need_coupling) then
         coupling_was_asked = .true.
         coupling(:, 2) = h
         coupling(:, 1) = -h
      end if
   end subroutine two_state_model

   subroutine unused_energy(n_atoms, coords, energy, gradient, status)
      !! The ordinary evaluator, which a conical search must never call
      integer, intent(in) :: n_atoms
      real(dp), intent(in) :: coords(3, n_atoms)
      real(dp), intent(out) :: energy
      real(dp), intent(out) :: gradient(3, n_atoms)
      integer, intent(out) :: status

      energy = 0.0_dp
      gradient = 0.0_dp*coords
      status = 1
   end subroutine unused_energy

   subroutine ignore_step(n_atoms, coords, energy)
      integer, intent(in) :: n_atoms
      real(dp), intent(in) :: coords(3, n_atoms)
      real(dp), intent(in) :: energy

      associate (n => n_atoms, c => coords, e => energy)
      end associate
   end subroutine ignore_step

   pure subroutine some_vectors(gradients, coupling)
      !! Two gradients and a coupling with nothing special about them
      real(dp), intent(out) :: gradients(3, 3, 2), coupling(3, 3)
      integer :: i, j

      do j = 1, 3
         do i = 1, 3
            gradients(i, j, 1) = sin(1.0_dp*i + 2.0_dp*j)
            gradients(i, j, 2) = cos(3.0_dp*i - 1.0_dp*j)
            coupling(i, j) = sin(0.7_dp*i*j)
         end do
      end do
   end subroutine some_vectors

   subroutine test_seam_gradient(error)
      !! What is left is orthogonal to both directions, and nothing else went
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: gradients(3, 3, 2), coupling(3, 3), left(3, 3), mean(3, 3), g(3, 3)
      real(dp) :: removed(3, 3), normal(3, 3)

      call some_vectors(gradients, coupling)
      g = gradients(:, :, 2) - gradients(:, :, 1)
      mean = 0.5_dp*(gradients(:, :, 1) + gradients(:, :, 2))
      left = seam_gradient(gradients, coupling)
      call check(error, abs(sum(left*g)) < 1.0e-12_dp .and. &
                 abs(sum(left*coupling)) < 1.0e-12_dp, &
                 "nothing should be left along the difference or the coupling")
      if (allocated(error)) return

      ! The part removed lies in the plane: it is orthogonal to anything that is
      ! orthogonal to both, `left` included.
      removed = mean - left
      normal = left
      call check(error, abs(sum(removed*normal)) < 1.0e-12_dp)
      if (allocated(error)) return

      ! A vanishing coupling takes no direction out. Symmetry does this.
      coupling = 0.0_dp
      left = seam_gradient(gradients, coupling)
      call check(error, maxval(abs(left - (mean - g*sum(g*mean)/sum(g*g)))) < 1.0e-12_dp, &
                 "without a coupling only the difference should be projected out")
   end subroutine test_seam_gradient

   subroutine test_invariance(error)
      !! The CI phase, the order of the pair and its mixing do not show
      !!
      !! At a degeneracy any rotation of the two states is as good as any other,
      !! and a rotation by theta turns (g/2, h) by 2 theta within the plane.
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: gradients(3, 3, 2), coupling(3, 3), left(3, 3), mean(3, 3), g(3, 3)
      real(dp) :: mixed(3, 3, 2), mixed_h(3, 3)
      real(dp), parameter :: ANGLE = 0.83_dp

      call some_vectors(gradients, coupling)
      left = seam_gradient(gradients, coupling)
      call check(error, maxval(abs(left - seam_gradient(gradients, -coupling))) < 1.0e-12_dp)
      if (allocated(error)) return
      call check(error, maxval(abs(left - seam_gradient(gradients(:, :, [2, 1]), &
                                                        coupling))) < 1.0e-12_dp)
      if (allocated(error)) return

      mean = 0.5_dp*(gradients(:, :, 1) + gradients(:, :, 2))
      g = 0.5_dp*(gradients(:, :, 2) - gradients(:, :, 1))
      mixed_h = cos(2.0_dp*ANGLE)*coupling - sin(2.0_dp*ANGLE)*g
      g = cos(2.0_dp*ANGLE)*g + sin(2.0_dp*ANGLE)*coupling
      mixed(:, :, 1) = mean - g
      mixed(:, :, 2) = mean + g
      call check(error, maxval(abs(left - seam_gradient(mixed, mixed_h))) < 1.0e-12_dp, &
                 "mixing a degenerate pair should not change the plane")
   end subroutine test_invariance

   subroutine test_penalty_derivative(error)
      !! The penalty gradient against a central difference of the penalty itself
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: STRENGTH = 5.0_dp, WIDTH = 5.0_dp, STEP = 1.0e-5_dp
      real(dp) :: coords(3, 2), energies(2), gradients(3, 2, 2), coupling(3, 2)
      real(dp) :: analytic(3, 2), value(2), shifted(3, 2), worst
      integer :: i, j, k, status

      coords(:, 1) = [0.1_dp, -0.2_dp, 0.3_dp]
      coords(:, 2) = [1.7_dp, 0.05_dp, 2.0_dp]
      call two_state_model(2, coords, energies, gradients, coupling, .false., status)
      analytic = penalty_gradient(energies, gradients, STRENGTH, WIDTH)

      worst = 0.0_dp
      do j = 1, 2
         do i = 1, 3
            do k = 1, 2
               shifted = coords
               shifted(i, j) = shifted(i, j) + STEP*merge(1.0_dp, -1.0_dp, k == 1)
               call two_state_model(2, shifted, energies, gradients, coupling, .false., status)
               value(k) = 0.5_dp*sum(energies) + STRENGTH*HARTREE_TO_KCALMOL*WIDTH**2/ &
                          HARTREE_TO_KCALMOL**2* &
                          log(1.0_dp + ((energies(2) - energies(1))*HARTREE_TO_KCALMOL/WIDTH)**2)
            end do
            worst = max(worst, abs(analytic(i, j) - (value(1) - value(2))/(2.0_dp*STEP)))
         end do
      end do
      write (*, "(a,es10.2)") "    penalty gradient, max |analytic - numerical| = ", worst
      call check(error, worst < 1.0e-6_dp, "the penalty gradient should be its derivative")
   end subroutine test_penalty_derivative

   subroutine test_projection_at_seam(error)
      !! Zero at the answer, although neither state is stationary there
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: coords(3, 2), energies(2), gradients(3, 2, 2), coupling(3, 2)
      integer :: status

      coords = 0.0_dp
      coords(:, 2) = [X0, 0.0_dp, Z_SEAM]
      call two_state_model(2, coords, energies, gradients, coupling, .true., status)
      call check(error, maxval(abs(projection_gradient(energies, gradients, coupling))) < &
                 1.0e-12_dp)
      if (allocated(error)) return
      call check(error, maxval(abs(gradients)) > 1.0e-2_dp, &
                 "the states themselves should still slope, or the test shows nothing")
   end subroutine test_projection_at_seam

   subroutine search_model(method, strength, separation, energy, err)
      !! Run one search from a point off the seam, and return the atom-to-atom vector
      integer, intent(in) :: method
      real(dp), intent(in) :: strength
      real(dp), intent(out) :: separation(3)
      real(dp), intent(out) :: energy
      type(error_t), intent(inout) :: err

      type(optimizer_settings_t) :: settings
      real(dp) :: coords(3, 2)

      settings%target = OPT_TARGET_CONICAL
      settings%conical_method = method
      settings%conical_states = [1, 2]
      settings%conical_penalty_strength = strength
      settings%coordinates = OPT_COORDS_CARTESIAN
      settings%gradient_tolerance = 1.0e-5_dp
      settings%max_steps = 400

      coords(:, 1) = 0.0_dp
      coords(:, 2) = [1.9_dp, 0.4_dp, 1.5_dp]
      n_calls = 0
      coupling_was_asked = .false.
      call dlfind_optimize(settings, 2, [1, 1], [1, 1], coords, unused_energy, ignore_step, &
                           energy, err, state_pair=two_state_model)
      separation = coords(:, 2) - coords(:, 1)
   end subroutine search_model

   subroutine test_projection_search(error)
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      real(dp) :: u(3), energy

      if (.not. dlfind_available()) then
         call skip_test(error, "built without DL-FIND")
         return
      end if
      call search_model(CONICAL_METHOD_PROJECTION, 5.0_dp, u, energy, err)
      write (*, "(a,3f12.7,a,es10.2,a,es10.2,a,i0)") "    projection: u =", u, "  gap ", &
         last_gap, "  mean energy ", energy, "  evaluations ", n_calls
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, coupling_was_asked, "the projection should ask for the coupling")
      if (allocated(error)) return
      call check(error, last_gap < 1.0e-5_dp, "the gap should close")
      if (allocated(error)) return
      call check(error, maxval(abs(u - [X0, 0.0_dp, Z_SEAM])) < 1.0e-4_dp, &
                 "the search should end at the lowest point of the seam")
      if (allocated(error)) return
      call check(error, abs(energy) < 1.0e-5_dp, "whose mean energy is zero")
   end subroutine test_projection_search

   subroutine test_penalty_search(error)
      !! The penalty leaves a gap, inversely proportional to its strength
      !!
      !! Along the seam's normal the penalty is stationary where
      !! `2 c_1 gap |d gap| = |SHIFT|` in atomic units, which with
      !! `|d gap/du_x| = 2 a` gives the residual gap exactly while the gap is
      !! small beside the width.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      real(dp) :: u(3), energy, predicted, strength
      integer :: i

      if (.not. dlfind_available()) then
         call skip_test(error, "built without DL-FIND")
         return
      end if
      do i = 1, 2
         strength = merge(1.0_dp, 5.0_dp, i == 1)
         call search_model(CONICAL_METHOD_PENALTY, strength, u, energy, err)
         predicted = SHIFT/(2.0_dp*strength*HARTREE_TO_KCALMOL*2.0_dp*SLOPE_A)
         write (*, "(a,f5.1,a,3f12.7,a,es11.3,a,es11.3,a,i0)") "    penalty ", strength, &
            ": u =", u, "  gap ", last_gap, "  predicted ", predicted, "  evaluations ", n_calls
         call check(error,.not. err%has_error(), err%get_message())
         if (allocated(error)) return
         call check(error,.not. coupling_was_asked, "the penalty needs no coupling")
         if (allocated(error)) return
         call check(error, abs(last_gap - predicted) < 0.05_dp*predicted, &
                    "the residual gap should be the one the penalty implies")
         if (allocated(error)) return
         call check(error, maxval(abs(u - [X0, 0.0_dp, Z_SEAM])) < 5.0e-3_dp, &
                    "the search should end beside the lowest point of the seam")
         if (allocated(error)) return
      end do
   end subroutine test_penalty_search

end module test_mqc_conical_intersection

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_conical_intersection, only: collect_mqc_conical_intersection_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_conical_intersection", &
                               collect_mqc_conical_intersection_tests)]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if
end program tester
