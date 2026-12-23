!! Analytic gradients of the EFP2 electrostatics and polarization
module mqc_czt_efp_multipole_gradient
   !! What a rigid fragment feels through the two terms that are sums over
   !! stored tensors at points, with no integral in them.
   !!
   !! A fragment feels a pair of points in three ways: the force on its point,
   !! the lever arm of that force about the fragment's origin, and the turning
   !! of the moments the point carries. `pair_derivative` gives all three for
   !! two points, and both terms are sums over it. An induced dipole in a field
   !! is a permanent dipole's energy, so the polarization needs no kernel of its
   !! own, only its own dipoles.
   !!
   !! Everything is `dE/dx`, not a force. A turn is `v -> v + w x v` about the
   !! point the fragment's translation puts its potential's origin at.
   use pic_types, only: dp
   use mqc_error, only: error_t
   use mqc_math_utils, only: cross_product
   use mqc_czt_efp_read, only: efp_fragment_t
   use mqc_czt_efp_interaction, only: efp_system_t, induction_t, build_induction, &
                                      solve_induced_dipoles, induced_field, &
                                      induction_damping_factor, induction_damping_slope, &
                                      penetration_slope
   implicit none
   private

   public :: electrostatic_gradient
   public :: polarization_gradient

   type :: moments_t
      !! The multipoles one point carries, second and third moments not traceless
      real(dp) :: q = 0.0_dp
      real(dp) :: d(3) = 0.0_dp
      real(dp) :: quad(3, 3) = 0.0_dp         !! Symmetric
      real(dp) :: oct(3, 3, 3) = 0.0_dp       !! Fully symmetric
   end type moments_t

contains

   subroutine electrostatic_gradient(system, translational, rotational)
      !! The gradient of `electrostatic_energy` through the octupole, screened
      type(efp_system_t), intent(in) :: system
      real(dp), intent(out) :: translational(:, :)   !! (3, n_fragments), Hartree/Bohr
      real(dp), intent(out) :: rotational(:, :)
         !! (3, n_fragments), Hartree/radian, about `system%offset`

      type(moments_t), allocatable :: at(:)
      real(dp) :: r(3), slope(3), turn_a(3), turn_b(3)
      real(dp) :: energy
      integer :: a, b, fa, fb, n_points

      n_points = system%n_points
      allocate (at(n_points))
      do a = 1, n_points
         at(a) = moments_t(system%charge(a), system%dipole(:, a), system%quad(:, :, a), &
                           system%oct(:, :, :, a))
      end do

      translational = 0.0_dp
      rotational = 0.0_dp
      !$omp parallel do default(none) schedule(guided) &
      !$omp private(a, b, fa, fb, r, slope, turn_a, turn_b, energy) &
      !$omp shared(system, at, n_points) &
      !$omp reduction(+:translational, rotational) if(n_points >= 64)
      do a = 1, n_points - 1
         fa = system%fragment_of(a)
         do b = a + 1, n_points
            fb = system%fragment_of(b)
            if (fa == fb) cycle
            r = system%points(:, b) - system%points(:, a)
            call pair_derivative(at(a), at(b), r, energy, slope, turn_a, turn_b)
            if (system%has_screening) then
               slope = slope + penetration_slope(system, a, b, norm2(r))*r
            end if
            translational(:, fa) = translational(:, fa) - slope
            translational(:, fb) = translational(:, fb) + slope
            rotational(:, fa) = rotational(:, fa) + turn_a &
                                - cross_product(system%points(:, a) - system%offset(:, fa), slope)
            rotational(:, fb) = rotational(:, fb) + turn_b &
                                + cross_product(system%points(:, b) - system%offset(:, fb), slope)
         end do
      end do
      !$omp end parallel do
   end subroutine electrostatic_gradient

   subroutine polarization_gradient(system, fragments, translational, rotational, error, damping)
      !! The gradient of `polarization_energy`
      !!
      !! With `F` the static field, `T` the dipole tensor between fragments and
      !! `A` the polarizabilities, the energy is `-1/2 mu.F` with
      !! `mu = A (F + T mu)`. **`A` is not symmetric, so the energy is not
      !! stationary in `mu`**, and its derivative needs a second set of dipoles,
      !! `nu = A^T (F + T nu)`:
      !!
      !!     dE = -1/2 [ (mu + nu).dF + nu.dT mu + (F + T nu).dA (F + T mu) ]
      !!
      !! `mu` in place of `nu` is exact only for a symmetric `A`. The first two
      !! parts are energies of dipoles held fixed, against permanent multipoles
      !! and against each other. In the last, `A` turns with its fragment, which
      !! leaves `-1/2 [ mu x (F + T nu) + nu x (F + T mu) ]` as its torque.
      type(efp_system_t), intent(in) :: system
      type(efp_fragment_t), intent(in) :: fragments(:)
      real(dp), intent(out) :: translational(:, :)   !! (3, n_fragments), Hartree/Bohr
      real(dp), intent(out) :: rotational(:, :)
         !! (3, n_fragments), Hartree/radian, about `system%offset`
      type(error_t), intent(inout) :: error
      real(dp), intent(in), optional :: damping      !! As in `polarization_energy`

      type(induction_t) :: ind
      type(moments_t) :: source, induced
      real(dp), allocatable :: mu(:, :), nu(:, :)
      real(dp) :: r(3), slope(3), turn_source(3), turn_induced(3)
      real(dp) :: arm_i(3), arm_k(3)
      real(dp) :: energy, dist, factor
      integer :: i, k, fi, fk

      translational = 0.0_dp
      rotational = 0.0_dp
      call build_induction(system, fragments, ind, damping)
      if (ind%n_pol == 0) return
      call solve_induced_dipoles(ind, .false., mu, error)
      if (error%has_error()) return
      call solve_induced_dipoles(ind, .true., nu, error)
      if (error%has_error()) return

      !$omp parallel do default(none) schedule(static) &
      !$omp private(i, k, fi, fk, r, slope, turn_source, turn_induced, arm_i, arm_k) &
      !$omp private(energy, dist, factor, source, induced) &
      !$omp shared(system, ind, mu, nu) &
      !$omp reduction(+:translational, rotational) if(ind%n_pol >= 32)
      do i = 1, ind%n_pol
         fi = ind%owner(i)
         arm_i = ind%centres(:, i) - system%offset(:, fi)
         rotational(:, fi) = rotational(:, fi) &
                             - 0.5_dp*(cross_product(mu(:, i), induced_field(ind, nu, i)) &
                                       + cross_product(nu(:, i), induced_field(ind, mu, i)))

         induced = moments_t(d=mu(:, i) + nu(:, i))
         do k = 1, system%n_points
            fk = system%fragment_of(k)
            if (fk == fi) cycle
            r = ind%centres(:, i) - system%points(:, k)
            ! No octupole: the static field stops at the quadrupole.
            source = moments_t(system%charge(k), system%dipole(:, k), system%quad(:, :, k))
            call pair_derivative(source, induced, r, energy, slope, turn_source, turn_induced)
            dist = norm2(r)
            factor = 0.5_dp*induction_damping_factor(ind%damp, dist)
            slope = factor*slope + 0.5_dp*induction_damping_slope(ind%damp, dist)*energy*r
            arm_k = system%points(:, k) - system%offset(:, fk)
            translational(:, fi) = translational(:, fi) + slope
            translational(:, fk) = translational(:, fk) - slope
            rotational(:, fi) = rotational(:, fi) + cross_product(arm_i, slope)
            rotational(:, fk) = rotational(:, fk) + factor*turn_source &
                                - cross_product(arm_k, slope)
         end do

         ! Every ordered pair: `nu_i.T mu_k` is not `mu_i.T nu_k`.
         induced = moments_t(d=nu(:, i))
         do k = 1, ind%n_pol
            fk = ind%owner(k)
            if (fk == fi) cycle
            r = ind%centres(:, i) - ind%centres(:, k)
            source = moments_t(d=mu(:, k))
            call pair_derivative(source, induced, r, energy, slope, turn_source, turn_induced)
            dist = norm2(r)
            slope = 0.5_dp*(induction_damping_factor(ind%damp, dist)*slope &
                            + induction_damping_slope(ind%damp, dist)*energy*r)
            arm_k = ind%centres(:, k) - system%offset(:, fk)
            translational(:, fi) = translational(:, fi) + slope
            translational(:, fk) = translational(:, fk) - slope
            rotational(:, fi) = rotational(:, fi) + cross_product(arm_i, slope)
            rotational(:, fk) = rotational(:, fk) - cross_product(arm_k, slope)
         end do
      end do
      !$omp end parallel do
   end subroutine polarization_gradient

   pure subroutine pair_derivative(a, b, r, energy, slope, turn_a, turn_b)
      !! The multipole energy of two points and its derivatives
      !!
      !! The energy is `pair_energy` of `mqc_czt_efp_interaction` at its highest
      !! rank, in the same terms and with the same truncation: octupoles meet
      !! charges and nothing else. Each term is a polynomial `p` in `r` over a
      !! power of `R`, so its slope is `dp/R^n - n p r/R^(n+2)`.
      !!
      !! The derivative with respect to a moment is contracted straight to the
      !! torque on it: `d x G` for a dipole, twice the antisymmetric part of
      !! `Q G` for a quadrupole. Anything isotropic in `G` turns nothing and is
      !! left out.
      type(moments_t), intent(in) :: a, b
      real(dp), intent(in) :: r(3)                  !! From `a` to `b`, Bohr
      real(dp), intent(out) :: energy
      real(dp), intent(out) :: slope(3)             !! `dE/dr`
      real(dp), intent(out) :: turn_a(3), turn_b(3)
         !! `dE/dw` for turning each point's moments in place

      real(dp) :: r2, inv, inv2, inv3, inv5, inv7, inv9
      real(dp) :: r_da, r_db, da_db, tr_a, tr_b
      real(dp) :: qa_r(3), qb_r(3)
      real(dp) :: r_qa_r, r_qb_r
      real(dp) :: oa_rr(3), ob_rr(3), oa_tr(3), ob_tr(3)
      real(dp) :: gd_a(3), gd_b(3), gq_a(3, 3), gq_b(3, 3), rr(3, 3)
      real(dp) :: dp_dr(3)
      real(dp) :: p, mixed, squares
      integer :: k

      r2 = dot_product(r, r)
      inv2 = 1.0_dp/r2
      inv = sqrt(inv2)
      inv3 = inv*inv2
      inv5 = inv3*inv2
      inv7 = inv5*inv2
      inv9 = inv7*inv2
      rr = outer(r, r)
      r_da = dot_product(r, a%d)
      r_db = dot_product(r, b%d)
      da_db = dot_product(a%d, b%d)
      qa_r = matmul(a%quad, r)
      qb_r = matmul(b%quad, r)
      r_qa_r = dot_product(r, qa_r)
      r_qb_r = dot_product(r, qb_r)
      tr_a = a%quad(1, 1) + a%quad(2, 2) + a%quad(3, 3)
      tr_b = b%quad(1, 1) + b%quad(2, 2) + b%quad(3, 3)

      ! Charge-charge.
      energy = a%q*b%q*inv
      slope = -a%q*b%q*inv3*r

      ! Charge-dipole.
      p = b%q*r_da - a%q*r_db
      energy = energy + p*inv3
      slope = slope + (b%q*a%d - a%q*b%d)*inv3 - 3.0_dp*p*inv5*r
      gd_a = b%q*inv3*r
      gd_b = -a%q*inv3*r

      ! Dipole-dipole.
      energy = energy + da_db*inv3 - 3.0_dp*r_da*r_db*inv5
      slope = slope - 3.0_dp*(da_db*r + r_da*b%d + r_db*a%d)*inv5 &
              + 15.0_dp*r_da*r_db*inv7*r
      gd_a = gd_a + b%d*inv3 - 3.0_dp*r_db*inv5*r
      gd_b = gd_b + a%d*inv3 - 3.0_dp*r_da*inv5*r

      ! Charge-quadrupole.
      p = 0.5_dp*(a%q*(3.0_dp*r_qb_r - r2*tr_b) + b%q*(3.0_dp*r_qa_r - r2*tr_a))
      dp_dr = a%q*(3.0_dp*qb_r - tr_b*r) + b%q*(3.0_dp*qa_r - tr_a*r)
      energy = energy + p*inv5
      slope = slope + dp_dr*inv5 - 5.0_dp*p*inv7*r
      gq_a = 1.5_dp*b%q*inv5*rr
      gq_b = 1.5_dp*a%q*inv5*rr

      ! Dipole-quadrupole, odd in `r` and so antisymmetric between the points.
      p = 0.5_dp*(15.0_dp*r_da*r_qb_r &
                  - 3.0_dp*r2*(r_da*tr_b + 2.0_dp*dot_product(a%d, qb_r)) &
                  - 15.0_dp*r_db*r_qa_r &
                  + 3.0_dp*r2*(r_db*tr_a + 2.0_dp*dot_product(b%d, qa_r)))
      dp_dr = 7.5_dp*(r_qb_r*a%d + 2.0_dp*r_da*qb_r - r_qa_r*b%d - 2.0_dp*r_db*qa_r) &
              - 3.0_dp*r*(r_da*tr_b + 2.0_dp*dot_product(a%d, qb_r) &
                          - r_db*tr_a - 2.0_dp*dot_product(b%d, qa_r)) &
              - 1.5_dp*r2*(tr_b*a%d + 2.0_dp*matmul(b%quad, a%d) &
                           - tr_a*b%d - 2.0_dp*matmul(a%quad, b%d))
      energy = energy + p*inv7
      slope = slope + dp_dr*inv7 - 7.0_dp*p*inv9*r
      gd_a = gd_a + (7.5_dp*r_qb_r*r - 1.5_dp*r2*(tr_b*r + 2.0_dp*qb_r))*inv7
      gd_b = gd_b - (7.5_dp*r_qa_r*r - 1.5_dp*r2*(tr_a*r + 2.0_dp*qa_r))*inv7
      gq_b = gq_b + (7.5_dp*r_da*rr - 1.5_dp*r2*(outer(a%d, r) + outer(r, a%d)))*inv7
      gq_a = gq_a - (7.5_dp*r_db*rr - 1.5_dp*r2*(outer(b%d, r) + outer(r, b%d)))*inv7

      ! Quadrupole-quadrupole.
      mixed = r_qa_r*tr_b + tr_a*r_qb_r + 4.0_dp*dot_product(qa_r, qb_r)
      squares = tr_a*tr_b + 2.0_dp*sum(a%quad*b%quad)
      p = 0.25_dp*(105.0_dp*r_qa_r*r_qb_r - 15.0_dp*r2*mixed + 3.0_dp*r2*r2*squares)
      dp_dr = 52.5_dp*(r_qb_r*qa_r + r_qa_r*qb_r) - 7.5_dp*mixed*r &
              - 7.5_dp*r2*(tr_b*qa_r + tr_a*qb_r &
                           + 2.0_dp*(matmul(a%quad, qb_r) + matmul(b%quad, qa_r))) &
              + 3.0_dp*r2*squares*r
      energy = energy + p*inv9
      slope = slope + dp_dr*inv9 - 9.0_dp*p*inv9*inv2*r
      gq_a = gq_a + (26.25_dp*r_qb_r*rr &
                     - 3.75_dp*r2*(tr_b*rr + 2.0_dp*(outer(r, qb_r) + outer(qb_r, r))) &
                     + 1.5_dp*r2*r2*b%quad)*inv9
      gq_b = gq_b + (26.25_dp*r_qa_r*rr &
                     - 3.75_dp*r2*(tr_a*rr + 2.0_dp*(outer(r, qa_r) + outer(qa_r, r))) &
                     + 1.5_dp*r2*r2*a%quad)*inv9

      ! Charge-octupole.
      oa_rr = 0.0_dp
      ob_rr = 0.0_dp
      oa_tr = 0.0_dp
      ob_tr = 0.0_dp
      do k = 1, 3
         oa_rr = oa_rr + matmul(a%oct(:, :, k), r)*r(k)
         ob_rr = ob_rr + matmul(b%oct(:, :, k), r)*r(k)
         oa_tr = oa_tr + a%oct(:, k, k)
         ob_tr = ob_tr + b%oct(:, k, k)
      end do
      p = b%q*(2.5_dp*dot_product(oa_rr, r) - 1.5_dp*r2*dot_product(r, oa_tr)) &
          - a%q*(2.5_dp*dot_product(ob_rr, r) - 1.5_dp*r2*dot_product(r, ob_tr))
      dp_dr = b%q*(7.5_dp*oa_rr - 3.0_dp*dot_product(r, oa_tr)*r - 1.5_dp*r2*oa_tr) &
              - a%q*(7.5_dp*ob_rr - 3.0_dp*dot_product(r, ob_tr)*r - 1.5_dp*r2*ob_tr)
      energy = energy + p*inv7
      slope = slope + dp_dr*inv7 - 7.0_dp*p*inv9*r

      turn_a = cross_product(a%d, gd_a) + quadrupole_turn(a%quad, gq_a) &
               + b%q*inv7*cross_product(7.5_dp*oa_rr - 1.5_dp*r2*oa_tr, r)
      turn_b = cross_product(b%d, gd_b) + quadrupole_turn(b%quad, gq_b) &
               - a%q*inv7*cross_product(7.5_dp*ob_rr - 1.5_dp*r2*ob_tr, r)
   end subroutine pair_derivative

   pure function quadrupole_turn(quad, g) result(turn)
      !! `2 eps_cki (Q G)_ki`, the torque on `Q` where the energy is `Q : G`
      real(dp), intent(in) :: quad(3, 3), g(3, 3)   !! Both symmetric
      real(dp) :: turn(3)

      real(dp) :: qg(3, 3)

      qg = matmul(quad, g)
      turn = 2.0_dp*[qg(2, 3) - qg(3, 2), qg(3, 1) - qg(1, 3), qg(1, 2) - qg(2, 1)]
   end function quadrupole_turn

   pure function outer(x, y) result(xy)
      !! `x_i y_j`
      real(dp), intent(in) :: x(3), y(3)
      real(dp) :: xy(3, 3)

      xy = spread(x, 2, 3)*spread(y, 1, 3)
   end function outer

end module mqc_czt_efp_multipole_gradient
