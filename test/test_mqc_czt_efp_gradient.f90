!! The gradient of the EFP2 interaction energy
module test_mqc_czt_efp_gradient
   !! The numerical gradient is a difference of energies pinned elsewhere, so what
   !! can be wrong is what surrounds it: which way a turn runs, which point it is taken
   !! about, which fragment and which term a number belongs to, and whether a
   !! displaced fragment is put back.
   !!
   !! Two routes that share none of that decide it. The two invariances of the
   !! energy tie the fragments to each other, and are not built into the
   !! differences. And a finite motion of one fragment along a general screw,
   !! made here with its own rotation about its own point, has to change every
   !! term by what the gradient says.
   !!
   !! The analytic terms are then held to those differences, on three fragments
   !! so that the induction is not a pair quantity.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use mqc_math_utils, only: cross_product
   use mqc_program_limits, only: N_EFP_TERMS, EFP_TERM_NAMES
   use mqc_czt_efp_potential, only: efp_potential_t, make_efp_potential, &
                                    write_efp_potential
   use mqc_czt_efp_read, only: efp_fragment_t, read_efp_potential
   use mqc_czt_efp_energy, only: efp_interaction_energy
   use mqc_czt_efp_gradient, only: efp_gradient, efp_numerical_gradient, efp_term_values
   use mqc_czt_efp_interaction, only: efp_system_t, build_efp_system, polarization_energy
   use mqc_czt_efp_multipole_gradient, only: polarization_gradient
   use mqc_czt_efp_rotate, only: rotate_fragment
   use mqc_czt_efp_pair, only: fragment_molecule
   use mqc_czt_integrals, only: czt_molecule_t
   use libcint_fortran, only: LIBCINT_NCTR_OF
   use mqc_rigid_gradient, only: shift_rotational_gradient
   use mqc_error, only: error_t
   implicit none
   private

   public :: collect_mqc_czt_efp_gradient_tests

   real(dp), parameter :: ANG = 1.0_dp/0.52917724924_dp
   real(dp), parameter :: INVARIANCE_TOL = 1.0e-10_dp
      !! Of numbers of order 1e-3 to 1e-1
   real(dp), parameter :: ANALYTIC_TOL = 1.0e-10_dp
      !! The differences themselves are good to a few 1e-12 here

contains

   subroutine collect_mqc_czt_efp_gradient_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("efp_gradient", test_gradient), &
                  new_unittest("efp_gradient_analytic", test_analytic), &
                  new_unittest("efp_gradient_general_contractions", test_general_contractions), &
                  new_unittest("efp_gradient_damped_induction", test_damped), &
                  new_unittest("efp_gradient_single_fragment", test_single), &
                  new_unittest("efp_gradient_bad_step", test_bad_step) &
                  ]
   end subroutine collect_mqc_czt_efp_gradient_tests

   pure function rodrigues(axis, angle) result(rot)
      !! The right-handed turn about a unit vector, column by column
      real(dp), intent(in) :: axis(3), angle
      real(dp) :: rot(3, 3)

      real(dp) :: e(3)
      integer :: k

      do k = 1, 3
         e = 0.0_dp
         e(k) = 1.0_dp
         rot(:, k) = e*cos(angle) + cross_product(axis, e)*sin(angle) &
                     + axis*axis(k)*(1.0_dp - cos(angle))
      end do
   end function rodrigues

   subroutine dimer(frags, shifts, err, basis)
      !! Two waters 4.5 Bohr apart, neither along an axis nor turned alike
      !!
      !! Close on purpose: charge transfer and the damping both vanish into the
      !! noise a couple of Bohr further out.
      type(efp_fragment_t), intent(out) :: frags(2)
      real(dp), intent(out) :: shifts(3, 2)
      type(error_t), intent(inout) :: err
      character(len=*), intent(in), optional :: basis   !! 6-31G* if absent

      character(len=:), allocatable :: basis_name
      type(efp_potential_t) :: pot
      real(dp) :: c(3, 3)
      integer :: z(3)
      character(len=2) :: symbols(3)
      character(len=*), parameter :: path = "test_efp_gradient.efp"
      integer :: unit, stat

      basis_name = "6-31g*"
      if (present(basis)) basis_name = basis
      z = [8, 1, 1]
      symbols = ["O ", "H ", "H "]
      c = reshape([0.00000000000000_dp, 0.00000000009155_dp, 0.10077199490609_dp, &
                   0.00000000000000_dp, 0.77250895271063_dp, -0.46780199741728_dp, &
                   0.00000000000000_dp, -0.77250895280218_dp, -0.46780199748881_dp], &
                  [3, 3])*ANG
      call make_efp_potential(z, symbols, c, basis_name, "WATER", pot, err)
      if (err%has_error()) return
      call write_efp_potential(pot, path, err)
      if (err%has_error()) return
      call read_efp_potential(path, frags(1), err)
      if (err%has_error()) return
      call pot%destroy()
      open (newunit=unit, file=path, status="old", action="read", iostat=stat)
      if (stat == 0) close (unit, status="delete")

      frags(2) = frags(1)
      call rotate_fragment(frags(1), rodrigues([0.6_dp, 0.0_dp, 0.8_dp], 0.7_dp), err)
      if (err%has_error()) return
      call rotate_fragment(frags(2), rodrigues([0.0_dp, -0.8_dp, 0.6_dp], 1.9_dp), err)
      shifts(:, 1) = [0.3_dp, -0.2_dp, 0.5_dp]
      shifts(:, 2) = shifts(:, 1) + 4.5_dp*[2.0_dp, 1.0_dp, -2.0_dp]/3.0_dp
   end subroutine dimer

   subroutine test_gradient(error)
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: H = 2.0e-3_dp
      real(dp), parameter :: AXIS(3) = [2.0_dp, -3.0_dp, 6.0_dp]/7.0_dp
      real(dp), parameter :: SLIDE(3) = [0.4_dp, 0.9_dp, -0.5_dp]   !! Bohr per radian
      real(dp), parameter :: POINT(3) = [1.1_dp, 0.7_dp, -0.4_dp]   !! The screw's own centre
      real(dp), parameter :: WEIGHT(-2:2) = [1.0_dp, -8.0_dp, 0.0_dp, 8.0_dp, -1.0_dp]/12.0_dp
      type(efp_fragment_t) :: frags(2), moved(2)
      type(error_t) :: err
      real(dp), allocatable :: g(:, :, :), t(:, :, :)
      real(dp) :: shifts(3, 2), at(3, 2), rot(3, 3), slope(N_EFP_TERMS), wanted
      real(dp) :: residual(3)
      integer :: f, k, p

      call dimer(frags, shifts, err)
      call check(error,.not. err%has_error(), "building the dimer failed: "//err%get_full_trace())
      if (allocated(error)) return
      call efp_numerical_gradient(frags, shifts, g, t, err)
      call check(error,.not. err%has_error(), "the gradient failed: "//err%get_full_trace())
      if (allocated(error)) return

      do k = 1, N_EFP_TERMS
         call check(error, maxval(abs(g(:, k, :))) > 1.0e-5_dp .and. &
                    maxval(abs(t(:, k, :))) > 1.0e-5_dp, &
                    "this geometry says nothing about "//trim(EFP_TERM_NAMES(k)))
         if (allocated(error)) return

         ! Shifting both fragments, and turning both about the origin.
         residual = g(:, k, 1) + g(:, k, 2)
         call check(error, maxval(abs(residual)), 0.0_dp, thr=INVARIANCE_TOL, &
                    message="translational invariance: "//trim(EFP_TERM_NAMES(k)))
         if (allocated(error)) return
         residual = t(:, k, 1) + cross_product(shifts(:, 1), g(:, k, 1)) &
                    + t(:, k, 2) + cross_product(shifts(:, 2), g(:, k, 2))
         call check(error, maxval(abs(residual)), 0.0_dp, thr=INVARIANCE_TOL, &
                    message="rotational invariance: "//trim(EFP_TERM_NAMES(k)))
         if (allocated(error)) return
      end do
      call check(error, maxval(abs(g(:, N_EFP_TERMS, :) - sum(g(:, 1:N_EFP_TERMS - 1, :), dim=2))), &
                 0.0_dp, thr=INVARIANCE_TOL, message="the total is not the sum of the terms")
      if (allocated(error)) return

      ! One fragment at a time along a screw: turned by `p H` about AXIS through
      ! POINT while sliding by `p H SLIDE`.
      do f = 1, 2
         slope = 0.0_dp
         do p = -2, 2
            if (p == 0) cycle
            moved = frags
            at = shifts
            rot = rodrigues(AXIS, p*H)
            call rotate_fragment(moved(f), rot, err)
            at(:, f) = POINT + matmul(rot, shifts(:, f) - POINT) + p*H*SLIDE
            slope = slope + WEIGHT(p)/H*efp_term_values(efp_interaction_energy(moved, at, err))
         end do
         call check(error,.not. err%has_error(), "a displaced energy failed: "//err%get_full_trace())
         if (allocated(error)) return
         do k = 1, N_EFP_TERMS
            wanted = dot_product(g(:, k, f), SLIDE) &
                     + dot_product(AXIS, shift_rotational_gradient(t(:, k, f), g(:, k, f), &
                                                                   shifts(:, f), POINT))
            call check(error, slope(k), wanted, thr=INVARIANCE_TOL, &
                       message="a finite motion disagrees with the gradient: "// &
                       trim(EFP_TERM_NAMES(k)))
            if (allocated(error)) return
         end do
      end do
   end subroutine test_gradient

   subroutine trimer(frags, shifts, err)
      !! The dimer and a third water as close, off the line of the other two
      type(efp_fragment_t), intent(out) :: frags(3)
      real(dp), intent(out) :: shifts(3, 3)
      type(error_t), intent(inout) :: err

      call dimer(frags(1:2), shifts(:, 1:2), err)
      if (err%has_error()) return
      frags(3) = frags(1)
      call rotate_fragment(frags(3), rodrigues([0.0_dp, 0.6_dp, 0.8_dp], 2.4_dp), err)
      shifts(:, 3) = shifts(:, 1) + 4.7_dp*[-1.0_dp, 2.0_dp, -2.0_dp]/3.0_dp
   end subroutine trimer

   subroutine test_analytic(error)
      !! Every term of `efp_gradient` against differences of the whole energy
      type(error_type), allocatable, intent(out) :: error

      type(efp_fragment_t) :: frags(3)
      type(error_t) :: err
      real(dp) :: shifts(3, 3)

      call trimer(frags, shifts, err)
      call check(error,.not. err%has_error(), "building the trimer failed: "//err%get_full_trace())
      if (allocated(error)) return
      call check_terms(frags, shifts, error)
   end subroutine test_analytic

   subroutine test_general_contractions(error)
      !! The same where shells over the same exponents share one libcint shell
      type(error_type), allocatable, intent(out) :: error

      type(efp_fragment_t) :: frags(2)
      type(czt_molecule_t) :: mol
      type(error_t) :: err
      real(dp) :: shifts(3, 2)

      call dimer(frags, shifts, err, basis="cc-pvdz")
      call check(error,.not. err%has_error(), "building the dimer failed: "//err%get_full_trace())
      if (allocated(error)) return
      call fragment_molecule(frags(1), shifts(:, 1), mol, err)
      call check(error, any(mol%bas(LIBCINT_NCTR_OF, :) > 1), &
                 "no shell holds two contractions, so this tests nothing")
      if (allocated(error)) return
      call check_terms(frags, shifts, error)
   end subroutine test_general_contractions

   subroutine check_terms(frags, shifts, error)
      !! Hold each analytic term to `ANALYTIC_TOL` of the differences
      type(efp_fragment_t), intent(in) :: frags(:)
      real(dp), intent(in) :: shifts(:, :)
      type(error_type), allocatable, intent(out) :: error

      type(error_t) :: err
      real(dp), allocatable :: g(:, :, :), t(:, :, :), g_ref(:, :, :), t_ref(:, :, :)
      integer :: k

      call efp_gradient(frags, shifts, g, t, err)
      call check(error,.not. err%has_error(), "the gradient failed: "//err%get_full_trace())
      if (allocated(error)) return
      call efp_numerical_gradient(frags, shifts, g_ref, t_ref, err)
      call check(error,.not. err%has_error(), "the differences failed: "//err%get_full_trace())
      if (allocated(error)) return

      do k = 1, N_EFP_TERMS
         call check(error, maxval(abs(g(:, k, :) - g_ref(:, k, :))), 0.0_dp, thr=ANALYTIC_TOL, &
                    message="dE/dX is wrong: "//trim(EFP_TERM_NAMES(k)))
         if (allocated(error)) return
         call check(error, maxval(abs(t(:, k, :) - t_ref(:, k, :))), 0.0_dp, thr=ANALYTIC_TOL, &
                    message="dE/dw is wrong: "//trim(EFP_TERM_NAMES(k)))
         if (allocated(error)) return
      end do
   end subroutine check_terms

   subroutine test_damped(error)
      !! The induction gradient with its damping on, which only EFMO asks for
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: H = 1.0e-3_dp
      real(dp), parameter :: DAMPING = 0.1_dp
         !! Leaves the factor near 0.6 at these distances, so its slope counts
      real(dp), parameter :: WEIGHT(-2:2) = [1.0_dp, -8.0_dp, 0.0_dp, 8.0_dp, -1.0_dp]/12.0_dp
      type(efp_fragment_t) :: frags(3), moved(3)
      type(efp_system_t) :: system
      type(error_t) :: err
      real(dp) :: shifts(3, 3), at(3, 3), g(3, 3), t(3, 3), g_ref(3, 3), t_ref(3, 3), unit(3)
      integer :: f, axis, p

      call trimer(frags, shifts, err)
      call check(error,.not. err%has_error(), "building the trimer failed: "//err%get_full_trace())
      if (allocated(error)) return
      call build_efp_system(frags, shifts, system, err)
      call polarization_gradient(system, frags, g, t, err, damping=DAMPING)
      call check(error,.not. err%has_error(), "the gradient failed: "//err%get_full_trace())
      if (allocated(error)) return

      g_ref = 0.0_dp
      t_ref = 0.0_dp
      do f = 1, 3
         do axis = 1, 3
            unit = 0.0_dp
            unit(axis) = 1.0_dp
            do p = -2, 2
               if (p == 0) cycle
               at = shifts
               at(axis, f) = at(axis, f) + p*H
               call build_efp_system(frags, at, system, err)
               g_ref(axis, f) = g_ref(axis, f) &
                                + WEIGHT(p)/H*polarization_energy(system, frags, err, damping=DAMPING)
               moved = frags
               call rotate_fragment(moved(f), rodrigues(unit, p*H), err)
               call build_efp_system(moved, shifts, system, err)
               t_ref(axis, f) = t_ref(axis, f) &
                                + WEIGHT(p)/H*polarization_energy(system, moved, err, damping=DAMPING)
            end do
         end do
      end do
      call check(error,.not. err%has_error(), "a displaced energy failed: "//err%get_full_trace())
      if (allocated(error)) return
      call check(error, maxval(abs(g - g_ref)), 0.0_dp, thr=ANALYTIC_TOL, &
                 message="dE/dX of the damped induction is wrong")
      if (allocated(error)) return
      call check(error, maxval(abs(t - t_ref)), 0.0_dp, thr=ANALYTIC_TOL, &
                 message="dE/dw of the damped induction is wrong")
   end subroutine test_damped

   subroutine test_single(error)
      !! A lone fragment feels nothing, and the arrays still have their shape
      type(error_type), allocatable, intent(out) :: error

      type(efp_fragment_t) :: frags(1)
      type(error_t) :: err
      real(dp), allocatable :: g(:, :, :), t(:, :, :)
      real(dp) :: shifts(3, 1)

      shifts = 0.0_dp
      call efp_gradient(frags, shifts, g, t, err)
      call check(error,.not. err%has_error(), "a single fragment was refused")
      if (allocated(error)) return
      call check(error, all(shape(g) == [3, N_EFP_TERMS, 1]) .and. all(g == 0.0_dp) &
                 .and. all(t == 0.0_dp), "a single fragment should have a zero gradient")
   end subroutine test_single

   subroutine test_bad_step(error)
      type(error_type), allocatable, intent(out) :: error

      type(efp_fragment_t) :: frags(2)
      type(error_t) :: err
      real(dp), allocatable :: g(:, :, :), t(:, :, :)
      real(dp) :: shifts(3, 2)

      shifts = 0.0_dp
      call efp_numerical_gradient(frags, shifts, g, t, err, step=0.0_dp)
      call check(error, err%has_error(), "a zero step was accepted")
   end subroutine test_bad_step

end module test_mqc_czt_efp_gradient

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_czt_efp_gradient, only: collect_mqc_czt_efp_gradient_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_czt_efp_gradient", collect_mqc_czt_efp_gradient_tests)]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if
end program tester
