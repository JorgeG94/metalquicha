!! What a caller of an EFP2 run gets back, rather than what the backend computes
module test_mqc_czt_efp_run
   !! `test_mqc_czt_efp_gradient` holds the derivative itself, about each
   !! potential's own origin. Between that and a caller stand the placing of the
   !! potentials on a deck's atoms, the move to the centre of mass, and the C
   !! session, and none of them shows in a per-atom gradient: a wrong reference
   !! point cancels out of it.
   !!
   !! The atoms of the two fragments alternate, so an index taken in fragment
   !! order where it should be the deck's shows as well.
   use, intrinsic :: iso_c_binding, only: c_ptr, c_null_ptr, c_int, c_double, c_char, &
                                                                             c_null_char
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use mqc_error, only: error_t
   use mqc_math_utils, only: cross_product
   use mqc_physical_fragment, only: to_bohr
   use mqc_program_limits, only: N_EFP_TERMS
   use mqc_rigid_gradient, only: rigid_gradient_t
   use mqc_czt_bridge, only: run_czt_efp
   use mqc_capi_session, only: mqc_session_begin, mqc_session_end
   use mqc_capi_run, only: mqc_run, mqc_run_fragment_gradient, mqc_run_last_error
   use mqc_capi_system, only: mqc_system_new, mqc_system_free, mqc_system_set_geometry, &
                              mqc_system_set_monomers, mqc_system_set_bonds, &
                              mqc_system_set_fragment_potentials
   implicit none
   private

   public :: collect_mqc_czt_efp_run_tests

   integer, parameter :: PATH_LEN = 64
   character(len=PATH_LEN), parameter :: POTENTIALS(2) = [character(len=PATH_LEN) :: &
                                                          "../validation/inputs/cpu/mqc/makefp/water_makefp.efp", &
                                                          "../validation/inputs/cpu/mqc/makefp/water_f_makefp.efp"]
   integer, parameter :: SIZES(2) = [3, 3]
   integer, parameter :: ATOMS(3, 2) = reshape([0, 2, 4, 1, 3, 5], [3, 2])   !! 0-based
   real(dp), parameter :: MASS(3) = [15.999_dp, 1.008_dp, 1.008_dp]   !! O, H, H, in amu
   real(dp), parameter :: DECK(3, 6) = reshape([ &
                                               0.05393013986284_dp, -0.03969984895709_dp, 0.07530243664060_dp, &
                                               1.34460598847549_dp, 1.60700651525681_dp, -1.67224408531653_dp, &
                                               0.05398187950024_dp, 0.87870397219216_dp, -0.20143007886896_dp, &
                                               0.74213082609538_dp, 1.25332647398413_dp, -2.32949637616792_dp, &
                                               -0.55468898877937_dp, -0.51011607835589_dp, -0.49770523739064_dp, &
                                               1.66941819212935_dp, 2.44584073574875_dp, -2.00526157739078_dp], [3, 6])
      !! `w2_efp_mixed.xyz`, Angstrom, the two waters' atoms in turn

contains

   subroutine collect_mqc_czt_efp_run_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("efp_run_gradient_about_the_centre_of_mass", test_reported), &
                  new_unittest("efp_run_gradient_over_the_c_api", test_c_api) &
                  ]
   end subroutine collect_mqc_czt_efp_run_tests

   function centre_of(coordinates, fragment) result(centre)
      !! The centre of mass of one of the two waters
      real(dp), intent(in) :: coordinates(3, 6)
      integer, intent(in) :: fragment
      real(dp) :: centre(3)

      integer :: i

      centre = 0.0_dp
      do i = 1, 3
         centre = centre + MASS(i)*coordinates(:, ATOMS(i, fragment) + 1)
      end do
      centre = centre/sum(MASS)
   end function centre_of

   subroutine test_reported(error)
      !! Each vector against the energy of a deck whose atoms were moved
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: H = 5.0e-4_dp
      real(dp), parameter :: WEIGHT(-2:2) = [1.0_dp, -8.0_dp, 0.0_dp, 8.0_dp, -1.0_dp]/12.0_dp
      type(rigid_gradient_t) :: gradient
      type(error_t) :: err
      real(dp), allocatable :: atom_gradient(:, :)
      real(dp) :: coordinates(3, 6), moved(3, 6), centre(3), axis(3), arm(3)
      real(dp) :: terms(N_EFP_TERMS), shift(3), turn(3), force(3), moment(3)
      integer :: k, x, p, i, at

      coordinates = to_bohr(DECK)
      call run_czt_efp(POTENTIALS, SIZES, ATOMS, coordinates, terms, err, gradient, atom_gradient)
      call check(error,.not. err%has_error(), "the gradient failed: "//err%get_full_trace())
      if (allocated(error)) return

      do k = 1, 2
         centre = centre_of(coordinates, k)
         call check(error, maxval(abs(gradient%reference(:, k) - centre)), 0.0_dp, thr=1.0e-6_dp, &
                    message="the reference point is not the centre of mass")
         if (allocated(error)) return

         shift = 0.0_dp
         turn = 0.0_dp
         do x = 1, 3
            axis = 0.0_dp
            axis(x) = 1.0_dp
            do p = -2, 2
               if (p == 0) cycle
               moved = coordinates
               do i = 1, 3
                  at = ATOMS(i, k) + 1
                  moved(:, at) = coordinates(:, at) + p*H*axis
               end do
               call run_czt_efp(POTENTIALS, SIZES, ATOMS, moved, terms, err)
               shift(x) = shift(x) + WEIGHT(p)/H*terms(N_EFP_TERMS)

               do i = 1, 3
                  at = ATOMS(i, k) + 1
                  arm = coordinates(:, at) - centre
                  moved(:, at) = centre + arm*cos(p*H) + cross_product(axis, arm)*sin(p*H) &
                                 + axis*arm(x)*(1.0_dp - cos(p*H))
               end do
               call run_czt_efp(POTENTIALS, SIZES, ATOMS, moved, terms, err)
               turn(x) = turn(x) + WEIGHT(p)/H*terms(N_EFP_TERMS)
            end do
         end do
         call check(error,.not. err%has_error(), "a moved deck failed: "//err%get_full_trace())
         if (allocated(error)) return
         call check(error, norm2(shift) > 1.0e-3_dp .and. norm2(turn) > 1.0e-3_dp, &
                    "these waters barely interact, so this tests nothing")
         if (allocated(error)) return
         call check(error, maxval(abs(gradient%translational(:, k) - shift)), 0.0_dp, &
                    thr=1.0e-10_dp, message="dE/dX is not what moving the atoms costs")
         if (allocated(error)) return
         call check(error, maxval(abs(gradient%rotational(:, k) - turn)), 0.0_dp, &
                    thr=1.0e-10_dp, message="dE/dw is not what turning the atoms costs")
         if (allocated(error)) return

         force = 0.0_dp
         moment = 0.0_dp
         do i = 1, 3
            at = ATOMS(i, k) + 1
            force = force + atom_gradient(:, at)
            moment = moment + cross_product(coordinates(:, at) - centre, atom_gradient(:, at))
         end do
         call check(error, maxval(abs(force - gradient%translational(:, k))), 0.0_dp, &
                    thr=1.0e-12_dp, message="the atoms' rows do not add up to dE/dX")
         if (allocated(error)) return
         call check(error, maxval(abs(moment - gradient%rotational(:, k))), 0.0_dp, &
                    thr=1.0e-8_dp, message="the atoms' rows do not carry dE/dw")
         if (allocated(error)) return
      end do
   end subroutine test_reported

   subroutine test_c_api(error)
      !! The same numbers through a live session, and none of them kept after a
      !! run that has no gradient
      type(error_type), allocatable, intent(out) :: error

      real(c_double), parameter :: UNTOUCHED = 7.0_c_double
      type(rigid_gradient_t) :: gradient
      type(error_t) :: err
      type(c_ptr) :: handle
      real(dp), allocatable :: atom_gradient(:, :)
      real(dp) :: terms(N_EFP_TERMS)
      real(c_double) :: shift(3, 2), turn(3, 2), about(3, 2), energy
      integer(c_int) :: status, n, flat(6), bond(1)

      call run_czt_efp(POTENTIALS, SIZES, ATOMS, to_bohr(DECK), terms, err, gradient, atom_gradient)
      call check(error,.not. err%has_error(), "the gradient failed: "//err%get_full_trace())
      if (allocated(error)) return

      status = mqc_session_begin()
      call check(error, int(status), 0, "the session did not start")
      if (allocated(error)) return

      handle = mqc_system_new()
      flat = int(reshape(ATOMS, [6]), c_int)
      bond = 0_c_int
      status = mqc_system_set_geometry(handle, 6_c_int, [8_c_int, 8_c_int, 1_c_int, 1_c_int, &
                                                         1_c_int, 1_c_int], &
                                       reshape(real(DECK, c_double), [18]), 0_c_int, 1_c_int)
      status = status + mqc_system_set_monomers(handle, 2_c_int, 3_c_int, int(SIZES, c_int), &
                                                flat, [0_c_int, 0_c_int], [1_c_int, 1_c_int])
      status = status + mqc_system_set_bonds(handle, 0_c_int, bond, bond, bond, bond)
      status = status + mqc_system_set_fragment_potentials(handle, 2_c_int, int(PATH_LEN, c_int), &
                                                           to_cchars(POTENTIALS(1)//POTENTIALS(2)))
      call check(error, int(status), 0, "the system was not accepted")

      if (.not. allocated(error)) then
         call run_with("Gradient", status, energy)
         call check(error, int(status), 0, "the gradient run failed: "//last_run_error())
      end if
      if (.not. allocated(error)) then
         call check(error, abs(energy - terms(N_EFP_TERMS)) < 1.0e-12_dp, &
                    "the session's energy is not the backend's")
      end if
      if (.not. allocated(error)) then
         shift = UNTOUCHED
         turn = UNTOUCHED
         about = UNTOUCHED
         n = mqc_run_fragment_gradient(1_c_int, shift, turn, about)
         call check(error, n == 2 .and. all(shift == UNTOUCHED) .and. all(turn == UNTOUCHED) &
                    .and. all(about == UNTOUCHED), &
                    "with room for one of two, it did not report two and write nothing")
      end if
      if (.not. allocated(error)) then
         n = mqc_run_fragment_gradient(2_c_int, shift, turn, about)
         call check(error, n == 2 .and. maxval(abs(shift - gradient%translational)) < 1.0e-12_dp &
                    .and. maxval(abs(turn - gradient%rotational)) < 1.0e-12_dp &
                    .and. maxval(abs(about - gradient%reference)) < 1.0e-12_dp, &
                    "the C API did not hand back the backend's gradient")
      end if
      if (.not. allocated(error)) then
         call run_with("Energy", status, energy)
         call check(error, int(status), 0, "the energy run failed: "//last_run_error())
      end if
      if (.not. allocated(error)) then
         call check(error, int(mqc_run_fragment_gradient(2_c_int, shift, turn, about)), 0, &
                    "an energy run left the last gradient behind")
      end if

      call mqc_system_free(handle)
      status = mqc_session_end()
      if (.not. allocated(error)) call check(error, int(status), 0, "the session did not end")

   contains

      subroutine run_with(driver, status, energy)
         !! One run of `handle` that writes no files
         character(len=*), intent(in) :: driver
         integer(c_int), intent(out) :: status
         real(c_double), intent(out) :: energy

         character(kind=c_char), allocatable :: settings(:), label(:)

         settings = to_cchars('{"schema": {"name": "efp_run", "version": "1.0"}, '// &
                              '"model": {"method": "efp2"}, "driver": "'//driver//'"}')
         label = to_cchars("efp_run")
         status = mqc_run(handle, c_null_ptr, size(settings, kind=c_int), settings, &
                          size(label, kind=c_int), label, 0_c_int, energy)
      end subroutine run_with

   end subroutine test_c_api

   function last_run_error() result(message)
      !! What the C API says went wrong, trimmed
      character(len=:), allocatable :: message

      integer, parameter :: LENGTH = 512
      character(kind=c_char) :: buffer(LENGTH)
      integer :: i

      call mqc_run_last_error(int(LENGTH, c_int), buffer)
      message = ""
      do i = 1, LENGTH
         if (buffer(i) == c_null_char) exit
         message = message//buffer(i)
      end do
   end function last_run_error

   pure function to_cchars(text) result(chars)
      !! A Fortran string as the character array the entry points take
      character(len=*), intent(in) :: text
      character(kind=c_char) :: chars(len(text))

      integer :: i

      do i = 1, len(text)
         chars(i) = text(i:i)
      end do
   end function to_cchars

end module test_mqc_czt_efp_run

program tester
   !! Runs the suite and reports its result as the exit code
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_czt_efp_run, only: collect_mqc_czt_efp_run_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_czt_efp_run", collect_mqc_czt_efp_run_tests)]
   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do
   if (stat > 0) then
      write (error_unit, '(i0, 1x, a)') stat, "test(s) failed!"
      error stop
   end if
end program tester
