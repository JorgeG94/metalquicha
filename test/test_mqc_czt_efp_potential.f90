!! The quadrupole polarizabilities a fragment potential carries
module test_mqc_czt_efp_potential
   !! MAKEFP solves the response about the centre of mass and moves each
   !! orbital's tensors to its centroid with formulas. Here the operators are
   !! taken about the centroid from the start, so there is nothing to move, and
   !! the two have to agree. One localized orbital's polarizabilities are not
   !! symmetric, which a sum rule over the orbitals cannot see.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use mqc_czt_efp_potential, only: efp_potential_t, make_efp_potential
   use mqc_czt_cphf, only: distributed_dynamic_cross
   use mqc_czt_multipole, only: multipole_matrices
   use mqc_czt_integrals, only: czt_molecule_t, build_czt_molecule
   use mqc_czt_rhf, only: rhf_result_t
   use mqc_physical_constants, only: ANGSTROM_TO_BOHR
   use mqc_error, only: error_t
   implicit none
   private

   public :: collect_mqc_czt_efp_potential_tests

   character(len=*), parameter :: BASIS = "6-31g"
   integer, parameter :: N_OCC = 5, N_CORE = 1
   integer, parameter :: AT_FREQUENCY = 8
      !! Any one will do; the shift is the same at all twelve.
   real(dp), parameter :: TOL = 1.0e-6_dp
      !! The response is solved to 1e-7 on both routes.

   type(efp_potential_t), save :: pot
   type(rhf_result_t), save :: scf
   type(czt_molecule_t), save :: mol
   logical, save :: ready = .false.

contains

   subroutine collect_mqc_czt_efp_potential_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("efp_potential_dipole_quadrupole_is_traceless", test_traceless), &
                  new_unittest("efp_potential_quadrupole_blocks_about_the_centroid", &
                               test_about_centroid) &
                  ]
   end subroutine collect_mqc_czt_efp_potential_tests

   subroutine water(err)
      !! A water turned out of every coordinate plane, built once
      type(error_t), intent(inout) :: err

      integer, parameter :: Z(3) = [8, 1, 1]
      character(len=2), parameter :: SYMBOLS(3) = ["O ", "H ", "H "]
      real(dp) :: coords(3, 3)

      if (ready) return
      coords = reshape([0.05_dp, -0.03_dp, 0.10_dp, &
                        0.33_dp, 0.72_dp, -0.42_dp, &
                        -0.52_dp, -0.60_dp, -0.43_dp], [3, 3])*ANGSTROM_TO_BOHR
      call make_efp_potential(Z, SYMBOLS, coords, BASIS, "WATER", pot, err, scf_out=scf)
      if (err%has_error()) return
      call build_czt_molecule(Z, SYMBOLS, coords, BASIS, mol, err, force_cartesian=.true.)
      if (err%has_error()) return
      ready = .true.
   end subroutine water

   subroutine test_traceless(error)
      !! A field induces a traceless symmetric quadrupole in every orbital
      type(error_type), allocatable, intent(out) :: error

      type(error_t) :: err
      real(dp) :: trace, skew
      integer :: a, k, f

      call water(err)
      call check(error,.not. err%has_error(), "building the potential failed: "// &
                 err%get_full_trace())
      if (allocated(error)) return

      trace = 0.0_dp
      skew = 0.0_dp
      do f = 1, size(pot%dipquad, 5)
         do k = 1, pot%n_lmo
            do a = 1, 3
               associate (q => pot%dipquad(a, :, :, k, f))
                  trace = max(trace, abs(q(1, 1) + q(2, 2) + q(3, 3)))
                  skew = max(skew, maxval(abs(q - transpose(q))))
               end associate
            end do
         end do
      end do
      call check(error, trace, 0.0_dp, thr=1.0e-10_dp, &
                 message="a dipole-quadrupole tensor has a trace")
      if (allocated(error)) return
      call check(error, skew, 0.0_dp, thr=1.0e-10_dp, &
                 message="a dipole-quadrupole tensor is not symmetric in its quadrupole")
   end subroutine test_traceless

   subroutine test_about_centroid(error)
      !! Both blocks against a response whose operators sit at the centroid
      type(error_type), allocatable, intent(out) :: error

      type(error_t) :: err
      real(dp), allocatable :: dip(:, :, :), second(:, :, :), operators(:, :, :)
      real(dp), allocatable :: tensors(:, :, :, :), centroids(:, :)
      real(dp) :: worst_dq, worst_qq
      integer :: k, a, b, c, d, e

      call water(err)
      call check(error,.not. err%has_error(), "building the potential failed: "// &
                 err%get_full_trace())
      if (allocated(error)) return

      allocate (operators(mol%nao, mol%nao, 12))
      worst_dq = 0.0_dp
      worst_qq = 0.0_dp
      do k = 1, pot%n_lmo
         call multipole_matrices(mol, pot%centroids(:, k), 1, dip, err)
         if (.not. err%has_error()) then
            call multipole_matrices(mol, pot%centroids(:, k), 2, second, err)
         end if
         if (.not. err%has_error()) then
            operators(:, :, 1:3) = dip
            operators(:, :, 4:12) = 1.5_dp*second
            do b = 1, 3
               ! Slots 1, 5 and 9 of the nine pairs are xx, yy and zz.
               operators(:, :, 4*b) = operators(:, :, 4*b) &
                                      - 0.5_dp*(second(:, :, 1) + second(:, :, 5) + second(:, :, 9))
            end do
            call distributed_dynamic_cross(mol, scf%orbitals, scf%orbital_energies, N_OCC, &
                                           pot%frequencies(AT_FREQUENCY:AT_FREQUENCY), &
                                           operators, operators, tensors, centroids, err, &
                                           n_core=N_CORE)
         end if
         call check(error,.not. err%has_error(), "the response about a centroid failed: "// &
                    err%get_full_trace())
         if (allocated(error)) return
         call check(error, maxval(abs(centroids - pot%centroids)), 0.0_dp, thr=TOL, &
                    message="the two routes localized differently")
         if (allocated(error)) return

         do b = 1, 3
            do c = 1, 3
               do a = 1, 3
                  worst_dq = max(worst_dq, abs(pot%dipquad(a, b, c, k, AT_FREQUENCY) &
                                               - tensors(3*b + c, a, k, 1)))
               end do
               do d = 1, 3
                  do e = 1, 3
                     worst_qq = max(worst_qq, abs(pot%quadquad(b, c, d, e, k, AT_FREQUENCY) &
                                                  - tensors(3*b + c, 3*d + e, k, 1)/3.0_dp))
                  end do
               end do
            end do
         end do
      end do
      call check(error, worst_dq, 0.0_dp, thr=TOL, &
                 message="the dipole-quadrupole block is not the one about the centroid")
      if (allocated(error)) return
      call check(error, worst_qq, 0.0_dp, thr=TOL, &
                 message="the quadrupole-quadrupole block is not the one about the centroid")
   end subroutine test_about_centroid

end module test_mqc_czt_efp_potential

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_czt_efp_potential, only: collect_mqc_czt_efp_potential_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_czt_efp_potential", collect_mqc_czt_efp_potential_tests)]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if
end program tester
