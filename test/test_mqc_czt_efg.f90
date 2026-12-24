!! Electric field gradients at the nuclei, against PySCF
module test_mqc_czt_efg
   !! The field gradient tensors of water in 6-31G against `pyscf.prop.efg`
   !! fed this repository's basis set, at Hartree-Fock and at B3LYP:
   !! `tools/cpu_validation/efg_reference.py` prints the table held here.
   !! The property is an expectation value, so the two methods differ only
   !! in the density, and the second shows that a Kohn-Sham density goes
   !! through unchanged.
   !!
   !! Beside them, what needs no other program: each tensor is symmetric
   !! and traceless and moves with the molecule, the summary orders a known
   !! tensor's principal values, and the conversion to a coupling constant
   !! reproduces the factor every table of them is built on.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use mqc_error, only: error_t
   use mqc_czt_integrals, only: czt_molecule_t, build_czt_molecule
   use mqc_czt_rhf, only: rhf_result_t, run_czt_rhf
   use mqc_czt_xc, only: xc_context_t, xc_context_create, xc_available
   use mqc_czt_efg, only: czt_field_gradient
   use mqc_nmr_summary, only: field_gradient_summary
   use mqc_nmr_isotopes, only: quadrupolar_isotope, quadrupole_coupling_mhz
   implicit none
   private

   public :: collect_mqc_czt_efg_tests

   real(dp), parameter :: ANG = 1.8897261254578281_dp
   ! PySCF, water/6-31G, atomic units: oxygen, then the two hydrogens. The
   ! tensors are symmetric, so the order of the two indices does not matter.
   real(dp), parameter :: HF_REF(3, 3, 3) = reshape( &
                          [0.807841123262_dp, 0.0_dp, -0.728973863139_dp, &
                           0.0_dp, -1.997022943782_dp, 0.0_dp, &
                           -0.728973863139_dp, 0.0_dp, 1.189181820520_dp, &
                           -0.234991828453_dp, 0.0_dp, -0.036229017219_dp, &
                           0.0_dp, -0.302436168174_dp, 0.0_dp, &
                           -0.036229017219_dp, 0.0_dp, 0.537427996628_dp, &
                           0.474468737958_dp, 0.0_dp, -0.220402410404_dp, &
                           0.0_dp, -0.304290130825_dp, 0.0_dp, &
                           -0.220402410404_dp, 0.0_dp, -0.170178607134_dp], [3, 3, 3])
   real(dp), parameter :: B3LYP_REF(3, 3, 3) = reshape( &
                          [0.814543619832_dp, 0.0_dp, -0.673692573213_dp, &
                           0.0_dp, -1.981439395406_dp, 0.0_dp, &
                           -0.673692573213_dp, 0.0_dp, 1.166895775574_dp, &
                           -0.224775579843_dp, 0.0_dp, -0.035560881808_dp, &
                           0.0_dp, -0.294720914251_dp, 0.0_dp, &
                           -0.035560881808_dp, 0.0_dp, 0.519496494094_dp, &
                           0.458594144628_dp, 0.0_dp, -0.212958692184_dp, &
                           0.0_dp, -0.296560804929_dp, 0.0_dp, &
                           -0.212958692184_dp, 0.0_dp, -0.162033339698_dp], [3, 3, 3])
   ! Oxygen's principal values and asymmetry at Hartree-Fock, from the same run.
   real(dp), parameter :: O_PRINCIPAL(3) = [0.245014242310_dp, 1.752008701471_dp, &
                                            -1.997022943782_dp]
   real(dp), parameter :: O_ASYMMETRY = 0.754620503412_dp
   real(dp), parameter :: HF_TOL = 1.0e-7_dp
      !! Atomic units. Measured: 6e-9.
   real(dp), parameter :: B3LYP_TOL = 1.0e-5_dp
      !! Atomic units. Measured: 4e-6, the two programs' quadratures for the
      !! functional, which the weight of 1/r^3 near the nucleus magnifies.

contains

   subroutine collect_mqc_czt_efg_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("water_hartree_fock_matches_pyscf", test_hartree_fock), &
                  new_unittest("water_b3lyp_matches_pyscf", test_b3lyp), &
                  new_unittest("translation_leaves_the_tensors_unchanged", test_translation), &
                  new_unittest("summary_of_a_known_tensor", test_summary), &
                  new_unittest("isotopes_and_coupling_constants", test_isotopes) &
                  ]
   end subroutine collect_mqc_czt_efg_tests

   subroutine water_gradient(shift, gradient, err, functional)
      !! Water in 6-31G, moved by `shift`, and its field gradients
      real(dp), intent(in) :: shift(3)
      real(dp), allocatable, intent(out) :: gradient(:, :, :)
      type(error_t), intent(inout) :: err
      character(len=*), intent(in), optional :: functional
         !! Kohn-Sham with this functional; absent is Hartree-Fock

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(xc_context_t) :: xc
      real(dp) :: c(3, 3)
      integer :: i

      c = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                   0.0_dp, 0.0_dp, 0.9584_dp*ANG, &
                   0.9268_dp*ANG, 0.0_dp, -0.2400_dp*ANG], [3, 3])
      do i = 1, 3
         c(:, i) = c(:, i) + shift
      end do
      call build_czt_molecule([8, 1, 1], ["O ", "H ", "H "], c, "6-31g", mol, err)
      if (err%has_error()) return
      if (present(functional)) then
         call xc_context_create(mol, functional, xc, err)
         if (err%has_error()) return
         call run_czt_rhf(mol, 10, 200, 1.0e-13_dp, 1.0e-11_dp, .false., scf, err, &
                          grad_tol=1.0e-10_dp, xc=xc)
      else
         call run_czt_rhf(mol, 10, 200, 1.0e-13_dp, 1.0e-11_dp, .false., scf, err, &
                          grad_tol=1.0e-10_dp)
      end if
      if (err%has_error()) return
      call czt_field_gradient(mol, scf%density, gradient, err)
      call mol%destroy()
   end subroutine water_gradient

   subroutine compare(error, gradient, reference, tolerance, label)
      !! Every element of every tensor against the table, and the tensor's shape
      type(error_type), allocatable, intent(out) :: error
      real(dp), intent(in) :: gradient(:, :, :), reference(3, 3, 3), tolerance
      character(len=*), intent(in) :: label

      integer :: ia, x

      do ia = 1, 3
         write (*, "(4x,a,i0)") label//", atom ", ia
         do x = 1, 3
            write (*, "(6x,3f18.12)") gradient(x, :, ia)
         end do
      end do
      write (*, "(4x,a,es10.2)") label//", worst element against PySCF ", &
         maxval(abs(gradient - reference))
      call check(error, maxval(abs(gradient - reference)) < tolerance, &
                 label//": the field gradients do not match PySCF's")
      if (allocated(error)) return
      do ia = 1, 3
         call check(error, maxval(abs(gradient(:, :, ia) - transpose(gradient(:, :, ia)))) &
                    < 1.0e-12_dp, label//": a field gradient is not symmetric")
         if (allocated(error)) return
         call check(error, abs(gradient(1, 1, ia) + gradient(2, 2, ia) + gradient(3, 3, ia)) &
                    < 1.0e-10_dp, label//": a field gradient is not traceless")
         if (allocated(error)) return
      end do
   end subroutine compare

   subroutine test_hartree_fock(error)
      type(error_type), allocatable, intent(out) :: error

      type(error_t) :: err
      real(dp), allocatable :: gradient(:, :, :)
      real(dp) :: principal(3), asymmetry

      call water_gradient([0.0_dp, 0.0_dp, 0.0_dp], gradient, err)
      call check(error,.not. err%has_error(), "field gradient: "//err%get_full_trace())
      if (allocated(error)) return
      call compare(error, gradient, HF_REF, HF_TOL, "Hartree-Fock")
      if (allocated(error)) return

      ! The numbers a spectrum is read from, on the least symmetric tensor.
      call field_gradient_summary(gradient(:, :, 1), principal, asymmetry)
      call check(error, maxval(abs(principal - O_PRINCIPAL)) < HF_TOL, &
                 "oxygen's principal values do not match PySCF's")
      if (allocated(error)) return
      call check(error, abs(asymmetry - O_ASYMMETRY) < 10.0_dp*HF_TOL, &
                 "oxygen's asymmetry does not match PySCF's")
   end subroutine test_hartree_fock

   subroutine test_b3lyp(error)
      type(error_type), allocatable, intent(out) :: error

      type(error_t) :: err
      real(dp), allocatable :: gradient(:, :, :)

      if (.not. xc_available()) return
      call water_gradient([0.0_dp, 0.0_dp, 0.0_dp], gradient, err, functional="b3lyp")
      call check(error,.not. err%has_error(), "field gradient: "//err%get_full_trace())
      if (allocated(error)) return
      call compare(error, gradient, B3LYP_REF, B3LYP_TOL, "B3LYP")
   end subroutine test_b3lyp

   subroutine test_translation(error)
      !! The gradient is of the molecule's own field, so it moves with it.
      type(error_type), allocatable, intent(out) :: error

      type(error_t) :: err
      real(dp), allocatable :: here(:, :, :), there(:, :, :)

      call water_gradient([0.0_dp, 0.0_dp, 0.0_dp], here, err)
      call water_gradient([3.0_dp, -5.0_dp, 7.0_dp], there, err)
      call check(error,.not. err%has_error(), "field gradient: "//err%get_full_trace())
      if (allocated(error)) return
      write (*, "(4x,a,es10.2)") "largest change on moving the molecule ", &
         maxval(abs(there - here))
      call check(error, maxval(abs(there - here)) < 1.0e-8_dp, &
                 "the field gradient changed when the molecule was moved")
   end subroutine test_translation

   subroutine test_summary(error)
      !! Principal values by magnitude and the asymmetry, on tensors worked by hand
      !!
      !! A diagonal tensor in the wrong order has to come back ordered, with
      !! the largest in magnitude last whatever its sign. An axial one has no
      !! asymmetry, and one with a zero principal value has all of it. A
      !! rotated tensor has the principal values of the one it was rotated
      !! from, which is what the closed form is for.
      type(error_type), allocatable, intent(out) :: error

      real(dp) :: tensor(3, 3), principal(3), asymmetry

      tensor = 0.0_dp
      tensor(1, 1) = -3.0_dp
      tensor(2, 2) = 1.0_dp
      tensor(3, 3) = 2.0_dp
      call field_gradient_summary(tensor, principal, asymmetry)
      call check(error, maxval(abs(principal - [1.0_dp, 2.0_dp, -3.0_dp])) < 1.0e-12_dp, &
                 "the principal values are not ordered by magnitude")
      if (allocated(error)) return
      call check(error, abs(asymmetry - 1.0_dp/3.0_dp) < 1.0e-12_dp, &
                 "the asymmetry of (1, 2, -3) is not a third")
      if (allocated(error)) return

      tensor = 0.0_dp
      tensor(1, 1) = -1.0_dp
      tensor(2, 2) = 2.0_dp
      tensor(3, 3) = -1.0_dp
      call field_gradient_summary(tensor, principal, asymmetry)
      call check(error, abs(principal(3) - 2.0_dp) < 1.0e-12_dp .and. abs(asymmetry) < 1.0e-12_dp, &
                 "an axial tensor must have its axis last and no asymmetry")
      if (allocated(error)) return

      tensor = 0.0_dp
      tensor(1, 1) = 1.0_dp
      tensor(3, 3) = -1.0_dp
      call field_gradient_summary(tensor, principal, asymmetry)
      call check(error, abs(abs(asymmetry) - 1.0_dp) < 1.0e-12_dp, &
                 "a tensor with a zero principal value has an asymmetry of one")
      if (allocated(error)) return

      ! (1, 2, -3) with its first two axes turned by 45 degrees.
      tensor = 0.0_dp
      tensor(1, 1) = 1.5_dp
      tensor(2, 2) = 1.5_dp
      tensor(1, 2) = -0.5_dp
      tensor(2, 1) = -0.5_dp
      tensor(3, 3) = -3.0_dp
      call field_gradient_summary(tensor, principal, asymmetry)
      call check(error, maxval(abs(principal - [1.0_dp, 2.0_dp, -3.0_dp])) < 1.0e-12_dp, &
                 "a rotated tensor does not have the principal values it started with")
      if (allocated(error)) return

      tensor = 0.0_dp
      call field_gradient_summary(tensor, principal, asymmetry)
      call check(error, abs(asymmetry) < tiny(1.0_dp), &
                 "a vanishing gradient must report no asymmetry, not a division by zero")
   end subroutine test_summary

   subroutine test_isotopes(error)
      !! Which isotope a constant is quoted for, the sign of its moment, and the units
      !!
      !! Hydrogen's is the deuteron and nitrogen's 14N: neither is the
      !! isotope a coupling in hertz is quoted for. Oxygen-17's moment is
      !! negative. Carbon and fluorine have no stable quadrupolar isotope and
      !! must report none. One atomic unit of gradient at a nucleus of one
      !! barn is 234.9647 MHz.
      type(error_type), allocatable, intent(out) :: error

      character(len=8) :: label
      real(dp) :: moment

      call quadrupolar_isotope(1, label, moment)
      call check(error, trim(label) == "2H" .and. moment > 0.0_dp, "hydrogen is not the deuteron")
      if (allocated(error)) return
      call quadrupolar_isotope(7, label, moment)
      call check(error, trim(label) == "14N" .and. abs(moment - 0.02044_dp) < 1.0e-12_dp, &
                 "nitrogen is not 14N with 20.44 millibarn")
      if (allocated(error)) return
      call quadrupolar_isotope(8, label, moment)
      call check(error, trim(label) == "17O" .and. moment < 0.0_dp, &
                 "oxygen-17's moment must be negative")
      if (allocated(error)) return
      call quadrupolar_isotope(6, label, moment)
      call check(error, len_trim(label) == 0 .and. abs(moment) < tiny(1.0_dp), &
                 "carbon has no stable quadrupolar isotope")
      if (allocated(error)) return
      call quadrupolar_isotope(9, label, moment)
      call check(error, len_trim(label) == 0, "fluorine has no stable quadrupolar isotope")
      if (allocated(error)) return
      call quadrupolar_isotope(40, label, moment)
      call check(error, len_trim(label) == 0 .and. abs(moment) < tiny(1.0_dp), &
                 "an element beyond the table must report no isotope")
      if (allocated(error)) return

      write (*, "(4x,a,f12.6)") "MHz per atomic unit and barn ", &
         quadrupole_coupling_mhz(1.0_dp, 1.0_dp)
      call check(error, abs(quadrupole_coupling_mhz(1.0_dp, 1.0_dp) - 234.9647_dp) < 1.0e-3_dp, &
                 "one atomic unit at one barn is not 234.9647 MHz")
      if (allocated(error)) return
      call check(error, abs(quadrupole_coupling_mhz(-2.0_dp, 0.5_dp) + 234.9647_dp) < 1.0e-3_dp, &
                 "the coupling constant is not linear in the gradient and the moment")
   end subroutine test_isotopes

end module test_mqc_czt_efg

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_czt_efg, only: collect_mqc_czt_efg_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0

   testsuites = [ &
                new_testsuite("mqc_czt_efg", collect_mqc_czt_efg_tests) &
                ]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, '(i0, 1x, a)') stat, "test(s) failed!"
      error stop
   end if
end program tester
