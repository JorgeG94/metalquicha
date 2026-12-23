module test_mqc_czt_ri_f12
   !! Pins the F12 correction, the CABS singles, and the integrals under them.
   !!
   !! The energies are those of `tools/cpu_validation/ri_f12_reference.py`,
   !! which assembles full four-index intermediates in numpy; see its docstring
   !! for what it was itself checked against. One comparison is with exact
   !! integrals, so it is also a statement about the fitting error.
   !!
   !! The integrals are checked by identities rather than by numbers: the
   !! Yukawa kernel at a zero exponent is the Coulomb one, which libfint
   !! evaluates by a different route, and the Slater kernel is minus the
   !! derivative of the Yukawa kernel with respect to the exponent.
   !!
   !! In a build without the geminal integrals the one thing to check is that
   !! the refusal names the option that supplies them.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use mqc_error, only: error_t
   use mqc_czt_integrals, only: czt_molecule_t, build_czt_molecule, two_centre, three_centre
   use mqc_czt_rhf, only: rhf_result_t, run_czt_rhf
   use mqc_czt_f12_integrals, only: f12_integrals_available, f12_two_centre, &
                                    f12_three_centre_half, KERNEL_SLATER, KERNEL_YUKAWA
   use mqc_czt_rcc, only: run_czt_rccsd, rcc_result_t, rcc_state_t
   use mqc_czt_rcc_f12, only: rcc_f12_t, F12_A, F12_B, F12_STAR
   use mqc_czt_ri_f12, only: run_czt_ri_f12, f12_reference_t, f12_result_t
   implicit none
   private
   public :: collect_mqc_czt_ri_f12_tests

   real(dp), parameter :: ANG = 1.8897261246257702_dp   !! CODATA 2014, as PySCF
   real(dp), parameter :: E_TOL = 1.0e-12_dp
   real(dp), parameter :: D_TOL = 1.0e-10_dp
   real(dp), parameter :: WATER(3, 3) = ANG*reshape( &
                          [0.0_dp, 0.0_dp, 0.1173_dp, &
                           0.0_dp, 0.7572_dp, -0.4692_dp, &
                           0.0_dp, -0.7572_dp, -0.4692_dp], [3, 3])

contains

   subroutine collect_mqc_czt_ri_f12_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      if (f12_integrals_available()) then
         testsuite = [ &
                     new_unittest("yukawa_at_zero_exponent_is_coulomb", test_coulomb_limit), &
                     new_unittest("slater_is_the_yukawa_exponent_derivative", test_derivative), &
                     new_unittest("ri_mp2_f12_matches_the_numpy_reference", test_reference), &
                     new_unittest("ri_mp2_f12_approaches_the_exact_integrals", test_exact), &
                     new_unittest("ri_ccsd_f12_matches_the_numpy_reference", test_ccsd), &
                     new_unittest("ri_ccsd_f12_variants_match_the_numpy_reference", test_variants), &
                     new_unittest("ri_mp2_f12_of_two_far_apart_atoms_adds_up", test_separated), &
                     new_unittest("ri_mp2_f12_refuses_what_it_cannot_correlate", test_refusals) &
                     ]
      else
         testsuite = [new_unittest("ri_mp2_f12_names_the_missing_option", test_not_built)]
      end if
   end subroutine collect_mqc_czt_ri_f12_tests

   subroutine water_in(name, mol, err)
      character(len=*), intent(in) :: name
      type(czt_molecule_t), intent(out) :: mol
      type(error_t), intent(inout) :: err

      call build_czt_molecule([8, 1, 1], ["O ", "H ", "H "], WATER, name, mol, err)
   end subroutine water_in

   subroutine run_water(aux_name, zeta, frozen, f12, err, triples)
      character(len=*), intent(in) :: aux_name
      real(dp), intent(in) :: zeta
      integer, intent(in) :: frozen
      type(f12_result_t), intent(out) :: f12
      type(error_t), intent(inout) :: err
      real(dp), intent(out), optional :: triples
         !! (T). Present, the correction is RI-CCSD's and not RI-MP2's.

      type(czt_molecule_t) :: mol, cabs, aux
      type(rhf_result_t) :: scf
      type(rcc_result_t) :: rcc
      type(rcc_state_t) :: state
      type(f12_reference_t) :: reference

      call water_in("cc-pvdz-f12", mol, err)
      if (.not. err%has_error()) call water_in("cc-pvdz-f12-optri", cabs, err)
      if (.not. err%has_error()) call water_in(aux_name, aux, err)
      if (.not. err%has_error()) call run_czt_rhf(mol, 10, 200, E_TOL, D_TOL, .false., scf, err)
      if (err%has_error()) return
      reference%n_occ = 5
      reference%n_frozen = frozen
      reference%coeff = scf%orbitals
      reference%orbital_energies = scf%orbital_energies
      if (present(triples)) then
         call run_czt_rccsd(mol, scf%orbitals, scf%orbital_energies, 5, frozen, 100, &
                            E_TOL, .true., .false., rcc, err, aux=aux, state=state)
         if (err%has_error()) return
         triples = rcc%e_triples
         call run_czt_ri_f12(mol, cabs, aux, reference, zeta, f12, err, &
                             t1=state%t1, t2=state%t2)
         return
      end if
      call run_czt_ri_f12(mol, cabs, aux, reference, zeta, f12, err)
   end subroutine run_water

   subroutine test_coulomb_limit(error)
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol, aux
      type(error_t) :: err
      real(dp), allocatable :: metric(:, :), coulomb(:, :), three(:, :), half(:, :, :)
      real(dp), allocatable :: identity(:, :)
      integer :: i

      call water_in("cc-pvdz-f12", mol, err)
      call water_in("aug-cc-pvdz-rifit", aux, err)
      call check(error,.not. err%has_error(), "the molecules must build: "//err%get_full_trace())
      if (allocated(error)) return

      call f12_two_centre(aux, KERNEL_YUKAWA, 0.0_dp, metric)
      call two_centre(aux, coulomb)
      call check(error, maxval(abs(metric - coulomb)) < 1.0e-10_dp, "(P|Q) must be Coulomb's")
      if (allocated(error)) return

      allocate (identity(mol%nao, mol%nao), source=0.0_dp)
      do i = 1, mol%nao
         identity(i, i) = 1.0_dp
      end do
      call f12_three_centre_half(mol, aux, KERNEL_YUKAWA, 0.0_dp, mol%nbas, mol%nbas, &
                                 identity, metric, half)
      call three_centre(mol, aux, three)
      do i = 1, mol%nao
         call check(error, maxval(abs(half(:, :, i) - three((i - 1)*mol%nao + 1:i*mol%nao, :))) &
                    < 1.0e-10_dp, "(mn|P) must be Coulomb's")
         if (allocated(error)) return
      end do
   end subroutine test_coulomb_limit

   subroutine test_derivative(error)
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: aux
      type(error_t) :: err
      real(dp), allocatable :: slater(:, :), up(:, :), down(:, :), up2(:, :), down2(:, :)
      real(dp), parameter :: ZETA = 1.1_dp, STEP = 0.01_dp

      call water_in("aug-cc-pvdz-rifit", aux, err)
      call check(error,.not. err%has_error(), "the molecule must build: "//err%get_full_trace())
      if (allocated(error)) return
      call f12_two_centre(aux, KERNEL_SLATER, ZETA, slater)
      call f12_two_centre(aux, KERNEL_YUKAWA, ZETA + STEP, up)
      call f12_two_centre(aux, KERNEL_YUKAWA, ZETA - STEP, down)
      call f12_two_centre(aux, KERNEL_YUKAWA, ZETA + 2.0_dp*STEP, up2)
      call f12_two_centre(aux, KERNEL_YUKAWA, ZETA - 2.0_dp*STEP, down2)
      ! The five-point derivative, whose error goes as the fourth power.
      up = -(8.0_dp*(up - down) - (up2 - down2))/(12.0_dp*STEP)
      call check(error, maxval(abs(slater - up)) < 1.0e-6_dp*maxval(abs(slater)), &
                 "exp(-zr) must be -d/dz of exp(-zr)/r")
   end subroutine test_derivative

   subroutine test_reference(error)
      !! Same fitting set on both sides, so the same number
      type(error_type), allocatable, intent(out) :: error
      type(f12_result_t) :: f12
      type(error_t) :: err

      call run_water("aug-cc-pvtz-rifit", 1.0_dp, 1, f12, err)
      call check(error,.not. err%has_error(), err%get_full_trace())
      if (allocated(error)) return
      call check(error, f12%singlet, -0.04525639328296543_dp, thr=1.0e-8_dp)
      if (allocated(error)) return
      call check(error, f12%triplet, -0.010122301323592754_dp, thr=1.0e-8_dp)
      if (allocated(error)) return
      call check(error, f12%cabs_singles, -0.003248149232692907_dp, thr=1.0e-9_dp)
      if (allocated(error)) return
      call check(error, f12%n_cabs, 110)
      if (allocated(error)) return

      call run_water("aug-cc-pvdz-rifit", 1.0_dp, 0, f12, err)
      call check(error,.not. err%has_error(), err%get_full_trace())
      if (allocated(error)) return
      call check(error, f12%singlet, -0.06646641711012995_dp, thr=1.0e-8_dp)
      if (allocated(error)) return
      call check(error, f12%triplet, -0.010861072835170491_dp, thr=1.0e-8_dp)
   end subroutine test_reference

   subroutine test_variants(error)
      !! The geminals in the amplitude equations: F12a, F12b and (F12*)
      !!
      !! F12a and F12b share their amplitudes, so the first two rows agree in
      !! everything but the F12 energy.
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol, cabs, aux
      type(rhf_result_t) :: scf
      type(rcc_result_t) :: rcc
      type(rcc_f12_t) :: terms
      type(f12_reference_t) :: reference
      type(f12_result_t) :: f12
      type(error_t) :: err
      integer :: k
      integer, parameter :: VARIANTS(3) = [F12_A, F12_B, F12_STAR]
      real(dp), parameter :: CCSD(3) = [-0.24135553350816683_dp, -0.241355533509494_dp, &
                                        -0.2416441978410933_dp]
      real(dp), parameter :: GEMINAL(3) = [-0.05411369594896413_dp, -0.048075228712709826_dp, &
                                           -0.04980027168262018_dp]
      real(dp), parameter :: TRIPLES(3) = [-0.006829675237851791_dp, -0.006829675237639626_dp, &
                                           -0.006767517094827993_dp]

      call water_in("cc-pvdz-f12", mol, err)
      if (.not. err%has_error()) call water_in("cc-pvdz-f12-optri", cabs, err)
      if (.not. err%has_error()) call water_in("aug-cc-pvtz-rifit", aux, err)
      if (.not. err%has_error()) call run_czt_rhf(mol, 10, 200, E_TOL, D_TOL, .false., scf, err)
      call check(error,.not. err%has_error(), err%get_full_trace())
      if (allocated(error)) return
      reference%n_occ = 5
      reference%n_frozen = 1
      reference%coeff = scf%orbitals
      reference%orbital_energies = scf%orbital_energies

      do k = 1, size(VARIANTS)
         terms%variant = VARIANTS(k)
         call run_czt_ri_f12(mol, cabs, aux, reference, 1.0_dp, f12, err, dressing=terms)
         if (.not. err%has_error()) then
            call run_czt_rccsd(mol, scf%orbitals, scf%orbital_energies, 5, 1, 100, E_TOL, &
                               .true., .false., rcc, err, aux=aux, f12=terms)
         end if
         call check(error,.not. err%has_error(), err%get_full_trace())
         if (allocated(error)) return
         call check(error, rcc%e_singles + rcc%e_doubles, CCSD(k), thr=1.0e-8_dp)
         if (allocated(error)) return
         call check(error, f12%correction + rcc%e_f12, GEMINAL(k), thr=1.0e-8_dp)
         if (allocated(error)) return
         call check(error, rcc%e_triples, TRIPLES(k), thr=1.0e-8_dp)
         if (allocated(error)) return
      end do
   end subroutine test_variants

   subroutine test_ccsd(error)
      !! The perturbative correction to RI-CCSD, and the triples beside it
      type(error_type), allocatable, intent(out) :: error
      type(f12_result_t) :: f12
      type(error_t) :: err
      real(dp) :: triples

      call run_water("aug-cc-pvtz-rifit", 1.0_dp, 1, f12, err, triples)
      call check(error,.not. err%has_error(), err%get_full_trace())
      if (allocated(error)) return
      call check(error, f12%singlet, -0.03319691333575823_dp, thr=1.0e-8_dp)
      if (allocated(error)) return
      call check(error, f12%triplet, -0.00863825472997092_dp, thr=1.0e-8_dp)
      if (allocated(error)) return
      call check(error, triples, -0.007082558605663898_dp, thr=1.0e-8_dp)
      if (allocated(error)) return
      call check(error, f12%cabs_singles, -0.003248149232692907_dp, thr=1.0e-9_dp)
   end subroutine test_ccsd

   subroutine test_exact(error)
      !! A large fitting set against no fitting at all
      type(error_type), allocatable, intent(out) :: error
      type(f12_result_t) :: f12
      type(error_t) :: err

      call run_water("aug-cc-pv5z-rifit", 1.0_dp, 1, f12, err)
      call check(error,.not. err%has_error(), err%get_full_trace())
      if (allocated(error)) return
      call check(error, f12%correction, -0.05536989259094517_dp, thr=2.0e-7_dp)
   end subroutine test_exact

   subroutine test_separated(error)
      !! Two argon atoms 40 bohr apart, all electrons, against twice one
      !!
      !! The core exponents at this distance are past the end of libfint's
      !! geminal quadrature table. Up to v0.11.0 it held the integral at the
      !! table's last value, and this difference was -2.05e-2 hartree. What is
      !! left, 3.2e-7, is the fitting error.
      type(error_type), allocatable, intent(out) :: error
      type(f12_result_t) :: one, two
      type(error_t) :: err

      call run_argon(1, one, err)
      if (.not. err%has_error()) call run_argon(2, two, err)
      call check(error,.not. err%has_error(), err%get_full_trace())
      if (allocated(error)) return
      call check(error, two%correction, 2.0_dp*one%correction, thr=1.0e-6_dp)
   end subroutine test_separated

   subroutine run_argon(n_atoms, f12, err)
      !! One or two argon atoms, 40 bohr apart, with nothing frozen
      integer, intent(in) :: n_atoms
      type(f12_result_t), intent(out) :: f12
      type(error_t), intent(inout) :: err

      type(czt_molecule_t) :: mol, cabs, aux
      type(rhf_result_t) :: scf
      type(f12_reference_t) :: reference
      integer :: numbers(n_atoms)
      character(len=2) :: symbols(n_atoms)
      real(dp) :: coords(3, n_atoms)

      numbers = 18
      symbols = "Ar"
      coords = 0.0_dp
      coords(3, n_atoms) = 40.0_dp*(n_atoms - 1)
      call build_czt_molecule(numbers, symbols, coords, "cc-pvdz-f12", mol, err)
      if (.not. err%has_error()) then
         call build_czt_molecule(numbers, symbols, coords, "cc-pvdz-f12-optri", cabs, err)
      end if
      if (.not. err%has_error()) then
         call build_czt_molecule(numbers, symbols, coords, "aug-cc-pvdz-rifit", aux, err)
      end if
      if (.not. err%has_error()) then
         call run_czt_rhf(mol, 18*n_atoms, 200, E_TOL, D_TOL, .false., scf, err)
      end if
      if (err%has_error()) return
      reference%n_occ = 9*n_atoms
      reference%n_frozen = 0
      reference%coeff = scf%orbitals
      reference%orbital_energies = scf%orbital_energies
      call run_czt_ri_f12(mol, cabs, aux, reference, 0.5_dp, f12, err)
   end subroutine run_argon

   subroutine test_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      type(f12_result_t) :: f12
      type(error_t) :: err_frozen, err_zeta, err_large, err_small

      call run_water("aug-cc-pvdz-rifit", 1.0_dp, 5, f12, err_frozen)
      call check(error, err_frozen%has_error(), "freezing every orbital must be refused")
      if (allocated(error)) return
      call run_water("aug-cc-pvdz-rifit", 0.0_dp, 1, f12, err_zeta)
      call check(error, err_zeta%has_error(), "a zero exponent must be refused")
      if (allocated(error)) return
      ! Past either end of the quadrature's table, where the integrals are
      ! wrong before they stop.
      call run_water("aug-cc-pvdz-rifit", 10.0_dp, 1, f12, err_large)
      call check(error, index(err_large%get_message(), "f12_exponent") > 0, &
                 "an exponent above the table must be refused")
      if (allocated(error)) return
      call run_water("aug-cc-pvdz-rifit", 0.001_dp, 1, f12, err_small)
      call check(error, index(err_small%get_message(), "f12_exponent") > 0, &
                 "an exponent below the table must be refused")
   end subroutine test_refusals

   subroutine test_not_built(error)
      type(error_type), allocatable, intent(out) :: error
      type(f12_result_t) :: f12
      type(error_t) :: err

      call run_water("aug-cc-pvdz-rifit", 1.0_dp, 1, f12, err)
      call check(error, err%has_error(), "a build without the integrals must refuse")
      if (allocated(error)) return
      call check(error, index(err%get_message(), "MQC_ENABLE_F12") > 0, &
                 "the refusal must name the option: "//err%get_message())
   end subroutine test_not_built

end module test_mqc_czt_ri_f12

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_czt_ri_f12, only: collect_mqc_czt_ri_f12_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_czt_ri_f12", collect_mqc_czt_ri_f12_tests)]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if
end program tester
