module test_mqc_czt_ucc
   !! Unrestricted, density-fitted CCSD(T) in spatial orbitals.
   !!
   !! Three independent things are asked of `run_czt_uccsd`, because each is
   !! blind to something:
   !!
   !!   * On open shells, PySCF's *general* spin-orbital CCSD(T) handed the same
   !!     fitted integrals as one antisymmetrised tensor
   !!     (`tools/cpu_validation/uri_ccsd_reference.py`). It has no spin cases,
   !!     so a wrong spin factor here has nothing there to agree with. PySCF's
   !!     spin-blocked `dfuccsd` gives the same numbers to 1e-10 where it runs.
   !!     Conventional UCCSD could not stand in: the fitting error is 1e-4.
   !!   * On a closed shell, `run_czt_rccsd`. That catches a transposed index in
   !!     a block both spins share, to 1e-10, without any reference.
   !!   * The two spins exchanged. A converged energy cannot depend on which one
   !!     is called alpha, and most of the code treats the first spin and the
   !!     second in different ways.
   !!
   !! Then the shapes: a spin with one electron, with none, with none left
   !! outside the core, and with no virtual orbitals. Each leaves some block with
   !! a zero extent.
   !!
   !! UHF can land on different solutions, so the SCF energy is checked against
   !! the reference's before any correlation energy is.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use omp_lib, only: omp_get_max_threads, omp_set_num_threads
   use mqc_error, only: error_t
   use mqc_memory, only: set_memory_budget
   use mqc_physical_fragment, only: physical_fragment_t
   use mqc_result_types, only: calculation_result_t
   use mqc_cuest_iface, only: cuest_scf_settings_t
   use mqc_czt_bridge, only: run_czt_hf
   use mqc_czt_integrals, only: czt_molecule_t, build_czt_molecule
   use mqc_czt_rhf, only: rhf_result_t, run_czt_rhf, run_czt_uhf
   use mqc_czt_rcc, only: rcc_result_t, run_czt_rccsd
   use mqc_czt_ucc, only: ucc_result_t, run_czt_uccsd, ucc_ladder_prefers_direct
   implicit none
   private

   public :: collect_mqc_czt_ucc_tests

   real(dp), parameter :: ANG = 1.8897261246257702_dp
   real(dp), parameter :: SCF_TOL = 1.0e-9_dp
   real(dp), parameter :: CC_TOL = 1.0e-9_dp

contains

   subroutine collect_mqc_czt_ucc_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("doublet_matches_spin_orbital_reference", test_doublet), &
                  new_unittest("triplet_matches_spin_orbital_reference", test_triplet), &
                  new_unittest("closed_shell_equals_spin_adapted", test_closed_shell), &
                  new_unittest("exchanging_the_spins_changes_nothing", test_spin_exchange), &
                  new_unittest("one_beta_electron", test_one_beta), &
                  new_unittest("direct_ladder", test_direct_ladder), &
                  new_unittest("no_beta_electrons", test_no_beta), &
                  new_unittest("no_beta_electrons_outside_the_core", test_beta_all_core), &
                  new_unittest("one_electron_has_no_correlation", test_one_electron), &
                  new_unittest("a_spin_without_virtuals", test_no_virtuals), &
                  new_unittest("does_not_depend_on_thread_count", test_thread_count), &
                  new_unittest("triples_do_not_depend_on_the_memory_budget", test_triples_budget), &
                  new_unittest("bad_arguments_are_refused", test_bad_arguments), &
                  new_unittest("bridge_runs_a_fitted_open_shell", test_bridge_energy), &
                  new_unittest("bridge_refuses_what_is_missing", test_bridge_refusals) &
                  ]
   end subroutine collect_mqc_czt_ucc_tests

   subroutine converged_uhf(error, numbers, symbols, coords, basis, auxiliary, nelec, &
                            multiplicity, e_scf, mol, aux, scf)
      !! A molecule, its auxiliary basis and a UHF checked against `e_scf`
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: numbers(:)
      character(len=2), intent(in) :: symbols(:)
      real(dp), intent(in) :: coords(:, :)       !! (3, atoms), Angstrom
      character(len=*), intent(in) :: basis, auxiliary
      integer, intent(in) :: nelec, multiplicity
      real(dp), intent(in) :: e_scf              !! Zero to leave unchecked
      type(czt_molecule_t), intent(out) :: mol, aux
      type(rhf_result_t), intent(out) :: scf

      type(error_t) :: err

      call build_czt_molecule(numbers, symbols, coords*ANG, basis, mol, err)
      if (.not. err%has_error()) then
         call build_czt_molecule(numbers, symbols, coords*ANG, auxiliary, aux, err)
      end if
      call check(error,.not. err%has_error(), "the molecule and its auxiliary basis must build")
      if (allocated(error)) return
      call run_czt_uhf(mol, nelec, multiplicity, 200, 1.0e-13_dp, 1.0e-10_dp, .false., scf, &
                       err, in_core=.true.)
      call check(error,.not. err%has_error() .and. scf%converged, "UHF must converge")
      if (allocated(error)) return
      if (e_scf /= 0.0_dp) then
         call check(error, scf%energy, e_scf, thr=SCF_TOL, &
                    message="UHF must land on the reference's solution")
      end if
   end subroutine converged_uhf

   subroutine expect(error, label, mol, aux, scf, n_alpha, n_beta, frozen, e_mp2, e_ccsd, e_t)
      !! Run CCSD(T) and check MP2, CCSD and (T) each by itself
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: label
      type(czt_molecule_t), intent(in) :: mol, aux
      type(rhf_result_t), intent(in) :: scf
      integer, intent(in) :: n_alpha, n_beta, frozen
      real(dp), intent(in) :: e_mp2, e_ccsd, e_t

      type(ucc_result_t) :: ucc
      type(error_t) :: err

      call run_czt_uccsd(mol, aux, scf%orbitals, scf%orbitals_beta, scf%orbital_energies, &
                         scf%orbital_energies_beta, n_alpha, n_beta, frozen, 80, 1.0e-11_dp, &
                         .true., .false., ucc, err)
      call check(error,.not. err%has_error() .and. ucc%converged, label//": must converge")
      if (allocated(error)) return
      call check(error, ucc%e_mp2, e_mp2, thr=CC_TOL, message=label//": MP2")
      if (allocated(error)) return
      call check(error, ucc%e_singles + ucc%e_doubles, e_ccsd, thr=CC_TOL, &
                 message=label//": CCSD")
      if (allocated(error)) return
      call check(error, ucc%e_triples, e_t, thr=CC_TOL, message=label//": (T)")
      if (allocated(error)) return
      call check(error, ucc%e_correlation, ucc%e_singles + ucc%e_doubles + ucc%e_triples, &
                 thr=1.0e-14_dp, message=label//": the total is not its parts")
   end subroutine expect

   subroutine nh2(error, mol, aux, scf)
      !! The amino radical, five alpha and four beta electrons, in 6-31G
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t), intent(out) :: mol, aux
      type(rhf_result_t), intent(out) :: scf

      call converged_uhf(error, [7, 1, 1], ["N ", "H ", "H "], &
                         reshape([0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.8_dp, 0.6_dp, &
                                  0.0_dp, -0.8_dp, 0.6_dp], [3, 3]), &
                         "6-31g", "cc-pvdz-rifit", 9, 2, -55.532495458629_dp, mol, aux, scf)
   end subroutine nh2

   subroutine test_doublet(error)
      !! OH and NH2: unequal counts, all electrons and a frozen core
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol, aux
      type(rhf_result_t) :: scf

      call converged_uhf(error, [8, 1], ["O ", "H "], &
                         reshape([0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.9697_dp], [3, 2]), &
                         "6-31g", "cc-pvdz-rifit", 9, 2, -75.363169916232_dp, mol, aux, scf)
      if (allocated(error)) return
      call expect(error, "OH", mol, aux, scf, 5, 4, 0, -0.089160278973_dp, &
                  -0.098816990214_dp, -0.000557775354_dp)
      if (allocated(error)) return
      call expect(error, "OH, frozen core", mol, aux, scf, 5, 4, 1, -0.088209962152_dp, &
                  -0.097961691507_dp, -0.000548401186_dp)
      if (allocated(error)) return
      call mol%destroy()
      call aux%destroy()

      call nh2(error, mol, aux, scf)
      if (allocated(error)) return
      call expect(error, "NH2, frozen core", mol, aux, scf, 5, 4, 1, -0.084632030507_dp, &
                  -0.098695115688_dp, -0.000846344013_dp)
      call mol%destroy()
      call aux%destroy()
   end subroutine test_doublet

   subroutine test_triplet(error)
      !! O2, nine alpha and seven beta electrons, whose (T) is ten times OH's
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol, aux
      type(rhf_result_t) :: scf

      call converged_uhf(error, [8, 8], ["O ", "O "], &
                         reshape([0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.2075_dp], [3, 2]), &
                         "6-31g", "cc-pvdz-rifit", 16, 3, -149.545574551561_dp, mol, aux, scf)
      if (allocated(error)) return
      call expect(error, "O2", mol, aux, scf, 9, 7, 0, -0.239606524607_dp, &
                  -0.235109100085_dp, -0.005755846154_dp)
      if (allocated(error)) return
      call expect(error, "O2, frozen core", mol, aux, scf, 9, 7, 2, -0.237684864713_dp, &
                  -0.233411461364_dp, -0.005724531270_dp)
      call mol%destroy()
      call aux%destroy()
   end subroutine test_triplet

   subroutine test_closed_shell(error)
      !! Water: both spins on the RHF orbitals must give RI-RCCSD(T)
      !!
      !! One set of orbitals for both, so what is compared is the correlation
      !! treatment alone and the two agree to rounding and the amplitudes'
      !! stopping point.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol, aux
      type(rhf_result_t) :: scf
      type(error_t) :: err
      type(rcc_result_t) :: rcc
      type(ucc_result_t) :: ucc
      real(dp) :: c(3, 3)
      integer :: frozen

      c = ANG*reshape([0.0_dp, 0.0_dp, 0.1173_dp, 0.0_dp, 0.7572_dp, -0.4692_dp, &
                       0.0_dp, -0.7572_dp, -0.4692_dp], [3, 3])
      call build_czt_molecule([8, 1, 1], ["O ", "H ", "H "], c, "cc-pvdz", mol, err)
      if (.not. err%has_error()) then
         call build_czt_molecule([8, 1, 1], ["O ", "H ", "H "], c, "cc-pvdz-rifit", aux, err)
      end if
      call check(error,.not. err%has_error(), "water must build")
      if (allocated(error)) return
      call run_czt_rhf(mol, 10, 200, 1.0e-12_dp, 1.0e-9_dp, .false., scf, err, in_core=.true.)
      call check(error,.not. err%has_error() .and. scf%converged, "RHF must converge")
      if (allocated(error)) return

      do frozen = 0, 1
         call run_czt_rccsd(mol, scf%orbitals, scf%orbital_energies, 5, frozen, 80, &
                            1.0e-12_dp, .true., .false., rcc, err, aux=aux)
         call run_czt_uccsd(mol, aux, scf%orbitals, scf%orbitals, scf%orbital_energies, &
                            scf%orbital_energies, 5, 5, frozen, 80, 1.0e-12_dp, .true., &
                            .false., ucc, err)
         call check(error,.not. err%has_error(), "both formulations must converge")
         if (allocated(error)) return
         call check(error, ucc%e_mp2, rcc%e_mp2, thr=1.0e-11_dp, message="closed shell: MP2")
         if (allocated(error)) return
         call check(error, ucc%e_singles + ucc%e_doubles, rcc%e_singles + rcc%e_doubles, &
                    thr=1.0e-10_dp, message="closed shell: CCSD")
         if (allocated(error)) return
         call check(error, ucc%e_triples, rcc%e_triples, thr=1.0e-10_dp, &
                    message="closed shell: (T)")
         if (allocated(error)) return
      end do
      call mol%destroy()
      call aux%destroy()
   end subroutine test_closed_shell

   subroutine test_spin_exchange(error)
      !! NH2 with alpha called beta
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol, aux
      type(rhf_result_t) :: scf
      type(ucc_result_t) :: one, other
      type(error_t) :: err

      call nh2(error, mol, aux, scf)
      if (allocated(error)) return
      call run_czt_uccsd(mol, aux, scf%orbitals, scf%orbitals_beta, scf%orbital_energies, &
                         scf%orbital_energies_beta, 5, 4, 0, 80, 1.0e-12_dp, .true., .false., &
                         one, err)
      call run_czt_uccsd(mol, aux, scf%orbitals_beta, scf%orbitals, scf%orbital_energies_beta, &
                         scf%orbital_energies, 4, 5, 0, 80, 1.0e-12_dp, .true., .false., &
                         other, err)
      call check(error,.not. err%has_error(), "both orders must converge")
      if (allocated(error)) return
      call check(error, one%e_singles, other%e_singles, thr=1.0e-11_dp, message="singles")
      if (allocated(error)) return
      call check(error, one%e_doubles, other%e_doubles, thr=1.0e-11_dp, message="doubles")
      if (allocated(error)) return
      call check(error, one%e_triples, other%e_triples, thr=1.0e-11_dp, message="(T)")
      call mol%destroy()
      call aux%destroy()
   end subroutine test_spin_exchange

   subroutine test_one_beta(error)
      !! Lithium: one beta electron, so no beta pair and no abb triples
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol, aux
      type(rhf_result_t) :: scf

      call converged_uhf(error, [3], ["Li"], reshape([0.0_dp, 0.0_dp, 0.0_dp], [3, 1]), &
                         "cc-pvdz", "def2-svp-rifit", 3, 2, -7.432420527596_dp, mol, aux, scf)
      if (allocated(error)) return
      call expect(error, "Li", mol, aux, scf, 2, 1, 0, -0.000193210017_dp, &
                  -0.000217742860_dp, -0.000000230853_dp)
      call mol%destroy()
      call aux%destroy()
   end subroutine test_one_beta

   subroutine test_direct_ladder(error)
      !! Lithium in cc-pVTZ, which takes the ladder that never forms (ac|bd)
      !!
      !! OH in 6-31G, in `test_doublet`, takes the other. Both choices are
      !! asserted, so retuning the crossover cannot leave either untested.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol, aux
      type(rhf_result_t) :: scf

      call converged_uhf(error, [3], ["Li"], reshape([0.0_dp, 0.0_dp, 0.0_dp], [3, 1]), &
                         "cc-pvtz", "def2-tzvp-rifit", 3, 2, -7.432702051225_dp, mol, aux, scf)
      if (allocated(error)) return
      call check(error, ucc_ladder_prefers_direct(mol%nao - 2, mol%nao - 1, 2, aux%nao, .false.) &
                 .and. ucc_ladder_prefers_direct(mol%nao - 2, mol%nao - 2, 1, aux%nao, .true.), &
                 "Li in cc-pVTZ must select the direct ladder")
      if (allocated(error)) return
      call check(error,.not. ucc_ladder_prefers_direct(6, 7, 20, 70, .false.) &
                 .and. .not. ucc_ladder_prefers_direct(6, 6, 10, 70, .true.), &
                 "OH in 6-31G must select the assembled ladder")
      if (allocated(error)) return
      call expect(error, "Li, direct ladder", mol, aux, scf, 2, 1, 0, -0.011186176726_dp, &
                  -0.013350178150_dp, -0.000016070979_dp)
      call mol%destroy()
      call aux%destroy()
   end subroutine test_direct_ladder

   subroutine test_no_beta(error)
      !! Triplet H2, two electrons and so no triples, and quartet Be+, which has
      !! three of one spin and so nothing but the same-spin ones
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol, aux
      type(rhf_result_t) :: scf

      call converged_uhf(error, [1, 1], ["H ", "H "], &
                         reshape([0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.4_dp], [3, 2]), &
                         "cc-pvdz", "cc-pvdz-rifit", 2, 3, -0.950513963334_dp, mol, aux, scf)
      if (allocated(error)) return
      call expect(error, "triplet H2", mol, aux, scf, 2, 0, 0, -0.001035424575_dp, &
                  -0.001465746429_dp, 0.0_dp)
      if (allocated(error)) return
      call mol%destroy()
      call aux%destroy()

      call converged_uhf(error, [4], ["Be"], reshape([0.0_dp, 0.0_dp, 0.0_dp], [3, 1]), &
                         "6-31g", "def2-svp-rifit", 3, 4, -9.951365917515_dp, mol, aux, scf)
      if (allocated(error)) return
      call expect(error, "quartet Be+", mol, aux, scf, 3, 0, 0, -0.000135694721_dp, &
                  -0.000186368997_dp, -0.000000008096_dp)
      call mol%destroy()
      call aux%destroy()
   end subroutine test_no_beta

   subroutine test_beta_all_core(error)
      !! Frozen-core lithium has one active electron and nothing to correlate
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol, aux
      type(rhf_result_t) :: scf

      call converged_uhf(error, [3], ["Li"], reshape([0.0_dp, 0.0_dp, 0.0_dp], [3, 1]), &
                         "cc-pvdz", "def2-svp-rifit", 3, 2, -7.432420527596_dp, mol, aux, scf)
      if (allocated(error)) return
      call expect(error, "frozen-core Li", mol, aux, scf, 2, 1, 1, 0.0_dp, 0.0_dp, 0.0_dp)
      call mol%destroy()
      call aux%destroy()
   end subroutine test_beta_all_core

   subroutine test_one_electron(error)
      !! The hydrogen atom: one alpha electron, zero beta, zero correlation
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol, aux
      type(rhf_result_t) :: scf

      call converged_uhf(error, [1], ["H "], reshape([0.0_dp, 0.0_dp, 0.0_dp], [3, 1]), &
                         "cc-pvdz", "cc-pvdz-rifit", 1, 2, 0.0_dp, mol, aux, scf)
      if (allocated(error)) return
      call expect(error, "H", mol, aux, scf, 1, 0, 0, 0.0_dp, 0.0_dp, 0.0_dp)
      call mol%destroy()
      call aux%destroy()
   end subroutine test_one_electron

   subroutine test_no_virtuals(error)
      !! Triplet HeH+ in a minimal basis fills both alpha orbitals
      !!
      !! Two functions, two alpha electrons and no beta: alpha has nowhere to go
      !! and beta has nothing to send. Zero, and not an error.
      !!
      !! OH in STO-3G is the other half of it: five alpha electrons in six
      !! functions leave a single alpha virtual, so no pair a > b exists.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol, aux
      type(rhf_result_t) :: scf

      call converged_uhf(error, [2, 1], ["He", "H "], &
                         reshape([0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.5_dp], [3, 2]), &
                         "sto-3g", "def2-svp-rifit", 2, 3, 0.0_dp, mol, aux, scf)
      if (allocated(error)) return
      call expect(error, "HeH+", mol, aux, scf, 2, 0, 0, 0.0_dp, 0.0_dp, 0.0_dp)
      if (allocated(error)) return
      call mol%destroy()
      call aux%destroy()

      call converged_uhf(error, [8, 1], ["O ", "H "], &
                         reshape([0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.9697_dp], [3, 2]), &
                         "sto-3g", "cc-pvdz-rifit", 9, 2, -74.362637545612_dp, mol, aux, scf)
      if (allocated(error)) return
      call expect(error, "OH, one alpha virtual", mol, aux, scf, 5, 4, 0, -0.015797927213_dp, &
                  -0.024496509273_dp, -0.000000230750_dp)
      call mol%destroy()
      call aux%destroy()
   end subroutine test_no_virtuals

   subroutine test_thread_count(error)
      !! One thread and three must give the same CCSD(T)
      !!
      !! To 1e-11 rather than exactly: a block handed to the BLAS is not promised
      !! to round the same way however it is cut. A race moves it by far more.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol, aux
      type(rhf_result_t) :: scf
      type(ucc_result_t) :: one, three
      type(error_t) :: err
      integer :: threads_before

      call converged_uhf(error, [8, 8], ["O ", "O "], &
                         reshape([0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.2075_dp], [3, 2]), &
                         "cc-pvdz", "cc-pvdz-rifit", 16, 3, 0.0_dp, mol, aux, scf)
      if (allocated(error)) return
      threads_before = omp_get_max_threads()
      call omp_set_num_threads(1)
      call run_czt_uccsd(mol, aux, scf%orbitals, scf%orbitals_beta, scf%orbital_energies, &
                         scf%orbital_energies_beta, 9, 7, 2, 80, 1.0e-10_dp, .true., .false., &
                         one, err)
      call omp_set_num_threads(3)
      call run_czt_uccsd(mol, aux, scf%orbitals, scf%orbitals_beta, scf%orbital_energies, &
                         scf%orbital_energies_beta, 9, 7, 2, 80, 1.0e-10_dp, .true., .false., &
                         three, err)
      call omp_set_num_threads(threads_before)
      call check(error,.not. err%has_error(), "both thread counts must converge")
      if (allocated(error)) return
      call check(error, one%iterations, three%iterations, "the iteration count moved")
      if (allocated(error)) return
      call check(error, one%e_singles, three%e_singles, thr=1.0e-11_dp, message="singles")
      if (allocated(error)) return
      call check(error, one%e_doubles, three%e_doubles, thr=1.0e-11_dp, message="doubles")
      if (allocated(error)) return
      call check(error, one%e_triples, three%e_triples, thr=1.0e-11_dp, message="(T)")
      call mol%destroy()
      call aux%destroy()
   end subroutine test_thread_count

   subroutine test_triples_budget(error)
      !! (T) with room for everything, for smaller tiles only, and for nothing
      !!
      !! With 7 and 5 active occupied and 19 and 21 virtual orbitals of a spin,
      !! three threads want about 2 MB. The second budget takes the tiles down
      !! and the third leaves one thread and one virtual a side.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol, aux
      type(rhf_result_t) :: scf
      type(ucc_result_t) :: ucc
      type(error_t) :: err
      real(dp), parameter :: GIGABYTES(3) = [1.0_dp, 1.2e-3_dp, 1.0e-6_dp]
      real(dp) :: triples(3)
      integer :: threads_before, k

      call converged_uhf(error, [8, 8], ["O ", "O "], &
                         reshape([0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.2075_dp], [3, 2]), &
                         "cc-pvdz", "cc-pvdz-rifit", 16, 3, 0.0_dp, mol, aux, scf)
      if (allocated(error)) return
      threads_before = omp_get_max_threads()
      call omp_set_num_threads(3)
      do k = 1, 3
         call set_memory_budget(GIGABYTES(k))
         call run_czt_uccsd(mol, aux, scf%orbitals, scf%orbitals_beta, scf%orbital_energies, &
                            scf%orbital_energies_beta, 9, 7, 2, 80, 1.0e-10_dp, .true., .false., &
                            ucc, err)
         triples(k) = ucc%e_triples
      end do
      call set_memory_budget(0.0_dp)
      call omp_set_num_threads(threads_before)
      call mol%destroy()
      call aux%destroy()
      call check(error,.not. err%has_error(), "every budget must converge")
      if (allocated(error)) return
      call check(error, triples(1) < -1.0e-3_dp, "there must be a (T) to compare")
      if (allocated(error)) return
      call check(error, triples(2), triples(1), thr=1.0e-11_dp, message="smaller tiles")
      if (allocated(error)) return
      call check(error, triples(3), triples(1), thr=1.0e-11_dp, message="one thread, one virtual")
   end subroutine test_triples_budget

   subroutine test_bad_arguments(error)
      !! A core deeper than a spin's occupation, no occupied orbital left, and
      !! orbital energies of the wrong length
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol, aux
      type(rhf_result_t) :: scf
      type(ucc_result_t) :: ucc
      type(error_t) :: err

      call converged_uhf(error, [3], ["Li"], reshape([0.0_dp, 0.0_dp, 0.0_dp], [3, 1]), &
                         "cc-pvdz", "def2-svp-rifit", 3, 4, 0.0_dp, mol, aux, scf)
      if (allocated(error)) return
      call run_czt_uccsd(mol, aux, scf%orbitals, scf%orbitals_beta, scf%orbital_energies, &
                         scf%orbital_energies_beta, 3, 0, 1, 80, 1.0e-10_dp, .false., .false., &
                         ucc, err)
      call check(error, err%has_error(), "a core deeper than the beta occupation was accepted")
      if (allocated(error)) return
      call check(error, index(err%get_message(), "frozen core") > 0, &
                 "the refusal must name the frozen core")
      if (allocated(error)) return

      call err%clear()
      call run_czt_uccsd(mol, aux, scf%orbitals, scf%orbitals_beta, scf%orbital_energies, &
                         scf%orbital_energies_beta, 2, 2, 2, 80, 1.0e-10_dp, .false., .false., &
                         ucc, err)
      call check(error, err%has_error(), "a frozen core of everything was accepted")
      if (allocated(error)) return

      call err%clear()
      call run_czt_uccsd(mol, aux, scf%orbitals, scf%orbitals_beta, scf%orbital_energies, &
                         scf%orbital_energies_beta(2:), 2, 1, 0, 80, 1.0e-10_dp, .false., &
                         .false., ucc, err)
      call check(error, err%has_error(), "too few beta orbital energies were accepted")
      call mol%destroy()
      call aux%destroy()
   end subroutine test_bad_arguments

   !===========================================================================
   ! Through the bridge
   !===========================================================================

   subroutine hydroxyl(fragment)
      !! OH as the bridge takes it
      type(physical_fragment_t), intent(out) :: fragment

      fragment%n_atoms = 2
      allocate (fragment%element_numbers(2), fragment%coordinates(3, 2))
      fragment%element_numbers = [8, 1]
      fragment%coordinates = reshape([0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                                      0.9697_dp*ANG], [3, 2])
      fragment%charge = 0
      fragment%multiplicity = 2
      fragment%nelec = 9
   end subroutine hydroxyl

   subroutine fitted_ccsd(settings)
      !! `ri-ccsd(t)` over an exact reference, 6-31G, nothing frozen
      type(cuest_scf_settings_t), intent(out) :: settings

      settings%basis_set = "6-31g"
      settings%aux_basis_set = "cc-pvdz-rifit"
      settings%density_fitting = .false.
      settings%corr_density_fitting = .true.
      settings%run_cc = .true.
      settings%cc_triples = .true.
      settings%freeze_core = .false.
      settings%energy_tol = 1.0e-13_dp
      settings%density_tol = 1.0e-10_dp
      settings%cc_tolerance = 1.0e-11_dp
      settings%verbose = .false.
   end subroutine fitted_ccsd

   subroutine test_bridge_energy(error)
      !! An open-shell fitted deck reaches `run_czt_uccsd`, and its parts add up
      type(error_type), allocatable, intent(out) :: error

      type(physical_fragment_t) :: fragment
      type(cuest_scf_settings_t) :: settings
      type(calculation_result_t) :: result

      call hydroxyl(fragment)
      call fitted_ccsd(settings)
      call run_czt_hf(settings, fragment, result, .false.)
      call check(error,.not. result%has_error, "a fitted open-shell CCSD(T) must run")
      if (allocated(error)) return
      call check(error, result%energy%cc%total(), -0.099374765568_dp, thr=CC_TOL, &
                 message="correlation energy through the bridge")
      if (allocated(error)) return
      call check(error, result%energy%total(), -75.462544681800_dp, thr=CC_TOL, &
                 message="total energy through the bridge")
   end subroutine test_bridge_energy

   subroutine expect_refusal(error, settings, want_gradient, phrase)
      !! The run must fail, with `phrase` in its message
      type(error_type), allocatable, intent(out) :: error
      type(cuest_scf_settings_t), intent(in) :: settings
      logical, intent(in) :: want_gradient
      character(len=*), intent(in) :: phrase

      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result

      call hydroxyl(fragment)
      call run_czt_hf(settings, fragment, result, want_gradient)
      call check(error, result%has_error, "accepted: "//phrase)
      if (allocated(error)) return
      call check(error, index(result%error%get_message(), phrase) > 0, &
                 "expected '"//phrase//"' in: "//result%error%get_message())
   end subroutine expect_refusal

   subroutine test_bridge_refusals(error)
      !! The combinations nothing implements stay refused, each by its own name
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings

      call fitted_ccsd(settings)
      call expect_refusal(error, settings, .true., "an open shell")
      if (allocated(error)) return

      settings%density_fitting = .true.
      call expect_refusal(error, settings, .false., "density-fitted unrestricted reference")
      if (allocated(error)) return

      call fitted_ccsd(settings)
      settings%restricted_open = .true.
      call expect_refusal(error, settings, .false., "model.restricted_open")
      if (allocated(error)) return

      call fitted_ccsd(settings)
      settings%run_f12 = .true.
      ! In both messages: with F12 compiled in, and without.
      call expect_refusal(error, settings, .false., "over a closed-shell")
   end subroutine test_bridge_refusals

end module test_mqc_czt_ucc

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_czt_ucc, only: collect_mqc_czt_ucc_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_czt_ucc", collect_mqc_czt_ucc_tests)]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if
end program tester
