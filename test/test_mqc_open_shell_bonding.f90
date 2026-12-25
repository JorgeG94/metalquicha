!! The quasi-atomic analysis and the energy of formation of open shells
module test_mqc_open_shell_bonding
   !! Section 5 of Del Angel Cruz, Gordon and Ruedenberg, J. Am. Chem. Soc. 147,
   !! 42262 (2025), on wave functions that are not singlets: H2+, CH3, NH, OH
   !! and O2. The closed shells are `test_mqc_ieda_formation`'s.
   !!
   !! The numbers pinned are those of
   !! `tools/cpu_validation/ieda_formation_reference.py`, which shares no code
   !! with this one; its `--check-h2-cation` holds H2+ to the closed
   !! one-electron expressions as well. Everything here goes through the
   !! bridge, as a deck does, so the refusals and the choice of reference are
   !! tested with the numbers.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use mqc_error, only: error_t
   use mqc_czt_bridge, only: run_czt_hf, run_czt_mcscf
   use mqc_cuest_iface, only: cuest_scf_settings_t
   use mqc_physical_fragment, only: physical_fragment_t
   use mqc_result_types, only: calculation_result_t
   use mqc_ieda_formation_types, only: ieda_formation_t, IEDA_N_ROWS, IEDA_N_STEPS, &
                                       IEDA_N_COLUMNS, IEDA_ROW_COULOMB, &
                                       IEDA_ROW_SHARING_INTRA, IEDA_ROW_SHARING_COULOMB, &
                                       IEDA_ROW_PROMOTION, IEDA_KINETIC, IEDA_NUCLEAR, &
                                       IEDA_REPULSION, IEDA_ROW_ORBITAL, &
                                       IEDA_ROW_INTERFERENCE, IEDA_ENERGY_COLUMN, &
                                       IEDA_KINETIC_COLUMN
   implicit none
   private

   public :: collect_mqc_open_shell_bonding_tests

   real(dp), parameter :: TOL_ENERGY = 1.0e-8_dp
   real(dp), parameter :: TOL_ROWS = 1.0e-6_dp
      !! Hartree. Two SCFs, two CIs and the free atoms, each converged on its
      !! own; what the closed shells are held to.
   real(dp), parameter :: TOL_EXACT = 1.0e-10_dp
      !! Hartree. For numbers that are zero, or equal, by construction

   real(dp), parameter :: H2P(3, 2) = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                                               0.0_dp, 0.0_dp, 2.0_dp], [3, 2])
   real(dp), parameter :: CH3(3, 4) = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                                               2.04_dp, 0.0_dp, 0.0_dp, &
                                               -1.02_dp, 1.7667_dp, 0.0_dp, &
                                               -1.02_dp, -1.7667_dp, 0.0_dp], [3, 4])
   real(dp), parameter :: NH(3, 2) = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                                              0.0_dp, 0.0_dp, 1.96_dp], [3, 2])
   real(dp), parameter :: OH(3, 2) = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                                              0.0_dp, 0.0_dp, 1.85_dp], [3, 2])
   real(dp), parameter :: O2(3, 2) = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                                              0.0_dp, 0.0_dp, 2.282_dp], [3, 2])

   !! 6-31G. The rows are (E, T, V) of the paper's Table 1 in order; the first
   !! three molecules on restricted open-shell orbitals, the last two on a
   !! full valence CASSCF
   real(dp), parameter :: H2P_E_SCF = -0.584036393004_dp
   real(dp), parameter :: H2P_E_PSI = -0.584036393004_dp
   real(dp), parameter :: H2P_E_ZERO = -0.369137502493_dp
   real(dp), parameter :: H2P_ROWS(IEDA_N_COLUMNS, IEDA_N_ROWS) = reshape([ &
                                                              -0.000000000000_dp, 0.000000000000_dp, -0.000000000000_dp, &
                                                               0.025947456284_dp, 0.164827006284_dp, -0.138879550001_dp, &
                                                               0.045176874559_dp, 0.106897868426_dp, -0.061720993867_dp, &
                                                                0.057971075865_dp, 0.000000000000_dp, 0.057971075865_dp, &
                                                               0.000000000000_dp, -0.000000000000_dp, 0.000000000000_dp, &
                                                                0.000000000000_dp, 0.000000000000_dp, 0.000000000000_dp, &
                                                            -0.214898890511_dp, -0.185221921087_dp, -0.029676969424_dp], &
                                                                          [IEDA_N_COLUMNS, IEDA_N_ROWS])
   real(dp), parameter :: CH3_E_SCF = -39.543338768625_dp
   real(dp), parameter :: CH3_E_PSI = -39.599835646993_dp
   real(dp), parameter :: CH3_E_ZERO = -37.512028638234_dp
   real(dp), parameter :: CH3_ROWS(IEDA_N_COLUMNS, IEDA_N_ROWS) = reshape([ &
                                                               0.217281086346_dp, -0.285450919410_dp, 0.502732005757_dp, &
                                                               0.426559110816_dp, 0.946051888403_dp, -0.519492777587_dp, &
                                                               1.031244202896_dp, 2.757254227989_dp, -1.726010025094_dp, &
                                                              -0.014577300048_dp, 0.000000000000_dp, -0.014577300048_dp, &
                                                                0.967760294811_dp, 0.425351179246_dp, 0.542409115565_dp, &
                                                              -0.644558390250_dp, 0.000000000000_dp, -0.644558390250_dp, &
                                                             -2.411008913320_dp, -3.438870350718_dp, 1.027861437398_dp], &
                                                                          [IEDA_N_COLUMNS, IEDA_N_ROWS])
   real(dp), parameter :: CH3_C_STEPS(4, IEDA_N_STEPS) = reshape([ &
                                           0.217281086346_dp, -0.285450919410_dp, 0.662679928188_dp, -0.159947922432_dp, &
                                            0.042390732867_dp, 0.136212226702_dp, -0.201414125322_dp, 0.107592631488_dp, &
                                           0.461521809591_dp, 1.877042657277_dp, -2.504966959586_dp, 1.089446111900_dp], &
                                                                 [4, IEDA_N_STEPS])
   real(dp), parameter :: NH_E_SCF = -54.938349948004_dp
   real(dp), parameter :: NH_E_PSI = -54.962430315611_dp
   real(dp), parameter :: NH_E_ZERO = -54.260758667110_dp
   real(dp), parameter :: NH_ROWS(IEDA_N_COLUMNS, IEDA_N_ROWS) = reshape([ &
                                                               0.142936985011_dp, -0.076186291284_dp, 0.219123276295_dp, &
                                                                0.155300536687_dp, 0.034274469312_dp, 0.121026067375_dp, &
                                                               0.308442479240_dp, 1.014322938418_dp, -0.705880459178_dp, &
                                                                0.015801933722_dp, 0.000000000000_dp, 0.015801933722_dp, &
                                                               0.291488595198_dp, 0.366779996625_dp, -0.075291401427_dp, &
                                                              -0.191650041541_dp, 0.000000000000_dp, -0.191650041541_dp, &
                                                             -0.801510202158_dp, -1.260314120895_dp, 0.458803918737_dp], &
                                                                         [IEDA_N_COLUMNS, IEDA_N_ROWS])
   real(dp), parameter :: OH_E_SCF = -75.361708375748_dp
   real(dp), parameter :: OH_E_PSI = -75.388534680268_dp
   real(dp), parameter :: OH_E_ZERO = -74.446405215458_dp
   real(dp), parameter :: OH_ROWS(IEDA_N_COLUMNS, IEDA_N_ROWS) = reshape([ &
                                                               0.172846265128_dp, -0.119876879817_dp, 0.292723144945_dp, &
                                                               0.241046663422_dp, 0.455722865892_dp, -0.214676202470_dp, &
                                                               0.609964427233_dp, 1.504640789740_dp, -0.894676362507_dp, &
                                                              -0.191719766523_dp, 0.000000000000_dp, -0.191719766523_dp, &
                                                               0.227593585771_dp, 0.700166261172_dp, -0.472572675401_dp, &
                                                              -0.144859622856_dp, 0.000000000000_dp, -0.144859622856_dp, &
                                                             -1.024863427724_dp, -2.363427871175_dp, 1.338564443451_dp], &
                                                                         [IEDA_N_COLUMNS, IEDA_N_ROWS])
   real(dp), parameter :: O2_E_SCF = -149.527991630273_dp
   real(dp), parameter :: O2_E_PSI = -149.642222480409_dp
   real(dp), parameter :: O2_E_ZERO = -148.283710395688_dp
   real(dp), parameter :: O2_ROWS(IEDA_N_COLUMNS, IEDA_N_ROWS) = reshape([ &
                                                               0.292891653740_dp, -0.167968963311_dp, 0.460860617051_dp, &
                                                               0.377495934873_dp, 1.293552509673_dp, -0.916056574799_dp, &
                                                               0.942254616657_dp, 2.778218690914_dp, -1.835964074257_dp, &
                                                              -0.335732809925_dp, 0.000000000000_dp, -0.335732809925_dp, &
                                                               0.524632162219_dp, -0.020625793289_dp, 0.545257955508_dp, &
                                                              -0.248568724186_dp, 0.000000000000_dp, -0.248568724186_dp, &
                                                             -1.634575522754_dp, -3.377688239617_dp, 1.743112716863_dp], &
                                                                         [IEDA_N_COLUMNS, IEDA_N_ROWS])
   !! CASCI(7,6) of OH and CASCI(3,3) of CH3 on PySCF's restricted open-shell
   !! orbitals, whose blocks are canonical in the same spin-averaged Fock matrix
   real(dp), parameter :: OH_CASCI = -75.383152673222_dp
   real(dp), parameter :: CH3_CASCI = -39.543841782878_dp

contains

   subroutine collect_mqc_open_shell_bonding_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("one_electron_bond", one_electron_bond), &
                  new_unittest("one_electron_bond_at_long_range", one_electron_bond_far), &
                  new_unittest("one_electron_bond_on_casscf", one_electron_bond_on_casscf), &
                  new_unittest("doublet_on_restricted_open_shell", doublet_on_rohf), &
                  new_unittest("triplet_by_both_ci_routes", triplet_by_both_ci_routes), &
                  new_unittest("doublet_on_casscf", doublet_on_casscf), &
                  new_unittest("triplet_on_casscf", triplet_on_casscf), &
                  new_unittest("triplet_in_a_restricted_space", triplet_in_ormas), &
                  new_unittest("open_determinant_energy_adds_up", open_determinant_energy), &
                  new_unittest("doublet_casci_energy", doublet_casci_energy), &
                  new_unittest("charges_have_to_be_said", charges_have_to_be_said), &
                  new_unittest("ion_without_free_atoms", ion_without_free_atoms), &
                  new_unittest("two_sets_of_orbitals_are_refused", two_sets_refused), &
                  new_unittest("odd_electron_mcscf_refusals", odd_electron_mcscf_refusals) &
                  ]
   end subroutine collect_mqc_open_shell_bonding_tests

   subroutine molecule(atomic_numbers, coordinates, charge, multiplicity, fragment)
      !! A whole molecule, as the driver hands it to the bridge
      integer, intent(in) :: atomic_numbers(:)
      real(dp), intent(in) :: coordinates(:, :)     !! (3, n_atoms), Bohr
      integer, intent(in) :: charge, multiplicity
      type(physical_fragment_t), intent(out) :: fragment

      fragment%n_atoms = size(atomic_numbers)
      fragment%charge = charge
      fragment%multiplicity = multiplicity
      fragment%nelec = sum(atomic_numbers) - charge
      fragment%n_caps = 0
      fragment%element_numbers = atomic_numbers
      fragment%coordinates = coordinates
   end subroutine molecule

   subroutine split_settings(casscf, settings)
      !! A deck asking for the resolution on one of the two kinds of orbitals
      logical, intent(in) :: casscf
      type(cuest_scf_settings_t), intent(out) :: settings

      settings%basis_set = "6-31g"
      settings%energy_tol = 1.0e-11_dp
      settings%max_iter = 200
      settings%bonding_analysis = "gms_quao"
      settings%bonding_adaptation_split = .true.
      settings%restricted_open = .not. casscf
      settings%mcscf%full_valence = casscf
      settings%mcscf%optimize_orbitals = casscf
   end subroutine split_settings

   subroutine run(settings, fragment, result, error)
      !! Through the bridge, by whichever of its two routes the settings name
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      type(calculation_result_t), intent(out) :: result
      type(error_type), allocatable, intent(out) :: error

      if (settings%mcscf%full_valence .or. settings%mcscf%n_active_orbitals > 0) then
         call run_czt_mcscf(settings, fragment, result)
      else
         call run_czt_hf(settings, fragment, result)
      end if
      call check(error,.not. result%has_error, "the run failed: "// &
                 result%error%get_message())
   end subroutine run

   subroutine check_table(table, e_psi, e_zero, spin_square, rows, label, error)
      !! One resolution against the reference
      type(ieda_formation_t), intent(in) :: table
      real(dp), intent(in) :: e_psi, e_zero, spin_square
      real(dp), intent(in) :: rows(IEDA_N_COLUMNS, IEDA_N_ROWS)
      character(len=*), intent(in) :: label
      type(error_type), allocatable, intent(out) :: error

      call check(error, table%available, label//": no resolution came back")
      if (allocated(error)) return
      call check(error, table%energy, e_psi, thr=TOL_ENERGY, more=label//": E(Psi)")
      if (allocated(error)) return
      call check(error, table%energy_no_sharing, e_zero, thr=TOL_ROWS, more=label//": E(Psi0)")
      if (allocated(error)) return
      call check(error, table%s_squared, spin_square, thr=TOL_ENERGY, more=label//": <S^2>")
      if (allocated(error)) return
      call check(error, maxval(abs(table%rows - rows)), 0.0_dp, thr=TOL_ROWS, &
                 more=label//": the worst entry of the seven rows")
   end subroutine check_table

   subroutine one_electron_bond(error)
      !! H2+, where sharing is interference and nothing else
      !!
      !! One electron: no promotion, no repulsion, and half an electron on
      !! each atom of `Psi` against one on one atom of `Psi0`, so the
      !! intra-atomic and Coulombic changes cancel exactly between the atoms.
      !! The proton can be either atom, and the table does not change.
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result, other, resolved

      call split_settings(.false., settings)
      settings%bonding_atom_charges = [0, 1]
      call molecule([1, 1], H2P, 1, 2, fragment)
      call run(settings, fragment, result, error)
      if (allocated(error)) return
      call check(error, result%energy%scf, H2P_E_SCF, thr=TOL_ENERGY, more="H2+ energy")
      if (allocated(error)) return
      associate (table => result%formation_resolution)
         call check_table(table, H2P_E_PSI, H2P_E_ZERO, 0.75_dp, H2P_ROWS, "H2+", error)
         if (allocated(error)) return
         call check(error, maxval(abs(table%rows(:, [IEDA_ROW_PROMOTION, &
                                                     IEDA_ROW_SHARING_INTRA, &
                                                     IEDA_ROW_SHARING_COULOMB]))), 0.0_dp, &
                    thr=TOL_ROWS, more="three rows of a one-electron bond are zero")
         if (allocated(error)) return
         call check(error, table%neutral_weight, 0.5_dp, thr=TOL_ENERGY, &
                    more="half of H2+ is H and H+")
         if (allocated(error)) return
         call check(error, table%free_energy(2), 0.0_dp, thr=TOL_EXACT, &
                    more="a bare nucleus has no energy")
         if (allocated(error)) return
         call check(error, all(table%atom_charges == [0, 1]), "the charges come back")
         if (allocated(error)) return
      end associate

      settings%bonding_atom_charges = [1, 0]
      call run(settings, fragment, other, error)
      if (allocated(error)) return
      call check(error, maxval(abs(other%formation_resolution%rows &
                                   - result%formation_resolution%rows)), 0.0_dp, &
                 thr=TOL_ENERGY, more="either atom of H2+ can be the proton")
      if (allocated(error)) return

      settings%bonding_no_sharing_ci = "resolve"
      call run(settings, fragment, resolved, error)
      if (allocated(error)) return
      call check(error, maxval(abs(resolved%formation_resolution%rows &
                                   - result%formation_resolution%rows)), 0.0_dp, &
                 thr=TOL_ENERGY, more="H2+ solved in the quasi-atomic basis")
   end subroutine one_electron_bond

   subroutine one_electron_bond_far(error)
      !! H and H+ sixteen bohr apart: the energy of formation and its rows go to zero
      !!
      !! In every column but one place. One electron says nothing about the odd
      !! orbital, which the accurate free-atom 1s supplies, and what that
      !! differs by from the 1s of the basis stays in the kinetic parts of
      !! orbital modification and interference with opposite signs: 0.5
      !! millihartree in 6-31G at any distance, 0.14 in cc-pVTZ.
      !!
      !! Not further out: the two states of the electron come within 1e-6
      !! hartree and the SCF is free to stop on it sitting on one atom.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: FAR(3, 2) = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                                                  0.0_dp, 0.0_dp, 16.0_dp], [3, 2])
      real(dp), parameter :: NEARLY_ZERO = 1.0e-6_dp
      real(dp), parameter :: BASIS_RESIDUE = 4.9662e-4_dp
         !! The reference at 18 bohr, where it has stopped moving
      real(dp), parameter :: RESIDUE_TOL = 1.0e-6_dp
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result

      call split_settings(.false., settings)
      settings%bonding_atom_charges = [0, 1]
      call molecule([1, 1], FAR, 1, 2, fragment)
      call run(settings, fragment, result, error)
      if (allocated(error)) return
      call check(error, result%formation_resolution%available, "H2+ at 16 bohr was not resolved")
      if (allocated(error)) return
      associate (rows => result%formation_resolution%rows)
         call check(error, maxval(abs(rows(IEDA_ENERGY_COLUMN, :))), 0.0_dp, &
                    thr=NEARLY_ZERO, more="H and H+ far apart have no energy to resolve")
         if (allocated(error)) return
         call check(error, maxval(abs(sum(rows, dim=2))), 0.0_dp, thr=NEARLY_ZERO, &
                    more="nor a kinetic or potential energy of formation")
         if (allocated(error)) return
         call check(error, rows(IEDA_KINETIC_COLUMN, IEDA_ROW_ORBITAL), -BASIS_RESIDUE, &
                    thr=RESIDUE_TOL, more="what the two 1s orbitals differ by")
         if (allocated(error)) return
         call check(error, rows(IEDA_KINETIC_COLUMN, IEDA_ROW_INTERFERENCE), BASIS_RESIDUE, &
                    thr=RESIDUE_TOL, more="the same in the interference")
      end associate
   end subroutine one_electron_bond_far

   subroutine one_electron_bond_on_casscf(error)
      !! The CASSCF of one electron is its restricted Hartree-Fock
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result

      call split_settings(.true., settings)
      settings%bonding_atom_charges = [0, 1]
      call molecule([1, 1], H2P, 1, 2, fragment)
      call run(settings, fragment, result, error)
      if (allocated(error)) return
      call check_table(result%formation_resolution, H2P_E_PSI, H2P_E_ZERO, 0.75_dp, H2P_ROWS, &
                       "H2+ CASSCF", error)
   end subroutine one_electron_bond_on_casscf

   subroutine doublet_on_rohf(error)
      !! CH3, whose carbon the rows and the three atomic steps are held for
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result
      real(dp) :: steps(4, IEDA_N_STEPS)
      integer :: k

      call split_settings(.false., settings)
      call molecule([6, 1, 1, 1], CH3, 0, 2, fragment)
      call run(settings, fragment, result, error)
      if (allocated(error)) return
      call check(error, result%energy%scf, CH3_E_SCF, thr=TOL_ENERGY, more="CH3 ROHF energy")
      if (allocated(error)) return
      call check_table(result%formation_resolution, CH3_E_PSI, CH3_E_ZERO, 0.75_dp, CH3_ROWS, &
                       "CH3", error)
      if (allocated(error)) return
      do k = 1, IEDA_N_STEPS
         associate (parts => result%formation_resolution%atom_steps(:, :, k, 1))
            steps(:, k) = [sum(parts), sum(parts(IEDA_KINETIC, :)), &
                           sum(parts(IEDA_NUCLEAR, :)), sum(parts(IEDA_REPULSION, :))]
         end associate
      end do
      call check(error, maxval(abs(steps - CH3_C_STEPS)), 0.0_dp, thr=TOL_ROWS, &
                 more="the three steps of CH3's carbon")
   end subroutine doublet_on_rohf

   subroutine triplet_by_both_ci_routes(error)
      !! NH, the CI carried into the quasi-atomic basis and solved in it
      !!
      !! The two spins have different string counts, so the first route needs
      !! a rotation for each.
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result

      call split_settings(.false., settings)
      call molecule([7, 1], NH, 0, 3, fragment)
      call run(settings, fragment, result, error)
      if (allocated(error)) return
      call check_table(result%formation_resolution, NH_E_PSI, NH_E_ZERO, 2.0_dp, NH_ROWS, &
                       "NH", error)
      if (allocated(error)) return
      settings%bonding_no_sharing_ci = "resolve"
      call run(settings, fragment, result, error)
      if (allocated(error)) return
      call check_table(result%formation_resolution, NH_E_PSI, NH_E_ZERO, 2.0_dp, NH_ROWS, &
                       "NH by resolve", error)
   end subroutine triplet_by_both_ci_routes

   subroutine doublet_on_casscf(error)
      !! OH, an odd electron count on the calculation's own wave function
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result

      call split_settings(.true., settings)
      call molecule([8, 1], OH, 0, 2, fragment)
      call run(settings, fragment, result, error)
      if (allocated(error)) return
      call check(error, result%energy%scf, OH_E_PSI, thr=TOL_ENERGY, more="OH CASSCF energy")
      if (allocated(error)) return
      call check_table(result%formation_resolution, OH_E_PSI, OH_E_ZERO, 0.75_dp, OH_ROWS, &
                       "OH CASSCF", error)
   end subroutine doublet_on_casscf

   subroutine triplet_on_casscf(error)
      !! O2 with a full valence space, which used to be solved as a singlet
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result

      call split_settings(.true., settings)
      call molecule([8, 8], O2, 0, 3, fragment)
      call run(settings, fragment, result, error)
      if (allocated(error)) return
      call check(error, result%energy%scf, O2_E_PSI, thr=TOL_ENERGY, more="O2 CASSCF energy")
      if (allocated(error)) return
      call check_table(result%formation_resolution, O2_E_PSI, O2_E_ZERO, 2.0_dp, O2_ROWS, &
                       "O2 CASSCF", error)
   end subroutine triplet_on_casscf

   subroutine triplet_in_ormas(error)
      !! O2 again, the full valence space given as a partition into one subspace
      !!
      !! The same wave function by the restricted code: its CI vector is flat,
      !! has six alpha electrons and four beta ones, and is rotated, projected
      !! and contracted without the rectangle.
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result

      call split_settings(.true., settings)
      settings%bonding_restrict_localization = .true.
      settings%mcscf%ormas_subspaces = [1]
      settings%mcscf%ormas_min_electrons = [12]
      settings%mcscf%ormas_max_electrons = [12]
      call molecule([8, 8], O2, 0, 3, fragment)
      call run(settings, fragment, result, error)
      if (allocated(error)) return
      call check(error, result%energy%scf, O2_E_PSI, thr=TOL_ENERGY, more="O2 ORMAS energy")
      if (allocated(error)) return
      call check_table(result%formation_resolution, O2_E_PSI, O2_E_ZERO, 2.0_dp, O2_ROWS, &
                       "O2 in one subspace", error)
   end subroutine triplet_in_ormas

   subroutine open_determinant_energy(error)
      !! The atom and atom-pair tables of a restricted open shell sum to its energy
      !!
      !! They are contracted from `dm1 dm1 - dm1 dm1/2`, which pairs every
      !! electron with one of the other spin. O2 has two orbitals for which
      !! that is wrong and CH3 one.
      type(error_type), allocatable, intent(out) :: error

      call one_molecule([8, 8], O2, 3)
      if (allocated(error)) return
      call one_molecule([6, 1, 1, 1], CH3, 2)

   contains

      subroutine one_molecule(atomic_numbers, coordinates, multiplicity)
         !! `energy_decomposition` on one molecule against its SCF energy
         integer, intent(in) :: atomic_numbers(:), multiplicity
         real(dp), intent(in) :: coordinates(:, :)

         type(cuest_scf_settings_t) :: settings
         type(physical_fragment_t) :: fragment
         type(calculation_result_t) :: result

         call split_settings(.false., settings)
         settings%bonding_adaptation_split = .false.
         settings%bonding_energy = .true.
         call molecule(atomic_numbers, coordinates, 0, multiplicity, fragment)
         call run(settings, fragment, result, error)
         if (allocated(error)) return
         call check(error, result%has_ieda, "the open shell was not decomposed")
         if (allocated(error)) return
         call check(error, sum(result%ieda_atom) + 0.5_dp*sum(result%ieda_pair), &
                    result%energy%scf, thr=TOL_ENERGY, &
                    more="the atoms and pairs of an open-shell determinant")
      end subroutine one_molecule
   end subroutine open_determinant_energy

   subroutine doublet_casci_energy(error)
      !! An active space given by counts, on orbitals PySCF orders the same way
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result

      settings%basis_set = "6-31g"
      settings%energy_tol = 1.0e-11_dp
      settings%max_iter = 200
      settings%mcscf%optimize_orbitals = .false.
      settings%mcscf%n_active_electrons = 7
      settings%mcscf%n_active_orbitals = 6
      call molecule([8, 1], OH, 0, 2, fragment)
      call run(settings, fragment, result, error)
      if (allocated(error)) return
      call check(error, result%energy%scf, OH_CASCI, thr=TOL_ENERGY, more="OH CASCI(7,6)")
      if (allocated(error)) return
      settings%mcscf%n_active_electrons = 3
      settings%mcscf%n_active_orbitals = 3
      call molecule([6, 1, 1, 1], CH3, 0, 2, fragment)
      call run(settings, fragment, result, error)
      if (allocated(error)) return
      call check(error, result%energy%scf, CH3_CASCI, thr=TOL_ENERGY, more="CH3 CASCI(3,3)")
   end subroutine doublet_casci_energy

   subroutine expect_refusal(settings, fragment, says, error, gradient)
      !! An error naming every word in `says`, and no energy computed first
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      character(len=*), intent(in) :: says(:)
      type(error_type), allocatable, intent(out) :: error
      logical, intent(in), optional :: gradient

      type(calculation_result_t) :: result
      integer :: i

      if (settings%mcscf%full_valence .or. settings%mcscf%n_active_orbitals > 0) then
         call run_czt_mcscf(settings, fragment, result, want_gradient=gradient)
      else
         call run_czt_hf(settings, fragment, result)
      end if
      call check(error, result%has_error .and. .not. result%has_energy, &
                 "this should be refused before any SCF: "//trim(says(1)))
      if (allocated(error)) return
      do i = 1, size(says)
         call check(error, index(result%error%get_message(), trim(says(i))) > 0, &
                    "the refusal does not say '"//trim(says(i))//"': "// &
                    result%error%get_message())
         if (allocated(error)) return
      end do
   end subroutine expect_refusal

   subroutine charges_have_to_be_said(error)
      !! A charged molecule names its ions, and only a bare nucleus is one
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment

      call split_settings(.false., settings)
      call molecule([1, 1], H2P, 1, 2, fragment)
      call expect_refusal(settings, fragment, [character(len=24) :: "atom_charges", &
                                               "a charge of 1"], error)
      if (allocated(error)) return
      settings%bonding_adaptation_split = .false.
      settings%bonding_no_sharing = .true.
      call expect_refusal(settings, fragment, [character(len=24) :: "no_sharing", &
                                               "atom_charges"], error)
      if (allocated(error)) return
      settings%bonding_atom_charges = [0, 0]
      call expect_refusal(settings, fragment, [character(len=24) :: "atom_charges", &
                                               "adds up to 0"], error)
      if (allocated(error)) return
      settings%bonding_atom_charges = [1]
      call expect_refusal(settings, fragment, [character(len=24) :: "atom_charges", &
                                               "1 entries for 2 atoms"], error)
      if (allocated(error)) return
      settings%bonding_atom_charges = [-1, 2]
      call expect_refusal(settings, fragment, [character(len=24) :: "atom_charges", &
                                               "Only a hydrogen"], error)
      if (allocated(error)) return

      ! OH+, whose charge the oxygen would have to carry.
      call molecule([8, 1], OH, 1, 3, fragment)
      settings%bonding_atom_charges = [1, 0]
      call expect_refusal(settings, fragment, [character(len=24) :: "atom_charges", &
                                               "no other free ion"], error)
      if (allocated(error)) return

      ! OH-, for which there are no charges to say.
      call molecule([8, 1], OH, -1, 1, fragment)
      deallocate (settings%bonding_atom_charges)
      call expect_refusal(settings, fragment, [character(len=24) :: "a charge of -1", &
                                               "is the bare proton"], error)
   end subroutine charges_have_to_be_said

   subroutine ion_without_free_atoms(error)
      !! `energy_decomposition` of an ion: a formation energy from its own free atoms
      !!
      !! H2+ less a hydrogen atom, -0.498232909 hartree in 6-31G, and a proton
      !! is bound by 0.0858. Measured against two hydrogen atoms it came out
      !! unbound by 0.4124, which is the electron that left. Which atom is the
      !! proton is not decided without `atom_charges`, and then there is no
      !! such number; the atoms and pairs are there either way.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: HYDROGEN = -0.498232909_dp
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result, unsaid

      call split_settings(.false., settings)
      settings%bonding_adaptation_split = .false.
      settings%bonding_energy = .true.
      settings%bonding_atom_charges = [0, 1]
      call molecule([1, 1], H2P, 1, 2, fragment)
      call run(settings, fragment, result, error)
      if (allocated(error)) return
      call check(error, allocated(result%ieda_free_atom), "the deck said which atom is the ion")
      if (allocated(error)) return
      call check(error, maxval(abs(result%ieda_free_atom - [HYDROGEN, 0.0_dp])), 0.0_dp, &
                 thr=TOL_ENERGY, more="a hydrogen atom and a bare nucleus")
      if (allocated(error)) return
      call check(error, result%ieda_formation, H2P_E_SCF - HYDROGEN, thr=TOL_ENERGY, &
                 more="the energy of formation of H2+")
      if (allocated(error)) return

      deallocate (settings%bonding_atom_charges)
      call run(settings, fragment, unsaid, error)
      if (allocated(error)) return
      call check(error, unsaid%has_ieda, "the atoms and pairs do not need the charges")
      if (allocated(error)) return
      call check(error,.not. allocated(unsaid%ieda_free_atom), &
                 "free atoms were chosen for an ion that named none")
      if (allocated(error)) return
      call check(error, maxval(abs(unsaid%ieda_atom - result%ieda_atom)), 0.0_dp, &
                 thr=TOL_EXACT, more="the atoms' energies moved with the charges")
      if (allocated(error)) return

      settings%bonding_atom_charges = [0, 0]
      call expect_refusal(settings, fragment, [character(len=24) :: "atom_charges", &
                                               "adds up to 0"], error)
   end subroutine ion_without_free_atoms

   subroutine two_sets_refused(error)
      !! An unrestricted reference, and open-shell Kohn-Sham orbitals
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment

      call split_settings(.false., settings)
      settings%restricted_open = .false.
      call molecule([8, 1], OH, 0, 2, fragment)
      call expect_refusal(settings, fragment, [character(len=24) :: "unrestricted", &
                                               "model.restricted_open"], error)
      if (allocated(error)) return
      settings%restricted_open = .true.
      settings%functional = "pbe"
      call expect_refusal(settings, fragment, [character(len=24) :: "Kohn-Sham", &
                                               "bonding_analysis"], error)
   end subroutine two_sets_refused

   subroutine odd_electron_mcscf_refusals(error)
      !! What a multiconfigurational doublet is not implemented with
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment

      call split_settings(.true., settings)
      settings%bonding_analysis = "none"
      settings%bonding_adaptation_split = .false.
      call molecule([8, 1], OH, 0, 2, fragment)
      call expect_refusal(settings, fragment, [character(len=24) :: "odd number", &
                                               "nuclear gradient"], error, gradient=.true.)
      if (allocated(error)) return
      settings%mcscf%use_pt2 = .true.
      call expect_refusal(settings, fragment, [character(len=24) :: "odd number", &
                                               "nevpt2"], error)
      if (allocated(error)) return
      settings%mcscf%use_pt2 = .false.
      settings%mcscf%ormas_subspaces = [1]
      settings%mcscf%ormas_min_electrons = [7]
      settings%mcscf%ormas_max_electrons = [7]
      call expect_refusal(settings, fragment, [character(len=24) :: "odd number", &
                                               "keywords.mcscf.ormas"], error)
      if (allocated(error)) return

      ! The lone pairs are looked for in a closed shell, odd count or even.
      deallocate (settings%mcscf%ormas_subspaces)
      settings%mcscf%ormas_lone_pair_holes = 0
      call molecule([8, 8], O2, 0, 3, fragment)
      call expect_refusal(settings, fragment, [character(len=24) :: "lone_pair_holes", &
                                               "molecular_multiplicity 3"], error)
   end subroutine odd_electron_mcscf_refusals

end module test_mqc_open_shell_bonding

program tester_open_shell_bonding
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_open_shell_bonding, only: collect_mqc_open_shell_bonding_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [ &
                new_testsuite("mqc_open_shell_bonding", collect_mqc_open_shell_bonding_tests) &
                ]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, '(i0, 1x, a)') stat, "test(s) failed!"
      error stop
   end if
end program tester_open_shell_bonding
