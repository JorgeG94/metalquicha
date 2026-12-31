!! The resolution of the energy of formation, and the orbitals it is built on
module test_mqc_ieda_formation
   !! Section 5 of Del Angel Cruz, Gordon and Ruedenberg, J. Am. Chem. Soc. 147,
   !! 42262 (2025): the molecule-adapted atomic orbitals, the three
   !! intra-atomic steps from a free atom to a quasi-atom, and the seven-row
   !! table they and the sharing terms make.
   !!
   !! No other program here computes these, so there are three kinds of test
   !! and each covers what the others cannot.
   !!
   !! **Identities.** The rows sum to the energy of formation, the first four
   !! to `E(Psi0)` less the free atoms, each atom's three steps to its
   !! quasi-atom less its free atom, kinetic and potential to the energy, the
   !! shells to the step. `resolve_formation` refuses to return when the ones
   !! it can see fail, so these mostly restate its guards from outside -- which
   !! is still worth doing, because a guard that was deleted fails nothing.
   !!
   !! **A reference.** `tools/cpu_validation/ieda_formation_reference.py`
   !! rebuilds every number from PySCF integrals: its own valence-virtual and
   !! quasi-atomic orbitals, its own CI and projection, the resolution by masks
   !! rather than loops, and the free atoms. It does not orient the orbitals
   !! and this code does, which is the test that nothing here depends on the
   !! orientation. The numbers pinned below are that script's, hartree.
   !!
   !! **Limits and hand cases.** Two hydrogen atoms forty bohr apart have
   !! nothing to resolve. A rotation is recovered exactly from an overlap that
   !! is that rotation times a positive definite matrix. One atom's energy is
   !! added up by hand from numbers small enough to follow.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use pic_logger, only: logger => global_logger, warning_level
   use mqc_error, only: error_t
   use mqc_aambs, only: aambs_dimensions, aambs_dimensions_t
   use mqc_czt_integrals, only: czt_molecule_t, build_czt_molecule, mixed_basis_overlap
   use mqc_czt_rhf, only: rhf_result_t, run_czt_rhf, SCF_GUESS_CORE
   use mqc_czt_quao, only: build_aambs_molecule, mo_aambs_overlap, &
                           valence_virtual_orbitals, vvo_result_t, aambs_atom_ranges, &
                           quasi_atomic_orbitals, quao_result_t, &
                           orient_quasi_atomic_orbitals
   use mqc_czt_bonding, only: run_quao_analysis, valence_wavefunction_t
   use mqc_czt_avas, only: avas_result_t, valence_select, lone_pair_partition, &
                           partition_windows_t
   use mqc_czt_casci, only: casci_result_t, run_czt_ormas_ci
   use mqc_czt_mcscf, only: natural_orbitals
   use mqc_ci_transform, only: scatter_restricted_ci
   use mqc_czt_bridge, only: run_czt_hf, run_czt_mcscf
   use mqc_cuest_iface, only: cuest_scf_settings_t
   use mqc_physical_fragment, only: physical_fragment_t, to_bohr
   use mqc_result_types, only: calculation_result_t
   use mqc_czt_free_atom, only: free_atom_t, free_atom_provider_t, uhf_free_atom_t, &
                                minimal_shells, ground_term_multiplicity, &
                                lowest_unrestricted_atom, atom_search_t, &
                                FREE_ATOM_LAST_VERIFIED
   use mqc_czt_mcscf_free_atom, only: mcscf_free_atom_t, check_mcscf_free_atoms
   use mqc_czt_angular_form, only: cartesian_form
   use mqc_elements, only: element_number_to_symbol
   use mqc_czt_ieda_formation, only: adapted_atomic_orbitals, free_atom_hybrids, &
                                     intra_atomic_parts, resolve_state, state_energy, &
                                     state_resolution_t, quao_operators_t
   use mqc_czt_core_space, only: core_shells_t, projected_orbitals_t, core_trial_t, &
                                 core_departure_t, check_core_space, CORE_FROM_DENSITY, &
                                 CORE_FROM_VALENCE_SHELL, CORE_FROM_ACTIVE_SPACE
   use mqc_ieda_formation_types, only: ieda_formation_t, IEDA_N_ROWS, IEDA_N_STEPS, &
                                       IEDA_N_PARTS, IEDA_N_SHELLS, IEDA_N_COLUMNS, &
                                       IEDA_ROW_PROMOTION, IEDA_ROW_ORBITAL, &
                                       IEDA_ROW_EXCLUSION, IEDA_ROW_COULOMB, &
                                       IEDA_ROW_SHARING_COULOMB, &
                                       IEDA_ROW_INTERFERENCE, IEDA_KINETIC, &
                                       IEDA_NUCLEAR, IEDA_REPULSION, IEDA_VALENCE, &
                                       IEDA_CORE_VALENCE, IEDA_CORE, &
                                       IEDA_ENERGY_COLUMN, IEDA_KINETIC_COLUMN, &
                                       IEDA_POTENTIAL_COLUMN
   implicit none
   private

   public :: collect_mqc_ieda_formation_tests

   real(dp), parameter :: TOL_IDENTITY = 1.0e-9_dp
      !! Hartree. What a regrouping may lose to rounding.
   real(dp), parameter :: TOL_REFERENCE = 1.0e-6_dp
      !! Hartree. Against the independent reference: two SCFs, two CIs and
      !! the free atoms, each converged on its own.
   real(dp), parameter :: TOL_EXACT = 1.0e-12_dp

   integer, parameter :: H2_Z(2) = [1, 1]
   character(len=2), parameter :: H2_SYM(2) = ["H ", "H "]
   real(dp), parameter :: H2(3, 2) = reshape([ &
                                             0.0_dp, 0.0_dp, 0.0_dp, &
                                             0.0_dp, 0.0_dp, 1.4_dp], [3, 2])
   real(dp), parameter :: H2_FAR(3, 2) = reshape([ &
                                                 0.0_dp, 0.0_dp, 0.0_dp, &
                                                 0.0_dp, 0.0_dp, 40.0_dp], [3, 2])

   integer, parameter :: WATER_Z(3) = [8, 1, 1]
   character(len=2), parameter :: WATER_SYM(3) = ["O ", "H ", "H "]
   real(dp), parameter :: WATER(3, 3) = reshape([ &
                                                0.0_dp, 0.0_dp, 0.0_dp, &
                                                0.0_dp, 1.43_dp, 1.11_dp, &
                                                0.0_dp, -1.43_dp, 1.11_dp], [3, 3])

   !! `ieda_formation_reference.py --lone-pair-holes=0 water_631g`
   real(dp), parameter :: WATER_CLOSED_ROWS(IEDA_N_COLUMNS, IEDA_N_ROWS) = reshape([ &
                                                               0.296381177694_dp, -0.221039629731_dp, 0.517420807425_dp, &
                                                               0.316320800633_dp, -0.397072568579_dp, 0.713393369213_dp, &
                                                               0.711531797626_dp, 2.341357410876_dp, -1.629825613250_dp, &
                                                                0.016130323794_dp, 0.000000000000_dp, 0.016130323794_dp, &
                                                               0.535427843583_dp, 1.658277397932_dp, -1.122849554348_dp, &
                                                              -0.507348070836_dp, 0.000000000000_dp, -0.507348070836_dp, &
                                                             -1.614413725770_dp, -3.116576819287_dp, 1.502163093517_dp], &
                                                                                   [IEDA_N_COLUMNS, IEDA_N_ROWS])
   real(dp), parameter :: WATER_CLOSED_E_PSI = -76.022745574970_dp
   real(dp), parameter :: WATER_CLOSED_E_ZERO = -74.436411621948_dp
   !! `ieda_formation_reference.py --lone-pair-holes=1 water_631g`
   real(dp), parameter :: WATER_HOLE_ROWS(IEDA_N_COLUMNS, IEDA_N_ROWS) = reshape([ &
                                                               0.280592003587_dp, -0.208269215684_dp, 0.488861219271_dp, &
                                                               0.316633322616_dp, -0.391268780815_dp, 0.707902103431_dp, &
                                                               0.714729668737_dp, 2.358010534632_dp, -1.643280865895_dp, &
                                                                0.015805266383_dp, 0.000000000000_dp, 0.015805266383_dp, &
                                                               0.540566010870_dp, 1.627601807856_dp, -1.087035796986_dp, &
                                                              -0.503906125999_dp, 0.000000000000_dp, -0.503906125999_dp, &
                                                             -1.611857616938_dp, -3.108644081213_dp, 1.496786464276_dp], &
                                                                                 [IEDA_N_COLUMNS, IEDA_N_ROWS])
   real(dp), parameter :: WATER_HOLE_E_ZERO = -74.449015452595_dp

   !! NH2F, whose lone pairs localize along a soft direction
   integer, parameter :: NH2F_Z(4) = [7, 9, 1, 1]
   real(dp), parameter :: NH2F_ANGSTROM(3, 4) = reshape([ &
                                                        0.0_dp, 0.0_dp, 0.0_dp, &
                                                        0.0_dp, 0.0_dp, 1.43_dp, &
                                                        0.80_dp, -0.45_dp, -0.35_dp, &
                                                        -0.80_dp, -0.45_dp, -0.35_dp], [3, 4])
   !! `ieda_formation_reference.py --lone-pair-holes=0 nh2f_631g`
   real(dp), parameter :: NH2F_ROWS(IEDA_N_COLUMNS, IEDA_N_ROWS) = reshape([ &
                                                               0.477692288410_dp, -0.317585007171_dp, 0.795277295581_dp, &
                                                                0.466363338578_dp, 0.064902529169_dp, 0.401460809409_dp, &
                                                               1.213922131993_dp, 3.666687129036_dp, -2.452764997043_dp, &
                                                              -0.188317910216_dp, 0.000000000000_dp, -0.188317910216_dp, &
                                                               0.838628393976_dp, 1.390707128401_dp, -0.552078734425_dp, &
                                                              -0.588502361956_dp, 0.000000000000_dp, -0.588502361956_dp, &
                                                             -2.449154569699_dp, -4.558429306231_dp, 2.109274736532_dp], &
                                                                           [IEDA_N_COLUMNS, IEDA_N_ROWS])
   real(dp), parameter :: NH2F_E_PSI = -154.971701736779_dp
   real(dp), parameter :: NH2F_E_ZERO = -152.772673199100_dp

   !! Methane, the hydrogens tetrahedral at 2.05 bohr
   integer, parameter :: METHANE_Z(5) = [6, 1, 1, 1, 1]
   character(len=2), parameter :: METHANE_SYM(5) = ["C ", "H ", "H ", "H ", "H "]
   real(dp), parameter :: TET = 2.05_dp/sqrt(3.0_dp)
   real(dp), parameter :: METHANE(3, 5) = reshape([ &
                                                  0.0_dp, 0.0_dp, 0.0_dp, &
                                                  TET, TET, TET, &
                                                  TET, -TET, -TET, &
                                                  -TET, TET, -TET, &
                                                  -TET, -TET, TET], [3, 5])

   !! `ieda_formation_reference.py methane_sto3g`
   real(dp), parameter :: METHANE_ROWS(IEDA_N_COLUMNS, IEDA_N_ROWS) = reshape([ &
                                                               0.279197787009_dp, -0.340362912244_dp, 0.619560699254_dp, &
                                                               0.411942480563_dp, -0.386348887520_dp, 0.798291368083_dp, &
                                                               1.647969187262_dp, 4.070171065352_dp, -2.422201878090_dp, &
                                                              -0.111697209744_dp, 0.000000000000_dp, -0.111697209744_dp, &
                                                                1.377524044046_dp, 0.341785537402_dp, 1.035738506643_dp, &
                                                              -0.870902678194_dp, 0.000000000000_dp, -0.870902678194_dp, &
                                                             -3.474280349180_dp, -5.085825711517_dp, 1.611545362337_dp], &
                                                                              [IEDA_N_COLUMNS, IEDA_N_ROWS])
   real(dp), parameter :: METHANE_E_PSI = -39.804966686352_dp
   real(dp), parameter :: METHANE_E_ZERO = -36.837307703024_dp
   real(dp), parameter :: C_FREE_STO3G = -37.198392546600_dp
   !! (E, T, V_ne, V_ee) of carbon's promotion, orbital modification and exclusion
   real(dp), parameter :: METHANE_C_STEPS(4, IEDA_N_STEPS) = reshape([ &
                                           0.279197787009_dp, -0.340362912244_dp, 0.644687447619_dp, -0.025126748366_dp, &
                                          -0.036761828103_dp, -0.660314301414_dp, 1.106784747334_dp, -0.483232274023_dp, &
                                           0.804536685819_dp, 2.565089973450_dp, -3.241663384049_dp, 1.481110096419_dp], &
                                                                     [4, IEDA_N_STEPS])

   !! `ieda_formation_reference.py h2_631g`: (E, T, V) of the seven rows
   real(dp), parameter :: H2_ROWS(IEDA_N_COLUMNS, IEDA_N_ROWS) = reshape([ &
                                                                0.000000000000_dp, 0.000000000000_dp, 0.000000000000_dp, &
                                                               0.029781860440_dp, 0.263862436396_dp, -0.234080575956_dp, &
                                                               0.265788241581_dp, 0.475600032870_dp, -0.209811791290_dp, &
                                                                0.073687731956_dp, 0.000000000000_dp, 0.073687731956_dp, &
                                                                0.293648809407_dp, 0.000000000000_dp, 0.293648809407_dp, &
                                                              -0.185219051538_dp, 0.000000000000_dp, -0.185219051538_dp, &
                                                            -0.626282158376_dp, -0.617548068042_dp, -0.008734090334_dp], &
                                                                         [IEDA_N_COLUMNS, IEDA_N_ROWS])
   real(dp), parameter :: H2_E_PSI = -1.145060384932_dp
   real(dp), parameter :: H2_E_ZERO = -0.627207984424_dp
   real(dp), parameter :: H2_WEIGHT = 0.6157840123_dp
   real(dp), parameter :: H_FREE_631G = -0.498232909201_dp

   !! `ieda_formation_reference.py water_631g`
   real(dp), parameter :: WATER_ROWS(IEDA_N_COLUMNS, IEDA_N_ROWS) = reshape([ &
                                                               0.338612087056_dp, -0.257220122520_dp, 0.595832209577_dp, &
                                                               0.316006349064_dp, -0.410364038018_dp, 0.726370387082_dp, &
                                                               0.735952494915_dp, 2.345010002707_dp, -1.609057507792_dp, &
                                                                0.002638153266_dp, 0.000000000000_dp, 0.002638153266_dp, &
                                                               0.545527140087_dp, 1.636158563144_dp, -1.090631423057_dp, &
                                                              -0.494412666431_dp, 0.000000000000_dp, -0.494412666431_dp, &
                                                             -1.694162655848_dp, -3.041317862141_dp, 1.347155206293_dp], &
                                                                            [IEDA_N_COLUMNS, IEDA_N_ROWS])
   !! KF at 4.1 bohr, potassium at the origin
   integer, parameter :: KF_Z(2) = [19, 9]
   character(len=2), parameter :: KF_SYM(2) = ["K ", "F "]
   real(dp), parameter :: KF(3, 2) = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                                              0.0_dp, 0.0_dp, 4.1_dp], [3, 2])
   !! `ieda_formation_reference.py kf_def2svp`
   real(dp), parameter :: KF_ROWS(IEDA_N_COLUMNS, IEDA_N_ROWS) = reshape([ &
                                                               0.698382197367_dp, -0.891837210234_dp, 1.590219407601_dp, &
                                                               1.021095808023_dp, -2.585969604223_dp, 3.607065412247_dp, &
                                                              -0.002238786335_dp, 0.043061679485_dp, -0.045300465819_dp, &
                                                              -0.834563214802_dp, 0.000000000000_dp, -0.834563214802_dp, &
                                                              -0.658897230938_dp, 3.546345439451_dp, -4.205242670389_dp, &
                                                              -0.266913087802_dp, 0.000000000000_dp, -0.266913087802_dp, &
                                                             -0.058606717519_dp, -0.082539638687_dp, 0.023932921168_dp], &
                                                                         [IEDA_N_COLUMNS, IEDA_N_ROWS])
   real(dp), parameter :: KF_E_PSI = -698.463226636266_dp
   real(dp), parameter :: KF_E_ZERO = -697.478809600006_dp
   real(dp), parameter :: K_FREE_DEF2SVP = -599.077434403648_dp
   real(dp), parameter :: F_FREE_DEF2SVP = -99.284051200613_dp

   ! The reference script's C2 at 1.243 Angstrom in def2-SVP: (E, T, V) by row
   real(dp), parameter :: C2_ROWS(IEDA_N_COLUMNS, IEDA_N_ROWS) = reshape([ &
                                                               0.414431207872_dp, -0.676159194472_dp, 1.090590402344_dp, &
                                                               0.632453935152_dp, 1.343222560434_dp, -0.710768625282_dp, &
                                                               0.750935245510_dp, 2.714821433847_dp, -1.963886188336_dp, &
                                                              -0.180593741216_dp, 0.000000000000_dp, -0.180593741216_dp, &
                                                               0.545277001506_dp, -0.030697168074_dp, 0.575974169580_dp, &
                                                              -0.358510051202_dp, 0.000000000000_dp, -0.358510051202_dp, &
                                -2.054944500060_dp, -3.510459907767_dp, 1.455515407707_dp], [IEDA_N_COLUMNS, IEDA_N_ROWS])
   real(dp), parameter :: C2_E_PSI = -75.541410625129_dp
   real(dp), parameter :: C2_E_SCF = -75.309243553478_dp

   ! The reference script's O2 at 1.2075 Angstrom, given as a singlet, in def2-SVP: (E, T, V) by row
   real(dp), parameter :: O2_ROWS(IEDA_N_COLUMNS, IEDA_N_ROWS) = reshape([ &
                                                               0.342677884807_dp, -0.317913957266_dp, 0.660591842073_dp, &
                                                               0.405605340407_dp, 0.893535100945_dp, -0.487929760538_dp, &
                                                               0.754875092908_dp, 2.870387536779_dp, -2.115512443872_dp, &
                                                              -0.242873705137_dp, 0.000000000000_dp, -0.242873705137_dp, &
                                                               0.527687466339_dp, -0.084401858240_dp, 0.612089324578_dp, &
                                                              -0.267951309348_dp, 0.000000000000_dp, -0.267951309348_dp, &
                                -1.612819328096_dp, -3.328642472499_dp, 1.715823144403_dp], [IEDA_N_COLUMNS, IEDA_N_ROWS])
   real(dp), parameter :: O2_E_PSI = -149.533000405665_dp
   real(dp), parameter :: O2_E_SCF = -149.405049327767_dp

   !! `free_atom_reference.py`: chromium, cobalt and beryllium in def2-SVP
   real(dp), parameter :: CR_REFERENCE = -1043.1970719703_dp
   real(dp), parameter :: CO_REFERENCE = -1381.2110333757_dp
   real(dp), parameter :: BE_REFERENCE = -14.5543312064_dp

   !! `ieda_formation_reference.py`, water as above in def2-SVP with the
   !! multiconfigurational free atoms, in spherical and in Cartesian functions
   real(dp), parameter :: WATER_MC_ROWS_SPH(IEDA_N_COLUMNS, IEDA_N_ROWS) = reshape([ &
                                                               0.352115090707_dp, -0.449350354477_dp, 0.801465445184_dp, &
                                                               0.299588845626_dp, -0.523599243558_dp, 0.823188089184_dp, &
                                                               0.781508344361_dp, 2.528318013098_dp, -1.746809668738_dp, &
                                                              -0.067575078755_dp, 0.000000000000_dp, -0.067575078755_dp, &
                                                               0.551359974018_dp, 1.756231325779_dp, -1.204871351761_dp, &
                                                              -0.508585791160_dp, 0.000000000000_dp, -0.508585791160_dp, &
                                                             -1.697195998284_dp, -3.263768410774_dp, 1.566572412490_dp], &
                                                                                   [IEDA_N_COLUMNS, IEDA_N_ROWS])
   real(dp), parameter :: WATER_MC_STEPS_SPH(4, IEDA_N_STEPS) = reshape([ &
                                            0.352115090707_dp, -0.449350354477_dp, 0.771343757817_dp, 0.030121687367_dp, &
                                           0.036897419176_dp, -1.025940695185_dp, 1.857893941130_dp, -0.795055826769_dp, &
                                           0.267883108021_dp, 1.959576386023_dp, -2.608294965519_dp, 0.916601687517_dp], &
                                                                        [4, IEDA_N_STEPS])
   real(dp), parameter :: WATER_MC_SHELLS_SPH(IEDA_N_SHELLS, IEDA_N_STEPS) = reshape([ &
                                                                0.168321890311_dp, 0.183793200396_dp, 0.000000000000_dp, &
                                                               -0.010980338106_dp, 0.047406692064_dp, 0.000471065218_dp, &
                                                             0.417565017216_dp, -0.149681909195_dp, -0.000000000000_dp], &
                                                                                     [IEDA_N_SHELLS, IEDA_N_STEPS])
   real(dp), parameter :: O_MC_SPH = -74.713746016249_dp
   real(dp), parameter :: WATER_MC_ROWS_CART(IEDA_N_COLUMNS, IEDA_N_ROWS) = reshape([ &
                                                               0.352322688442_dp, -0.411083414634_dp, 0.763406103076_dp, &
                                                               0.300786241566_dp, -0.249653447565_dp, 0.550439689130_dp, &
                                                               0.781508344361_dp, 2.528318013098_dp, -1.746809668738_dp, &
                                                              -0.067575078755_dp, 0.000000000000_dp, -0.067575078755_dp, &
                                                               0.551359974018_dp, 1.756231325779_dp, -1.204871351761_dp, &
                                                              -0.508585791160_dp, 0.000000000000_dp, -0.508585791160_dp, &
                                                             -1.697195998284_dp, -3.263768410774_dp, 1.566572412490_dp], &
                                                                                    [IEDA_N_COLUMNS, IEDA_N_ROWS])
   real(dp), parameter :: WATER_MC_STEPS_CART(4, IEDA_N_STEPS) = reshape([ &
                                            0.352322688442_dp, -0.411083414634_dp, 0.727486338459_dp, 0.035919764616_dp, &
                                           0.038094815116_dp, -0.751994899192_dp, 1.574219492558_dp, -0.784129778251_dp, &
                                           0.267883108021_dp, 1.959576386023_dp, -2.608294965519_dp, 0.916601687517_dp], &
                                                                         [4, IEDA_N_STEPS])
   real(dp), parameter :: WATER_MC_SHELLS_CART(IEDA_N_SHELLS, IEDA_N_STEPS) = reshape([ &
                                                                0.174490515521_dp, 0.177832172921_dp, 0.000000000000_dp, &
                                                               0.005328357563_dp, 0.032999105699_dp, -0.000232648146_dp, &
                                                             0.417565017216_dp, -0.149681909195_dp, -0.000000000000_dp], &
                                                                                      [IEDA_N_SHELLS, IEDA_N_STEPS])
   real(dp), parameter :: O_MC_CART = -74.715151009923_dp

   real(dp), parameter :: WATER_E_PSI = -76.026614811808_dp
   real(dp), parameter :: WATER_E_ZERO = -74.383566629617_dp
   real(dp), parameter :: O_FREE_631G = -74.780309895517_dp
   !! (E, T, V_ne, V_ee) of oxygen's promotion, orbital modification and
   !! exclusion, then of a hydrogen's
   real(dp), parameter :: WATER_O_STEPS(4, IEDA_N_STEPS) = reshape([ &
                                            0.338612087056_dp, -0.257220122520_dp, 0.558163308436_dp, 0.037668901141_dp, &
                                           0.046319737817_dp, -0.939766465715_dp, 1.765509751474_dp, -0.779423547942_dp, &
                                           0.260026402385_dp, 1.799152837334_dp, -2.470694539126_dp, 0.931568104177_dp], &
                                                                   [4, IEDA_N_STEPS])
   real(dp), parameter :: WATER_H_STEPS(4, IEDA_N_STEPS) = reshape([ &
                                             0.000000000000_dp, 0.000000000000_dp, 0.000000000000_dp, 0.000000000000_dp, &
                                            0.134843305624_dp, 0.264701213848_dp, -0.129857908225_dp, 0.000000000000_dp, &
                                           0.237963046264_dp, 0.272928582685_dp, -0.034965536421_dp, 0.000000000000_dp], &
                                                                   [4, IEDA_N_STEPS])
   !! Oxygen's three steps by shell: the energy in (valence, core-valence, core)
   real(dp), parameter :: WATER_O_SHELLS(IEDA_N_SHELLS, IEDA_N_STEPS) = reshape([ &
                                                               0.202951241916_dp, 0.135891596264_dp, -0.000230751124_dp, &
                                                                0.007623090384_dp, 0.038087667389_dp, 0.000608980044_dp, &
                                                              0.374957711979_dp, -0.114931309594_dp, 0.000000000000_dp], &
                                                                                [IEDA_N_SHELLS, IEDA_N_STEPS])

   !! `validation/inputs/sample_inputs/w1.xyz`, Angstrom, and its rows in 6-31G
   !! on the full valence CASSCF: `ieda_formation_reference.formation` with
   !! `casscf=True`, the numbers the validation suite pins for that deck
   real(dp), parameter :: W1_ANGSTROM(3, 3) = reshape([ &
                                                      0.0_dp, 0.00000000009155_dp, 0.10077199490609_dp, &
                                                      0.0_dp, 0.77250895271063_dp, -0.46780199741728_dp, &
                                                      0.0_dp, -0.77250895280218_dp, -0.46780199748881_dp], [3, 3])
   real(dp), parameter :: W1_CASSCF_ROWS(IEDA_N_COLUMNS, IEDA_N_ROWS) = reshape([ &
                                                                     0.3525778717_dp, -0.2658404159_dp, 0.6184182876_dp, &
                                                                     0.4946705814_dp, 0.9917270764_dp, -0.4970564949_dp, &
                                                                     1.4970090223_dp, 3.4302300613_dp, -1.9332210390_dp, &
                                                                    -0.5574715722_dp, 0.0000000000_dp, -0.5574715722_dp, &
                                                                     0.4778859490_dp, 1.5476918783_dp, -1.0698059294_dp, &
                                                                    -0.3309947857_dp, 0.0000000000_dp, -0.3309947857_dp, &
                                      -2.1965797879_dp, -5.3042831701_dp, 3.1077033822_dp], [IEDA_N_COLUMNS, IEDA_N_ROWS])

   type, extends(free_atom_provider_t) :: shifted_free_atom_t
      !! The unrestricted free atom with its valence kinetic energy moved
      !!
      !! A second provider, to show the resolution takes whichever it is
      !! handed: every number that depends on the free atom's energy moves by
      !! the shift and nothing else moves at all.
      real(dp) :: shift = 0.0_dp
      type(uhf_free_atom_t) :: inner
   contains
      procedure :: solve => shifted_solve
      procedure :: describe => shifted_describe
   end type shifted_free_atom_t

contains

   subroutine collect_mqc_ieda_formation_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("one_atom_energy_by_hand", one_atom_energy_by_hand), &
                  new_unittest("resolution_adds_back_up", resolution_adds_back_up), &
                  new_unittest("resolution_files_terms_by_atom", resolution_files_terms_by_atom), &
                  new_unittest("hybrids_recover_a_rotation", hybrids_recover_a_rotation), &
                  new_unittest("hybrids_keep_core_and_valence_apart", &
                               hybrids_keep_core_and_valence_apart), &
                  new_unittest("hybrids_refuse_no_counterpart", hybrids_refuse_no_counterpart), &
                  new_unittest("adapted_orbitals_are_atomic", adapted_orbitals_are_atomic), &
                  new_unittest("adapted_orbitals_follow_a_rotation", &
                               adapted_orbitals_follow_a_rotation), &
                  new_unittest("adapted_orbitals_need_precursors", &
                               adapted_orbitals_need_precursors), &
                  new_unittest("free_atom_is_whole_shells", free_atom_is_whole_shells), &
                  new_unittest("free_atom_refuses_cartesian_d", free_atom_refuses_cartesian_d), &
                  new_unittest("free_atom_is_the_ground_state", free_atom_is_the_ground_state), &
                  new_unittest("free_atom_is_the_lowest_solution", &
                               free_atom_is_the_lowest_solution), &
                  new_unittest("free_atom_past_krypton_is_refused", &
                               free_atom_past_krypton_is_refused), &
                  new_unittest("free_atom_counts_shells_in_its_set", &
                               free_atom_counts_shells_in_its_set), &
                  new_unittest("cartesian_form_holds_the_spherical_one", &
                               cartesian_form_holds_the_spherical_one), &
                  new_unittest("mcscf_free_atom_is_the_papers", &
                               mcscf_free_atom_is_the_papers), &
                  new_unittest("mcscf_free_atom_tells_the_core_from_the_pair", &
                               mcscf_free_atom_tells_the_core_from_the_pair), &
                  new_unittest("water_matches_the_reference_on_mcscf_atoms", &
                               water_matches_the_reference_on_mcscf_atoms), &
                  new_unittest("mcscf_free_atom_refusals", mcscf_free_atom_refusals), &
                  new_unittest("mcscf_free_atom_refuses_an_empty_p_shell", &
                               mcscf_free_atom_refuses_an_empty_p_shell), &
                  new_unittest("casscf_orbitals_are_tightened_for_the_split", &
                               casscf_orbitals_are_tightened_for_the_split), &
                  new_unittest("split_runs_on_a_named_set", split_runs_on_a_named_set), &
                  new_unittest("methane_matches_the_reference", methane_matches_the_reference), &
                  new_unittest("hydrogen_matches_the_reference", hydrogen_matches_the_reference), &
                  new_unittest("water_matches_the_reference", water_matches_the_reference), &
                  new_unittest("potassium_fluoride_matches_the_reference", &
                               potassium_fluoride_matches_the_reference), &
                  new_unittest("core_is_chosen_by_projection_not_by_order", &
                               core_is_chosen_by_projection_not_by_order), &
                  new_unittest("mixed_core_and_valence_is_refused", &
                               mixed_core_and_valence_is_refused), &
                  new_unittest("water_identities_hold", water_identities_hold), &
                  new_unittest("far_atoms_leave_nothing", far_atoms_leave_nothing), &
                  new_unittest("provider_is_swappable", provider_is_swappable), &
                  new_unittest("refuses_a_charged_molecule", refuses_a_charged_molecule), &
                  new_unittest("bridge_refuses_the_split_before_the_scf", &
                               bridge_refuses_the_split_before_the_scf), &
                  new_unittest("bridge_refuses_the_resolution_by_environment", &
                               bridge_refuses_the_resolution_by_environment), &
                  new_unittest("bridge_refuses_a_set_that_cannot_take_the_molecule", &
                               bridge_refuses_a_set_that_cannot_take_the_molecule), &
                  new_unittest("bridge_refuses_an_open_shell_reference", &
                               bridge_refuses_an_open_shell_reference), &
                  new_unittest("open_shell_term_keeps_its_energy", &
                               open_shell_term_keeps_its_energy), &
                  new_unittest("unrestricted_closed_shell_is_analysed", &
                               unrestricted_closed_shell_is_analysed), &
                  new_unittest("lowest_singlet_is_resolved_in_c2", &
                               lowest_singlet_is_resolved_in_c2), &
                  new_unittest("oxygen_singlet_is_resolved", oxygen_singlet_is_resolved), &
                  new_unittest("mcscf_bridge_refuses_before_its_reference", &
                               mcscf_bridge_refuses_before_its_reference), &
                  new_unittest("restricted_wave_function_stays_in_its_space", &
                               restricted_wave_function_stays_in_its_space), &
                  new_unittest("restricted_water_matches_the_reference", &
                               restricted_water_matches_the_reference), &
                  new_unittest("optimised_restricted_space_is_inherited", &
                               optimised_restricted_space_is_inherited), &
                  new_unittest("core_turned_into_a_closed_lone_pair_is_refused", &
                               core_turned_into_a_closed_lone_pair_is_refused), &
                  new_unittest("core_is_judged_direction_by_direction", &
                               core_is_judged_direction_by_direction), &
                  new_unittest("core_refusal_names_what_works", &
                               core_refusal_names_what_works), &
                  new_unittest("lone_pairs_the_wave_function_leaves_open_are_chosen", &
                               lone_pairs_the_wave_function_leaves_open_are_chosen), &
                  new_unittest("windows_that_took_nothing_confine_nothing", &
                               windows_that_took_nothing_confine_nothing), &
                  new_unittest("lone_pair_between_equal_atoms_is_refused", &
                               lone_pair_between_equal_atoms_is_refused), &
                  new_unittest("semicore_does_not_cover_for_a_core_orbital", &
                               semicore_does_not_cover_for_a_core_orbital), &
                  new_unittest("core_function_lost_a_little_everywhere_is_refused", &
                               core_function_lost_a_little_everywhere_is_refused), &
                  new_unittest("subspaces_across_the_atoms_are_refused", &
                               subspaces_across_the_atoms_are_refused), &
                  new_unittest("windows_are_judged_alike_at_every_convergence", &
                               windows_are_judged_alike_at_every_convergence), &
                  new_unittest("windows_that_exclude_nothing_confine_nothing", &
                               windows_that_exclude_nothing_confine_nothing), &
                  new_unittest("core_lost_to_the_lone_pairs_is_refused", &
                               core_lost_to_the_lone_pairs_is_refused), &
                  new_unittest("core_mixed_with_an_inactive_orbital_is_refused", &
                               core_mixed_with_an_inactive_orbital_is_refused), &
                  new_unittest("restricted_space_too_large_is_refused", &
                               restricted_space_too_large_is_refused), &
                  new_unittest("soft_lone_pairs_match_the_reference", &
                               soft_lone_pairs_match_the_reference), &
                  new_unittest("partition_without_neutral_atoms_is_refused", &
                               partition_without_neutral_atoms_is_refused), &
                  new_unittest("resolving_a_restricted_space_is_refused", &
                               resolving_a_restricted_space_is_refused), &
                  new_unittest("lone_pairs_need_bonds_beside_them", &
                               lone_pairs_need_bonds_beside_them), &
                  new_unittest("counted_lone_pairs_hold_the_partition", &
                               counted_lone_pairs_hold_the_partition), &
                  new_unittest("unconverged_restricted_orbitals_are_an_error", &
                               unconverged_restricted_orbitals_are_an_error), &
                  new_unittest("destroy_releases_every_component", &
                               destroy_releases_every_component) &
                  ]
   end subroutine collect_mqc_ieda_formation_tests

   ! -------------------------------------------------------------------------
   ! fixtures
   ! -------------------------------------------------------------------------

   subroutine shifted_solve(this, atom_mol, atomic_number, atom, error)
      class(shifted_free_atom_t), intent(in) :: this
      type(czt_molecule_t), intent(in) :: atom_mol
      integer, intent(in) :: atomic_number
      type(free_atom_t), intent(out) :: atom
      type(error_t), intent(inout) :: error

      call this%inner%solve(atom_mol, atomic_number, atom, error)
      if (error%has_error()) return
      atom%energy = atom%energy + this%shift
      atom%parts(IEDA_KINETIC, IEDA_VALENCE) = atom%parts(IEDA_KINETIC, IEDA_VALENCE) &
                                               + this%shift
   end subroutine shifted_solve

   function shifted_describe(this) result(text)
      class(shifted_free_atom_t), intent(in) :: this
      character(len=:), allocatable :: text

      text = "a test's free atom, the unrestricted one shifted"
      if (this%shift < 0.0_dp) text = text//" down"
   end function shifted_describe

   subroutine analyse(atomic_numbers, symbols, coordinates, basis, formation, err, &
                      provider)
      !! Hartree-Fock, then the analysis with the adaptation split, quietly
      integer, intent(in) :: atomic_numbers(:)
      character(len=*), intent(in) :: symbols(:)
      real(dp), intent(in) :: coordinates(:, :)
      character(len=*), intent(in) :: basis
      type(ieda_formation_t), intent(out) :: formation
      type(error_t), intent(inout) :: err
      class(free_atom_provider_t), intent(in), optional :: provider

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      integer :: n_electrons

      n_electrons = sum(atomic_numbers)
      call build_czt_molecule(atomic_numbers, symbols, coordinates, basis, mol, err)
      if (err%has_error()) return
      call run_czt_rhf(mol, n_electrons, 300, 1.0e-13_dp, 1.0e-10_dp, .false., scf, err)
      if (err%has_error()) return
      if (.not. scf%converged) then
         call mol%destroy()
         return
      end if
      if (present(provider)) then
         call run_quao_analysis(mol, atomic_numbers, symbols, coordinates, scf%orbitals, &
                                n_electrons, err, verbose=.false., &
                                adaptation_split=.true., formation_table=formation, &
                                free_atom_provider=provider)
      else
         call run_quao_analysis(mol, atomic_numbers, symbols, coordinates, scf%orbitals, &
                                n_electrons, err, verbose=.false., &
                                adaptation_split=.true., formation_table=formation)
      end if
      call mol%destroy()
   end subroutine analyse

   subroutine water_orbitals(quao, overlap, err)
      !! Water's valence quasi-atomic orbitals in 6-31G, not oriented
      type(quao_result_t), intent(out) :: quao
      real(dp), allocatable, intent(out) :: overlap(:, :)
      type(error_t), intent(inout) :: err

      type(czt_molecule_t) :: mol, aambs
      type(rhf_result_t) :: scf
      type(vvo_result_t) :: vvo
      type(aambs_dimensions_t) :: dims
      real(dp), allocatable :: mixed(:, :), s_mbs(:, :), projection(:, :)
      real(dp), allocatable :: valence_internal(:, :)
      integer, allocatable :: core_off(:), core_n(:), val_off(:), val_n(:)

      call build_czt_molecule(WATER_Z, WATER_SYM, WATER, "6-31g", mol, err)
      if (err%has_error()) return
      call run_czt_rhf(mol, 10, 300, 1.0e-13_dp, 1.0e-10_dp, .false., scf, err)
      if (err%has_error()) return
      call build_aambs_molecule(WATER_Z, WATER_SYM, WATER, aambs, err)
      if (err%has_error()) return
      call mol%overlap(overlap)
      call aambs%overlap(s_mbs)
      call mixed_basis_overlap(mol, aambs, mixed, err)
      call aambs_dimensions(WATER_Z, 10, dims, err)
      call mo_aambs_overlap(scf%orbitals, mixed, s_mbs, projection, err)
      call valence_virtual_orbitals(scf%orbitals, projection, dims, vvo, err)
      call aambs_atom_ranges(WATER_Z, aambs, core_off, core_n, val_off, val_n, err)
      if (err%has_error()) return

      allocate (valence_internal(size(scf%orbitals, 1), dims%n_valocc + vvo%n_vvo))
      valence_internal(:, 1:dims%n_valocc) = &
         scf%orbitals(:, dims%n_core + 1:dims%n_occupied)
      valence_internal(:, dims%n_valocc + 1:) = vvo%orbitals
      call quasi_atomic_orbitals(WATER_Z, valence_internal, dims%n_valocc, mixed, &
                                 val_off, val_n, quao, err)
      call mol%destroy()
      call aambs%destroy()
   end subroutine water_orbitals

   pure function metric(left, overlap, right) result(product)
      !! `left^T S right`
      real(dp), intent(in) :: left(:, :), overlap(:, :), right(:, :)
      real(dp) :: product(size(left, 2), size(right, 2))

      product = matmul(transpose(left), matmul(overlap, right))
   end function metric

   ! -------------------------------------------------------------------------
   ! the one-atom expression and the resolution, on numbers small enough to follow
   ! -------------------------------------------------------------------------

   subroutine one_atom_energy_by_hand(error)
      !! Eqs 4.15 to 4.21 term by term: one core orbital, two valence
      !!
      !! Every integral is a different round number, so a term read from the
      !! wrong element or weighted by the wrong factor lands on a different
      !! total. With `Z = 4` and one core orbital the core screens half the
      !! nucleus, which is where the valence attraction divides.
      type(error_type), allocatable, intent(out) :: error

      real(dp) :: kinetic(3, 3), attraction(3, 3), repulsion(3, 3, 3, 3)
      real(dp) :: dm1(2, 2), dm2(2, 2, 2, 2), parts(IEDA_N_PARTS, IEDA_N_SHELLS)
      real(dp) :: expected
      integer :: p, q, r, s

      kinetic = 0.0_dp
      attraction = 0.0_dp
      repulsion = 0.0_dp
      kinetic(1, 1) = 10.0_dp
      kinetic(2, 2) = 2.0_dp
      kinetic(3, 3) = 3.0_dp
      kinetic(2, 3) = 0.5_dp
      kinetic(3, 2) = 0.5_dp
      attraction(1, 1) = -20.0_dp
      attraction(2, 2) = -4.0_dp
      attraction(3, 3) = -6.0_dp
      ! [cc|cc], the two Coulomb integrals of the core with the valence, and
      ! the two exchange ones; everything else stays zero.
      repulsion(1, 1, 1, 1) = 5.0_dp
      repulsion(2, 2, 1, 1) = 1.0_dp
      repulsion(1, 1, 2, 2) = 1.0_dp
      repulsion(3, 3, 1, 1) = 2.0_dp
      repulsion(1, 1, 3, 3) = 2.0_dp
      repulsion(2, 1, 1, 2) = 0.25_dp
      repulsion(1, 2, 2, 1) = 0.25_dp
      repulsion(3, 1, 1, 3) = 0.125_dp
      repulsion(1, 3, 3, 1) = 0.125_dp
      repulsion(2, 2, 3, 3) = 0.75_dp
      repulsion(3, 3, 2, 2) = 0.75_dp

      dm1 = reshape([1.0_dp, 0.5_dp, 0.5_dp, 2.0_dp], [2, 2])
      dm2 = 0.0_dp
      dm2(1, 1, 2, 2) = 1.5_dp
      dm2(2, 2, 1, 1) = 1.5_dp

      parts = intra_atomic_parts(kinetic, attraction, repulsion, 1, 4.0_dp, dm1, dm2)

      call check(error, parts(IEDA_KINETIC, IEDA_CORE), 20.0_dp, thr=TOL_EXACT, &
                 more="core kinetic energy is twice the core orbital's")
      if (allocated(error)) return
      ! 1*2 + 2*3 + 2*(0.5*0.5)
      call check(error, parts(IEDA_KINETIC, IEDA_VALENCE), 8.5_dp, thr=TOL_EXACT, &
                 more="valence kinetic energy is the density against the integrals")
      if (allocated(error)) return
      call check(error, parts(IEDA_KINETIC, IEDA_CORE_VALENCE), 0.0_dp, thr=TOL_EXACT, &
                 more="there is no core-valence kinetic energy")
      if (allocated(error)) return
      call check(error, parts(IEDA_NUCLEAR, IEDA_CORE), -40.0_dp, thr=TOL_EXACT)
      if (allocated(error)) return
      ! The valence attraction is 1*(-4) + 2*(-6) = -16, halved between the
      ! charge the core screens and the charge it leaves.
      call check(error, parts(IEDA_NUCLEAR, IEDA_CORE_VALENCE), -8.0_dp, thr=TOL_EXACT, &
                 more="the screened share of the valence attraction")
      if (allocated(error)) return
      call check(error, parts(IEDA_NUCLEAR, IEDA_VALENCE), -8.0_dp, thr=TOL_EXACT, &
                 more="the unscreened share of the valence attraction")
      if (allocated(error)) return
      ! 2[cc|cc] - [cc|cc]
      call check(error, parts(IEDA_REPULSION, IEDA_CORE), 5.0_dp, thr=TOL_EXACT)
      if (allocated(error)) return
      ! 1*(2*1 - 0.25) + 2*(2*2 - 0.125)
      call check(error, parts(IEDA_REPULSION, IEDA_CORE_VALENCE), 9.5_dp, thr=TOL_EXACT, &
                 more="the core's Coulomb and exchange field on the valence density")
      if (allocated(error)) return
      ! (1/2) * (1.5*0.75 + 1.5*0.75)
      call check(error, parts(IEDA_REPULSION, IEDA_VALENCE), 1.125_dp, thr=TOL_EXACT)
      if (allocated(error)) return

      ! And the whole against the same thing written without shells.
      expected = 2.0_dp*(kinetic(1, 1) + attraction(1, 1)) + repulsion(1, 1, 1, 1)
      do q = 1, 2
         do p = 1, 2
            expected = expected + dm1(p, q)*(kinetic(p + 1, q + 1) + attraction(p + 1, q + 1) &
                                             + 2.0_dp*repulsion(p + 1, q + 1, 1, 1) &
                                             - repulsion(p + 1, 1, 1, q + 1))
            do s = 1, 2
               do r = 1, 2
                  expected = expected + 0.5_dp*dm2(p, q, r, s) &
                             *repulsion(p + 1, q + 1, r + 1, s + 1)
               end do
            end do
         end do
      end do
      call check(error, sum(parts), expected, thr=TOL_EXACT, &
                 more="the parts do not add up to the atom's energy")
   end subroutine one_atom_energy_by_hand

   subroutine arbitrary_state(n, n_core, n_atoms, kinetic, attraction, repulsion, &
                              dm1, dm2)
      !! Integrals and density matrices that are nothing in particular
      !!
      !! The resolution is linear in each, so it has to add back up for any
      !! arrays at all, physical or not; these are filled from a fixed
      !! recurrence so every element is different and the test is repeatable.
      integer, intent(in) :: n, n_core, n_atoms
      real(dp), allocatable, intent(out) :: kinetic(:, :), attraction(:, :, :)
      real(dp), allocatable, intent(out) :: repulsion(:, :, :, :), dm1(:, :)
      real(dp), allocatable, intent(out) :: dm2(:, :, :, :)

      integer :: p, q, r, s, k, nv
      real(dp) :: x

      nv = n - n_core
      allocate (kinetic(n, n), attraction(n, n, n_atoms), repulsion(n, n, n, n))
      allocate (dm1(nv, nv), dm2(nv, nv, nv, nv))
      x = 0.3_dp
      do q = 1, n
         do p = 1, n
            x = modulo(x*7.13_dp + 0.37_dp, 1.0_dp)
            kinetic(p, q) = x
            do k = 1, n_atoms
               x = modulo(x*7.13_dp + 0.37_dp, 1.0_dp)
               attraction(p, q, k) = -x
            end do
            do s = 1, n
               do r = 1, n
                  x = modulo(x*7.13_dp + 0.37_dp, 1.0_dp)
                  repulsion(p, q, r, s) = x
               end do
            end do
         end do
      end do
      do q = 1, nv
         do p = 1, nv
            x = modulo(x*7.13_dp + 0.37_dp, 1.0_dp)
            dm1(p, q) = x - 0.5_dp
            do s = 1, nv
               do r = 1, nv
                  x = modulo(x*7.13_dp + 0.37_dp, 1.0_dp)
                  dm2(p, q, r, s) = x - 0.5_dp
               end do
            end do
         end do
      end do
   end subroutine arbitrary_state

   function operators_of(kinetic, attraction, repulsion, atom_of, n_core, charges, &
                         nuclear) result(operators)
      !! The arrays of a made-up Hamiltonian, grouped as `resolve_state` takes them
      real(dp), intent(in) :: kinetic(:, :), attraction(:, :, :), repulsion(:, :, :, :)
      integer, intent(in) :: atom_of(:), n_core
      real(dp), intent(in) :: charges(:), nuclear(:, :)
      type(quao_operators_t) :: operators

      operators%kinetic = kinetic
      operators%attraction = attraction
      operators%repulsion = repulsion
      operators%atom_of = atom_of
      operators%n_core = n_core
      operators%charges = charges
      operators%nuclear = nuclear
   end function operators_of

   subroutine resolution_adds_back_up(error)
      !! Intra-atomic, Coulombic, exchange and interference sum to the energy
      !!
      !! Three atoms, two core orbitals on two of them and five valence
      !! orbitals spread over all three, so every branch of the resolution is
      !! reached: a core on its own atom and against another's nucleus, a
      !! valence element inside an atom and across two, and two-particle terms
      !! over one, two, three and -- with five orbitals on three atoms --
      !! repeated atoms in every pattern.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: N = 7, N_CORE = 2, N_ATOMS = 3
      integer, parameter :: ATOM_OF(N) = [1, 2, 1, 1, 2, 3, 3]
      real(dp), parameter :: CHARGES(N_ATOMS) = [6.0_dp, 8.0_dp, 1.0_dp]
      real(dp), allocatable :: kinetic(:, :), attraction(:, :, :), repulsion(:, :, :, :)
      real(dp), allocatable :: dm1(:, :), dm2(:, :, :, :)
      real(dp) :: nuclear(N_ATOMS, N_ATOMS), expected
      type(state_resolution_t) :: resolved
      type(error_t) :: err
      integer :: p, q, r, s, c, d, k

      call arbitrary_state(N, N_CORE, N_ATOMS, kinetic, attraction, repulsion, dm1, dm2)
      nuclear = reshape([0.0_dp, 4.0_dp, 0.5_dp, 4.0_dp, 0.0_dp, 0.25_dp, &
                         0.5_dp, 0.25_dp, 0.0_dp], [N_ATOMS, N_ATOMS])
      call resolve_state(operators_of(kinetic, attraction, repulsion, ATOM_OF, N_CORE, &
                                      CHARGES, nuclear), dm1, dm2, resolved, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return

      ! The energy of a doubly occupied core and a valence carrying dm1 and
      ! dm2, written with no reference to atoms.
      expected = 0.5_dp*sum(nuclear)
      do c = 1, N_CORE
         expected = expected + 2.0_dp*kinetic(c, c)
         do k = 1, N_ATOMS
            expected = expected + 2.0_dp*attraction(c, c, k)
         end do
         do d = 1, N_CORE
            expected = expected + 2.0_dp*repulsion(c, c, d, d) - repulsion(c, d, d, c)
         end do
      end do
      do q = 1, N - N_CORE
         do p = 1, N - N_CORE
            expected = expected + dm1(p, q)*kinetic(N_CORE + p, N_CORE + q)
            do k = 1, N_ATOMS
               expected = expected + dm1(p, q)*attraction(N_CORE + p, N_CORE + q, k)
            end do
            do c = 1, N_CORE
               expected = expected + dm1(p, q)* &
                          (2.0_dp*repulsion(N_CORE + p, N_CORE + q, c, c) &
                           - repulsion(N_CORE + p, c, c, N_CORE + q))
            end do
            do s = 1, N - N_CORE
               do r = 1, N - N_CORE
                  expected = expected + 0.5_dp*dm2(p, q, r, s)* &
                             repulsion(N_CORE + p, N_CORE + q, N_CORE + r, N_CORE + s)
               end do
            end do
         end do
      end do
      call check(error, state_energy(resolved), expected, thr=1.0e-10_dp, &
                 more="the resolved pieces do not add up to the energy")
      if (allocated(error)) return

      ! Whole pair energy in both elements, nothing on a diagonal.
      call check(error, maxval(abs(resolved%coulomb - reshape(resolved%coulomb, &
                                                              shape(resolved%coulomb), order=[1, 3, 2]))), &
                 0.0_dp, thr=TOL_EXACT, more="the Coulombic pair array is not symmetric")
      if (allocated(error)) return
      call check(error, maxval(abs(resolved%interference - reshape(resolved%interference, &
                                                                   shape(resolved%interference), order=[1, 3, 2]))), &
                 0.0_dp, thr=TOL_EXACT, more="the interference pair array is not symmetric")
      if (allocated(error)) return
      do k = 1, N_ATOMS
         call check(error, maxval(abs(resolved%coulomb(:, k, k))) + &
                    maxval(abs(resolved%interference(:, k, k))) + &
                    abs(resolved%exchange(k, k)), 0.0_dp, thr=TOL_EXACT, &
                    more="an atom was charged an interaction with itself")
         if (allocated(error)) return
      end do
      call check(error, maxval(abs(resolved%coulomb(IEDA_KINETIC, :, :))), 0.0_dp, &
                 thr=TOL_EXACT, more="a Coulombic interaction has no kinetic part")
   end subroutine resolution_adds_back_up

   subroutine resolution_files_terms_by_atom(error)
      !! Each kind of term lands where the paper puts it
      !!
      !! Two atoms, a core orbital on the second, one valence orbital on each.
      !! One element of one array is switched on at a time, so the bin it
      !! reaches is read straight off.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: N = 3, N_CORE = 1, N_ATOMS = 2
      integer, parameter :: ATOM_OF(N) = [2, 1, 2]
      real(dp), parameter :: CHARGES(N_ATOMS) = [1.0_dp, 4.0_dp]
      real(dp) :: kinetic(N, N), attraction(N, N, N_ATOMS), repulsion(N, N, N, N)
      real(dp) :: dm1(2, 2), dm2(2, 2, 2, 2), nuclear(N_ATOMS, N_ATOMS)
      type(state_resolution_t) :: resolved
      type(error_t) :: err

      nuclear = 0.0_dp
      dm1 = 1.0_dp
      dm2 = 1.0_dp

      ! A valence orbital on atom 1 against the core orbital on atom 2, by
      ! exchange: [v c | c v]. The density element is on atom 1 and the core
      ! orbital on atom 2, so it is Coulombic (eq 4.24), not interference.
      kinetic = 0.0_dp
      attraction = 0.0_dp
      repulsion = 0.0_dp
      repulsion(2, 1, 1, 2) = 1.0_dp
      call resolve_state(operators_of(kinetic, attraction, repulsion, ATOM_OF, N_CORE, &
                                      CHARGES, nuclear), dm1, dm2, resolved, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, resolved%coulomb(IEDA_REPULSION, 1, 2), -1.0_dp, thr=TOL_EXACT, &
                 more="exchange with another atom's core is Coulombic")
      if (allocated(error)) return
      call check(error, maxval(abs(resolved%interference)), 0.0_dp, thr=TOL_EXACT, &
                 more="exchange with another atom's core is not interference")
      if (allocated(error)) return

      ! The same integral with the valence orbital on the core's own atom is
      ! that atom's core-valence repulsion.
      repulsion = 0.0_dp
      repulsion(3, 1, 1, 3) = 1.0_dp
      call resolve_state(operators_of(kinetic, attraction, repulsion, ATOM_OF, N_CORE, &
                                      CHARGES, nuclear), dm1, dm2, resolved, err)
      call check(error, resolved%intra(IEDA_REPULSION, IEDA_CORE_VALENCE, 2), -1.0_dp, &
                 thr=TOL_EXACT, more="exchange with the atom's own core is core-valence")
      if (allocated(error)) return

      ! [v1 v2 | v2 v1]: two interatomic distributions on the same pair. Kept
      ! as exchange, half the density element times the integral.
      repulsion = 0.0_dp
      repulsion(2, 3, 3, 2) = 1.0_dp
      call resolve_state(operators_of(kinetic, attraction, repulsion, ATOM_OF, N_CORE, &
                                      CHARGES, nuclear), dm1, dm2, resolved, err)
      call check(error, resolved%exchange(1, 2), 0.5_dp, thr=TOL_EXACT, &
                 more="a two-centre exchange term belongs in `exchange`")
      if (allocated(error)) return
      call check(error, maxval(abs(resolved%coulomb)) + maxval(abs(resolved%interference)), &
                 0.0_dp, thr=TOL_EXACT, more="and nowhere else")
      if (allocated(error)) return

      ! [v1 v1 | v2 v2]: two atomic clouds, Coulombic.
      repulsion = 0.0_dp
      repulsion(2, 2, 3, 3) = 1.0_dp
      call resolve_state(operators_of(kinetic, attraction, repulsion, ATOM_OF, N_CORE, &
                                      CHARGES, nuclear), dm1, dm2, resolved, err)
      call check(error, resolved%coulomb(IEDA_REPULSION, 1, 2), 0.5_dp, thr=TOL_EXACT, &
                 more="two atomic charge clouds repel Coulombically")
      if (allocated(error)) return

      ! [v1 v2 | v2 v2]: one distribution shared, interference.
      repulsion = 0.0_dp
      repulsion(2, 3, 3, 3) = 1.0_dp
      call resolve_state(operators_of(kinetic, attraction, repulsion, ATOM_OF, N_CORE, &
                                      CHARGES, nuclear), dm1, dm2, resolved, err)
      call check(error, resolved%interference(IEDA_REPULSION, 1, 2), 0.5_dp, thr=TOL_EXACT, &
                 more="a shared distribution is interference")
      if (allocated(error)) return

      ! One electron: the kinetic element between the two atoms is
      ! interference, an atom's density in the other's field is Coulombic, and
      ! in its own it divides by the core charge -- half of beryllium's four.
      repulsion = 0.0_dp
      kinetic(2, 3) = 1.0_dp
      attraction(2, 2, 2) = -1.0_dp
      attraction(3, 3, 2) = -2.0_dp
      call resolve_state(operators_of(kinetic, attraction, repulsion, ATOM_OF, N_CORE, &
                                      CHARGES, nuclear), dm1, dm2, resolved, err)
      call check(error, resolved%interference(IEDA_KINETIC, 1, 2), 1.0_dp, thr=TOL_EXACT, &
                 more="kinetic energy between two atoms is interference")
      if (allocated(error)) return
      call check(error, resolved%coulomb(IEDA_NUCLEAR, 1, 2), -1.0_dp, thr=TOL_EXACT, &
                 more="one atom's density in another's nuclear field is Coulombic")
      if (allocated(error)) return
      call check(error, resolved%intra(IEDA_NUCLEAR, IEDA_CORE_VALENCE, 2), -1.0_dp, &
                 thr=TOL_EXACT, more="the screened half of the valence attraction")
      if (allocated(error)) return
      call check(error, resolved%intra(IEDA_NUCLEAR, IEDA_VALENCE, 2), -1.0_dp, &
                 thr=TOL_EXACT, more="the unscreened half of the valence attraction")
   end subroutine resolution_files_terms_by_atom

   ! -------------------------------------------------------------------------
   ! the correspondence between free-atom and molecule-adapted orbitals
   ! -------------------------------------------------------------------------

   subroutine hybrids_recover_a_rotation(error)
      !! An overlap that is a positive definite matrix times a rotation gives the rotation
      !!
      !! Which is the case the definition is for: the free atom's orbitals
      !! overlap their own counterparts by a little less than one, symmetric
      !! positive definite and nearly the identity, and the molecule's
      !! orbitals are those counterparts rotated into hybrids.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: C = 0.6_dp, S = 0.8_dp
      real(dp) :: shrink(3, 3), hybridisation(3, 3), cross(3, 3), smallest
      real(dp), allocatable :: rotation(:, :)
      type(error_t) :: err

      shrink = reshape([0.95_dp, 0.02_dp, 0.01_dp, &
                        0.02_dp, 0.90_dp, 0.03_dp, &
                        0.01_dp, 0.03_dp, 0.97_dp], [3, 3])
      ! A rotation by the 3-4-5 angle in the first plane, then in the second.
      hybridisation = matmul(reshape([C, S, 0.0_dp, -S, C, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], &
                                     [3, 3]), &
                             reshape([1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, C, S, 0.0_dp, -S, C], &
                                     [3, 3]))
      cross = matmul(shrink, hybridisation)

      call free_atom_hybrids(cross, 0, rotation, smallest, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, maxval(abs(rotation - hybridisation)), 0.0_dp, thr=1.0e-12_dp, &
                 more="the hybridisation was not recovered")
      if (allocated(error)) return
      call check(error, smallest > 0.85_dp .and. smallest < 0.95_dp, &
                 "the smallest singular value should be the weakest overlap")
   end subroutine hybrids_recover_a_rotation

   subroutine hybrids_keep_core_and_valence_apart(error)
      !! A core orbital stays a core orbital whatever it overlaps
      !!
      !! The overlap between the free atom's core and the molecule's valence
      !! is small and not zero. Taking one orthogonal factor of the whole
      !! matrix would let it mix the two; the blocks are taken separately.
      type(error_type), allocatable, intent(out) :: error

      real(dp) :: cross(3, 3), smallest
      real(dp), allocatable :: rotation(:, :)
      type(error_t) :: err

      cross = reshape([-0.99_dp, 0.10_dp, 0.05_dp, &
                       0.08_dp, 0.60_dp, 0.75_dp, &
                       0.04_dp, -0.76_dp, 0.58_dp], [3, 3])
      call free_atom_hybrids(cross, 1, rotation, smallest, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, rotation(1, 1), -1.0_dp, thr=TOL_EXACT, &
                 more="a one-orbital core block is a sign")
      if (allocated(error)) return
      call check(error, maxval(abs(rotation(1, 2:3))) + maxval(abs(rotation(2:3, 1))), &
                 0.0_dp, thr=TOL_EXACT, more="core and valence were mixed")
      if (allocated(error)) return
      call check(error, maxval(abs(matmul(transpose(rotation), rotation) &
                                   - reshape([1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
                                              0.0_dp, 0.0_dp, 1.0_dp], [3, 3]))), &
                 0.0_dp, thr=1.0e-12_dp, more="the rotation is not orthogonal")
   end subroutine hybrids_keep_core_and_valence_apart

   subroutine hybrids_refuse_no_counterpart(error)
      !! An orbital with nothing to correspond to is an error, not a guess
      !!
      !! A singular overlap still has orthogonal factors -- infinitely many --
      !! and any one of them would produce a table.
      type(error_type), allocatable, intent(out) :: error

      real(dp) :: cross(2, 2), smallest
      real(dp), allocatable :: rotation(:, :)
      type(error_t) :: err

      cross = reshape([0.9_dp, 0.0_dp, 0.0_dp, 1.0e-3_dp], [2, 2])
      call free_atom_hybrids(cross, 0, rotation, smallest, err)
      call check(error, err%has_error(), &
                 "an orbital with no counterpart should have been refused")
      if (allocated(error)) return

      ! Nor is one that overlaps its supposed partner by a sixth. KF and GaF
      ! came through at 0.10 and 0.16 with a fluorine 2s standing where a
      ! core orbital should, and printed an orbital-modification row of
      ! seventeen and thirty-six hartree. The factor exists and is well
      ! conditioned; the correspondence it expresses does not.
      call err%clear()
      cross = reshape([0.9_dp, 0.0_dp, 0.0_dp, 0.16_dp], [2, 2])
      call free_atom_hybrids(cross, 0, rotation, smallest, err)
      call check(error, err%has_error(), &
                 "an overlap of 0.16 is not a correspondence and should be refused")
      if (allocated(error)) return
      call check(error, index(err%get_message(), "correspond") > 0, &
                 "the refusal should say the orbitals do not correspond: "// &
                 err%get_message())
      if (allocated(error)) return

      ! While the weakest sensible case seen, 0.84, goes through.
      call err%clear()
      cross = reshape([0.97_dp, 0.0_dp, 0.0_dp, 0.84_dp], [2, 2])
      call free_atom_hybrids(cross, 0, rotation, smallest, err)
      call check(error,.not. err%has_error(), "an overlap of 0.84 corresponds: "// &
                 err%get_message())
      if (allocated(error)) return

      call err%clear()
      call free_atom_hybrids(reshape([1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp], &
                                     [2, 3]), 0, rotation, smallest, err)
      call check(error, err%has_error(), &
                 "sets of different sizes have no one-to-one correspondence")
   end subroutine hybrids_refuse_no_counterpart

   subroutine adapted_orbitals_are_atomic(error)
      !! Orthonormal within an atom, inside the atom's own span, and not orthogonal between atoms
      !!
      !! The three properties Section 3.2 gives them. The last is the point:
      !! what distinguishes them from the quasi-atomic orbitals is exactly the
      !! interatomic orthogonality they do not have, and the energy that costs
      !! is the exclusion row.
      type(error_type), allocatable, intent(out) :: error

      type(quao_result_t) :: quao
      type(error_t) :: err
      real(dp), allocatable :: overlap(:, :), adapted(:, :), gram(:, :), inside(:, :)
      real(dp), allocatable :: span(:, :), residual(:, :)
      integer, allocatable :: mine(:)
      real(dp) :: smallest, between
      integer :: a, i, j, n

      call water_orbitals(quao, overlap, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call adapted_atomic_orbitals(quao, overlap, 3, adapted, smallest, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return

      n = quao%n_quao
      gram = metric(adapted, overlap, adapted)
      between = 0.0_dp
      do j = 1, n
         do i = 1, n
            if (quao%atom_of(i) == quao%atom_of(j)) then
               call check(error, gram(i, j), merge(1.0_dp, 0.0_dp, i == j), thr=1.0e-10_dp, &
                          more="not orthonormal within an atom")
               if (allocated(error)) return
            else
               between = max(between, abs(gram(i, j)))
            end if
         end do
      end do
      call check(error, between > 0.1_dp, &
                 "adapted orbitals on bonded atoms should overlap substantially")
      if (allocated(error)) return

      ! Inside the span of the atom's precursors: projecting changes nothing.
      do a = 1, 3
         mine = pack([(i, i=1, n)], quao%atom_of(1:n) == a)
         span = quao%precursors(:, mine)
         inside = metric(span, overlap, adapted(:, mine))
         residual = adapted(:, mine) - matmul(span, inside)
         call check(error, maxval(abs(residual)), 0.0_dp, thr=1.0e-10_dp, &
                    more="an adapted orbital left its atom's span")
         if (allocated(error)) return
      end do

      ! And close to the quasi-atomic orbital it came from, but not it.
      call check(error, smallest > 0.8_dp .and. smallest < 1.0_dp - 1.0e-4_dp, &
                 "the adapted orbitals should be near the quasi-atomic ones and distinct")
   end subroutine adapted_orbitals_are_atomic

   subroutine adapted_orbitals_follow_a_rotation(error)
      !! Rotating an atom's quasi-atomic orbitals rotates its adapted ones the same way
      !!
      !! Which is what makes every atomic energy built on them independent of
      !! the orientation. The orientation is the rotation used, since it is the
      !! one that actually happens.
      type(error_type), allocatable, intent(out) :: error

      type(quao_result_t) :: quao, oriented
      type(error_t) :: err
      real(dp), allocatable :: overlap(:, :), adapted(:, :), adapted_oriented(:, :)
      real(dp), allocatable :: rotation(:, :)
      real(dp) :: smallest
      integer :: i, j

      call water_orbitals(quao, overlap, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      oriented = quao
      call orient_quasi_atomic_orbitals(oriented, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return

      rotation = metric(quao%orbitals, overlap, oriented%orbitals)
      do j = 1, quao%n_quao
         do i = 1, quao%n_quao
            if (quao%atom_of(i) == quao%atom_of(j)) cycle
            call check(error, rotation(i, j), 0.0_dp, thr=1.0e-10_dp, &
                       more="the orientation mixed two atoms")
            if (allocated(error)) return
         end do
      end do
      call check(error, maxval(abs(rotation)) < 1.0_dp - 1.0e-6_dp .or. &
                 minval(rotation) < -0.5_dp, &
                 "the orientation left the orbitals where they were, so this tests nothing")
      if (allocated(error)) return

      call adapted_atomic_orbitals(quao, overlap, 3, adapted, smallest, err)
      call adapted_atomic_orbitals(oriented, overlap, 3, adapted_oriented, smallest, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, maxval(abs(adapted_oriented - matmul(adapted, rotation))), &
                 0.0_dp, thr=1.0e-10_dp, &
                 more="the adapted orbitals did not follow the rotation")
   end subroutine adapted_orbitals_follow_a_rotation

   subroutine adapted_orbitals_need_precursors(error)
      !! A set of orbitals assembled by hand carries none, and is refused
      type(error_type), allocatable, intent(out) :: error

      type(quao_result_t) :: quao
      type(error_t) :: err
      real(dp), allocatable :: adapted(:, :)
      real(dp) :: overlap(2, 2), smallest

      quao%n_quao = 2
      quao%orbitals = reshape([1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [2, 2])
      quao%atom_of = [1, 2]
      overlap = quao%orbitals
      call adapted_atomic_orbitals(quao, overlap, 2, adapted, smallest, err)
      call check(error, err%has_error(), &
                 "orbitals without precursors should have been refused")
   end subroutine adapted_orbitals_need_precursors

   ! -------------------------------------------------------------------------
   ! the free atom
   ! -------------------------------------------------------------------------

   subroutine free_atom_is_whole_shells(error)
      !! Oxygen in 6-31G: the parts sum to the energy and the orbitals are shells
      !!
      !! The energy is the reference script's unrestricted oxygen, which says
      !! the two programs converged the same state. The orbitals are 1s, 2s
      !! and a 2p whose three components carry one radial function -- the
      !! determinant's own 2p do not, two of them being singly occupied and
      !! one doubly.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol, atom_mol
      type(uhf_free_atom_t) :: provider
      type(free_atom_t) :: atom
      type(error_t) :: err
      real(dp), allocatable :: overlap(:, :), gram(:, :)
      integer :: i, j, k

      call build_czt_molecule(WATER_Z, WATER_SYM, WATER, "6-31g", mol, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call mol%atom_subset(1, atom_mol, err)
      call provider%solve(atom_mol, 8, atom, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return

      call check(error, atom%energy, O_FREE_631G, thr=TOL_REFERENCE, &
                 more="the free oxygen atom is not the reference's")
      if (allocated(error)) return
      call check(error, sum(atom%parts), atom%energy, thr=TOL_IDENTITY, &
                 more="the free atom's parts do not sum to its energy")
      if (allocated(error)) return
      call check(error, atom%n_core == 1 .and. atom%n_valence == 4, &
                 "oxygen has one core and four valence minimal orbitals")
      if (allocated(error)) return
      call check(error, all(atom%angular == [0, 0, 1, 1, 1]), &
                 "the orbitals should be 1s, 2s and the three 2p")
      if (allocated(error)) return
      call check(error,.not. allocated(atom%dm1), &
                 "an unrestricted determinant has no density matrix over one orbital set")
      if (allocated(error)) return

      call atom_mol%overlap(overlap)
      gram = metric(atom%orbitals, overlap, atom%orbitals)
      do j = 1, 5
         do i = 1, 5
            call check(error, gram(i, j), merge(1.0_dp, 0.0_dp, i == j), thr=1.0e-9_dp, &
                       more="the free atom's orbitals are not orthonormal")
            if (allocated(error)) return
         end do
      end do
      ! One radial function for the shell: every component has the same
      ! kinetic energy and the same attraction, and so does 2p with itself
      ! under any rotation.
      do k = 4, 5
         call check(error, atom%kinetic(k, k), atom%kinetic(3, 3), thr=1.0e-10_dp, &
                    more="the 2p components do not share a radial function")
         if (allocated(error)) return
         call check(error, atom%attraction(k, k), atom%attraction(3, 3), thr=1.0e-10_dp)
         if (allocated(error)) return
      end do
      ! The core is the tighter s: more kinetic energy, more attraction.
      call check(error, atom%kinetic(1, 1) > 5.0_dp*atom%kinetic(2, 2), &
                 "the first orbital should be 1s")
      call mol%destroy()
      call atom_mol%destroy()
   end subroutine free_atom_is_whole_shells

   subroutine cartesian_form_holds_the_spherical_one(error)
      !! The overlap carried back from the Cartesian form is the overlap
      !!
      !! In a basis with d and f shells, on two atoms: a transformation with a
      !! shell out of place or a function in another normalisation shows in
      !! the blocks between the atoms.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol, wide
      type(error_t) :: err
      real(dp), allocatable :: overlap(:, :), wide_overlap(:, :), to_wide(:, :)

      call build_czt_molecule(WATER_Z, WATER_SYM, WATER, "cc-pvtz", mol, err)
      call cartesian_form(mol, wide, to_wide, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      ! Oxygen's two d shells and one f, and each hydrogen's one d: 58 to 65.
      call check(error, mol%nao == 58 .and. wide%nao == 65, &
                 "water in cc-pVTZ is 58 spherical and 65 Cartesian functions")
      if (allocated(error)) return
      call mol%overlap(overlap)
      call wide%overlap(wide_overlap)
      call check(error, maxval(abs(metric(to_wide, wide_overlap, to_wide) - overlap)), &
                 0.0_dp, thr=1.0e-12_dp, &
                 more="the spherical functions are not where the Cartesian form puts them")
      call mol%destroy()
      call wide%destroy()
   end subroutine cartesian_form_holds_the_spherical_one

   subroutine mcscf_free_atom_is_the_papers(error)
      !! Carbon and hydrogen of Table 2, all six numbers
      !!
      !! E, V and T in millihartree as the paper prints them, for atoms in
      !! 6-311++G(3df,3pd) with Cartesian d and f; and the reference script's
      !! digits past the printed ones, for that form and for the spherical
      !! one, whose T is 14 millihartree from the paper's.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: ORIGIN(3, 1) = 0.0_dp
      real(dp), parameter :: PRINTED(3, 2) = reshape([ &
                                                     -499.818_dp, -999.178_dp, 499.360_dp, &
                                                     -37703.0_dp, -75397.8_dp, 37694.9_dp], [3, 2])
         !! (E, V, T), hydrogen then carbon
      real(dp), parameter :: ROUNDING(2) = [5.0e-4_dp, 5.0e-2_dp]
      real(dp), parameter :: ENERGY(2, 2) = reshape([ &
                                                    -0.4998179156_dp, -37.7025123837_dp, &
                                                    -0.4998180363_dp, -37.7029908852_dp], [2, 2])
         !! (hydrogen and carbon, spherical then Cartesian)
      real(dp), parameter :: KINETIC(2, 2) = reshape([ &
                                                     0.4993631_dp, 37.7089651_dp, &
                                                     0.4993599_dp, 37.6948532_dp], [2, 2])
      type(czt_molecule_t) :: mol
      type(mcscf_free_atom_t) :: provider
      type(free_atom_t) :: atom
      type(error_t) :: err
      character(len=2) :: symbol(1)
      real(dp) :: t, v
      integer :: which, form, z

      do which = 1, 2
         z = merge(1, 6, which == 1)
         symbol(1) = merge("H ", "C ", which == 1)
         call build_czt_molecule([z], symbol, ORIGIN, "6-311++g(3df,3pd)", mol, err)
         call check(error,.not. err%has_error(), err%get_message())
         if (allocated(error)) return
         do form = 1, 2
            provider%cartesian = form == 2
            call provider%solve(mol, z, atom, err)
            call check(error,.not. err%has_error(), err%get_message())
            if (allocated(error)) return
            t = sum(atom%parts(IEDA_KINETIC, :))
            v = sum(atom%parts(IEDA_NUCLEAR, :)) + sum(atom%parts(IEDA_REPULSION, :))
            call check(error, atom%energy, ENERGY(which, form), thr=1.0e-8_dp, &
                       more="the free atom's energy is not the reference's")
            if (allocated(error)) return
            call check(error, t, KINETIC(which, form), thr=1.0e-6_dp, &
                       more="the free atom's kinetic energy is not the reference's")
            if (allocated(error)) return
            if (form == 1) cycle
            call check(error, maxval(abs(1000.0_dp*[atom%energy, v, t] - PRINTED(:, which))) &
                       < ROUNDING(which), &
                       "the free atom does not have the E, V and T of the paper's Table 2")
            if (allocated(error)) return
         end do
         call mol%destroy()
      end do
      call check(error, all(atom%angular == [0, 0, 1, 1, 1]), &
                 "carbon's orbitals should be 1s, 2s and the three 2p")
      if (allocated(error)) return
      call check(error, atom%dm1(1, 1) < 1.96_dp .and. atom%dm1(1, 1) > 1.94_dp, &
                 "carbon's 2s pair is correlated by the empty 2p")
   end subroutine mcscf_free_atom_is_the_papers

   subroutine mcscf_free_atom_tells_the_core_from_the_pair(error)
      !! Oxygen's 1s is tight, though the energy does not say which s is which
      !!
      !! Both s pairs stay full in every component of the ground term, so the
      !! MCSCF is stationary under the rotation between them and stops on any
      !! mixture. Left mixed, water's first two rows were ten hartree each way.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol, atom_mol
      type(mcscf_free_atom_t) :: provider
      type(free_atom_t) :: atom
      type(error_t) :: err
      real(dp), allocatable :: overlap(:, :), gram(:, :)
      integer :: i

      call build_czt_molecule(WATER_Z, WATER_SYM, WATER, "def2-svp", mol, err)
      call mol%atom_subset(1, atom_mol, err)
      call provider%solve(atom_mol, 8, atom, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      ! The reference's 2 T(1s), which its own Fock operator tells apart.
      call check(error, atom%parts(IEDA_KINETIC, IEDA_CORE), 57.7520236402_dp, &
                 thr=TOL_REFERENCE, more="the core of the free oxygen atom is not its 1s")
      if (allocated(error)) return
      call check(error, atom%dm1(1, 1), 2.0_dp, thr=1.0e-8_dp, &
                 more="oxygen's 2s pair has nothing to correlate it")
      if (allocated(error)) return
      call check(error, sum(atom%parts), atom%energy, thr=TOL_IDENTITY)
      if (allocated(error)) return
      call atom_mol%overlap(overlap)
      gram = metric(atom%orbitals, overlap, atom%orbitals)
      do i = 1, 5
         gram(i, i) = gram(i, i) - 1.0_dp
      end do
      call check(error, maxval(abs(gram)), 0.0_dp, thr=1.0e-9_dp, &
                 more="the free atom's orbitals are not orthonormal")
      if (allocated(error)) return
      do i = 4, 5
         call check(error, atom%kinetic(i, i), atom%kinetic(3, 3), thr=1.0e-7_dp, &
                    more="the 2p components do not share a radial function")
         if (allocated(error)) return
      end do
      call mol%destroy()
      call atom_mol%destroy()
   end subroutine mcscf_free_atom_tells_the_core_from_the_pair

   subroutine water_matches_the_reference_on_mcscf_atoms(error)
      !! Water in def2-SVP measured against multiconfigurational atoms
      !!
      !! In a basis with a d shell on oxygen, so that the two forms of the
      !! atom differ: the Cartesian one's orbitals are in another basis than
      !! the molecule's and reach it through the molecule's Cartesian form.
      !! The kinetic energy of formation differs by 312 millihartree.
      type(error_type), allocatable, intent(out) :: error

      type(ieda_formation_t) :: formation
      type(mcscf_free_atom_t) :: provider
      type(error_t) :: err
      real(dp) :: rows(IEDA_N_COLUMNS, IEDA_N_ROWS), steps(4, IEDA_N_STEPS)
      real(dp) :: shells(IEDA_N_SHELLS, IEDA_N_STEPS), energy
      character(len=:), allocatable :: label
      integer :: form, k, shell

      do form = 1, 2
         provider%cartesian = form == 2
         if (form == 1) then
            rows = WATER_MC_ROWS_SPH
            steps = WATER_MC_STEPS_SPH
            shells = WATER_MC_SHELLS_SPH
            energy = O_MC_SPH
            label = "water on spherical MCSCF atoms"
         else
            rows = WATER_MC_ROWS_CART
            steps = WATER_MC_STEPS_CART
            shells = WATER_MC_SHELLS_CART
            energy = O_MC_CART
            label = "water on Cartesian MCSCF atoms"
         end if
         call analyse(WATER_Z, WATER_SYM, WATER, "def2-svp", formation, err, &
                      provider=provider)
         call check(error,.not. err%has_error(), err%get_message())
         if (allocated(error)) return
         call check(error, formation%available, "the resolution did not run")
         if (allocated(error)) return
         call check(error, formation%free_energy(1), energy, thr=TOL_REFERENCE, &
                    more=label//": the free oxygen atom")
         if (allocated(error)) return
         call check_rows(error, formation, rows, label)
         if (allocated(error)) return
         do k = 1, IEDA_N_STEPS
            call check(error, maxval(abs(step_columns(formation%atom_steps(:, :, k, 1)) &
                                         - steps(:, k))), 0.0_dp, thr=TOL_REFERENCE, &
                       more=label//": a step on oxygen")
            if (allocated(error)) return
            do shell = 1, IEDA_N_SHELLS
               call check(error, sum(formation%atom_steps(:, shell, k, 1)), shells(shell, k), &
                          thr=2.0_dp*TOL_REFERENCE, more=label//": a shell of a step on oxygen")
               if (allocated(error)) return
            end do
         end do
      end do
      call check(error, index(formation%free_atom, "Cartesian") > 0, &
                 "the table should say which free atom it used")
   end subroutine water_matches_the_reference_on_mcscf_atoms

   subroutine mcscf_free_atom_refusals(error)
      !! What the multiconfigurational atom is not implemented for, by name
      !!
      !! A name nobody knows, a d shell in the valence, an element past the
      !! ones checked, an effective core potential and a shell too high for
      !! the Cartesian form: all from the bridge, before an SCF.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: SCH_Z(2) = [21, 1]
      integer, parameter :: HI_Z(2) = [1, 53]
      real(dp), parameter :: PAIR(3, 2) = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                                                   0.0_dp, 0.0_dp, 3.3_dp], [3, 2])
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment

      settings%basis_set = "def2-svp"
      settings%bonding_analysis = "gms_quao"
      settings%bonding_adaptation_split = .true.

      call small_fragment(WATER_Z, WATER, 0, 1, fragment)
      settings%bonding_free_atom = "rohf"
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "free_atom", "rohf", "mcscf"], error)
      if (allocated(error)) return

      settings%bonding_free_atom = "mcscf"
      call small_fragment(SCH_Z, PAIR, 0, 1, fragment)
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "free_atom", "Z=21", "d shell"], error)
      if (allocated(error)) return

      settings%basis_set = "sto-3g"
      call small_fragment(HI_Z, PAIR, 0, 1, fragment)
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "free_atom", "Z=53", "krypton"], error)
      if (allocated(error)) return

      settings%basis_set = "def2-svp"
      settings%ecp_set = "def2-ecp"
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "adaptation_split", &
                                  "effective core potential"], error)
      if (allocated(error)) return
      settings%ecp_set = ""

      settings%bonding_free_atom = "mcscf_cartesian"
      settings%basis_set = "cc-pvqz-f12-optri"
      call small_fragment(WATER_Z, WATER, 0, 1, fragment)
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "mcscf_cartesian", "momentum 5"], error)
      if (allocated(error)) return

      ! An element refused under the Cartesian form is refused by the value
      ! the deck holds, and not by the other form's.
      settings%basis_set = "def2-svp"
      call small_fragment(SCH_Z, PAIR, 0, 1, fragment)
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "'mcscf_cartesian' with element Z=21", &
                                  "d shell"], error)
      if (allocated(error)) return
      settings%basis_set = "sto-3g"
      call small_fragment(HI_Z, PAIR, 0, 1, fragment)
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "'mcscf_cartesian' with element Z=53", &
                                  "krypton"], error)
   end subroutine mcscf_free_atom_refusals

   subroutine mcscf_free_atom_refuses_an_empty_p_shell(error)
      !! Lithium in a minimal basis that gives it a 2p its ground state leaves empty
      !!
      !! Of the shipped sets only `aambs-x2c` has such a shell, and a deck
      !! cannot get here with it: the resolution is non-relativistic, and the
      !! set is refused for its Hamiltonian first. A non-relativistic full
      !! valence set put beside the shipped ones does get here. The check is
      !! asked directly, and through the atom's own `solve`, which looks at
      !! the shells and not at how the set was made.
      type(error_type), allocatable, intent(out) :: error

      character(len=2), parameter :: LI_SYM(1) = ["Li"]
      character(len=15), parameter :: FORM(2) = ["mcscf          ", "mcscf_cartesian"]
      real(dp), parameter :: ORIGIN(3, 1) = 0.0_dp
      type(czt_molecule_t) :: mol
      type(mcscf_free_atom_t) :: provider
      type(free_atom_t) :: atom
      type(error_t) :: err, solve_err
      integer :: k

      call build_czt_molecule([3], LI_SYM, ORIGIN, "sto-3g", mol, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check_mcscf_free_atoms(mol, [3], err, "aambs", "mcscf")
      call check(error,.not. err%has_error(), "lithium has no valence p in the default "// &
                 "set, and is accepted: "//err%get_message())
      if (allocated(error)) return
      do k = 1, 2
         call err%clear()
         call check_mcscf_free_atoms(mol, [3], err, "aambs-x2c", trim(FORM(k)))
         call check(error, index(err%get_message(), "'"//trim(FORM(k))// &
                                 "' with element Z=3") > 0 .and. &
                    index(err%get_message(), "leaves empty") > 0, &
                    "an empty valence p shell should be refused by name: "// &
                    err%get_message())
         if (allocated(error)) return
         call solve_err%clear()
         provider%minimal_basis = "aambs-x2c"
         provider%cartesian = k == 2
         call provider%solve(mol, 3, atom, solve_err)
         call check(error, solve_err%get_message(), err%get_message(), &
                    "the atom and the check should refuse alike")
         if (allocated(error)) return
      end do
      call mol%destroy()
   end subroutine mcscf_free_atom_refuses_an_empty_p_shell

   subroutine casscf_orbitals_are_tightened_for_the_split(error)
      !! A CASSCF whose deck names no orbital threshold is converged for the table
      !!
      !! Water in 6-31G, the deck of the validation suite less its
      !! `orbital_convergence`. At the default 1e-6 the rows are 5e-6 hartree
      !! from the reference with the energy exact, past what `check_rows`
      !! allows, so the first check fails without the tightening. A threshold
      !! the deck does name is used as it stands.
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: unset, named, tight

      settings%basis_set = "6-31g"
      settings%energy_tol = 1.0e-12_dp
      settings%mcscf%full_valence = .true.
      settings%bonding_analysis = "gms_quao"
      settings%bonding_adaptation_split = .true.
      call small_fragment(WATER_Z, to_bohr(W1_ANGSTROM), 0, 1, fragment)

      call run_czt_mcscf(settings, fragment, unset)
      call check(error,.not. unset%has_error, unset%error%get_message())
      if (allocated(error)) return
      call check(error, unset%formation_resolution%available, "the resolution did not run")
      if (allocated(error)) return
      call check_rows(error, unset%formation_resolution, W1_CASSCF_ROWS, &
                      "water, no threshold named")
      if (allocated(error)) return

      settings%mcscf%orbital_convergence_set = .true.
      settings%mcscf%orbital_convergence = 1.0e-9_dp
      call run_czt_mcscf(settings, fragment, tight)
      call check(error,.not. tight%has_error, tight%error%get_message())
      if (allocated(error)) return
      call check(error, maxval(abs(unset%formation_resolution%rows &
                                   - tight%formation_resolution%rows)), 0.0_dp, &
                 thr=1.0e-7_dp, more="the rows have not settled at the tightened threshold")
      if (allocated(error)) return

      ! What the deck names is kept: the rows of this one are the loose ones.
      settings%mcscf%orbital_convergence = 1.0e-3_dp
      call run_czt_mcscf(settings, fragment, named)
      call check(error,.not. named%has_error, named%error%get_message())
      if (allocated(error)) return
      call check(error, maxval(abs(named%formation_resolution%rows &
                                   - tight%formation_resolution%rows)) > 1.0e-6_dp, &
                 "a threshold the deck names was tightened")
   end subroutine casscf_orbitals_are_tightened_for_the_split

   subroutine free_atom_is_the_ground_state(error)
      !! Carbon in STO-3G: the lowest solution, not the first one found
      !!
      !! Started from Wolfsberg-Helmholz alone, the unrestricted SCF of this
      !! atom converges on the 2s2p^3 configuration at -36.905632 hartree --
      !! self-consistent, aufbau, and 0.29 hartree above the ground state. The
      !! provider starts from several guesses and keeps the lowest, which is
      !! the reference's -37.198393.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol, atom_mol
      type(uhf_free_atom_t) :: provider
      type(free_atom_t) :: atom
      type(error_t) :: err

      call build_czt_molecule(METHANE_Z, METHANE_SYM, METHANE, "sto-3g", mol, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call mol%atom_subset(1, atom_mol, err)
      call provider%solve(atom_mol, 6, atom, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, atom%energy, C_FREE_STO3G, thr=TOL_REFERENCE, &
                 more="the free carbon atom is not in its ground state")
      if (allocated(error)) return
      call check(error, sum(atom%parts), atom%energy, thr=TOL_IDENTITY, &
                 more="the free atom's parts do not sum to its energy")
      call mol%destroy()
      call atom_mol%destroy()
   end subroutine free_atom_is_the_ground_state

   subroutine lowest_atom(z, basis, scf, search, err)
      !! One atom on its own in a basis, searched for its lowest unrestricted solution
      integer, intent(in) :: z
      character(len=*), intent(in) :: basis
      type(rhf_result_t), intent(out) :: scf
      type(atom_search_t), intent(out) :: search
      type(error_t), intent(inout) :: err

      type(czt_molecule_t) :: mol
      character(len=2) :: symbol(1)
      real(dp) :: origin(3, 1)

      origin = 0.0_dp
      symbol(1) = element_number_to_symbol(z)
      call build_czt_molecule([z], symbol, origin, basis, mol, err)
      if (err%has_error()) return
      call lowest_unrestricted_atom(mol, z, ground_term_multiplicity(z), scf, search, err)
      call mol%destroy()
   end subroutine lowest_atom

   subroutine free_atom_is_the_lowest_solution(error)
      !! Three atoms whose lowest unrestricted solution a guess does not find
      !!
      !! Against `tools/cpu_validation/free_atom_reference.py`, which makes the
      !! same search with PySCF's SCF. Each atom is here for a different way
      !! of going wrong, and each was wrong:
      !!
      !! * chromium, whose ground term is a septet and whose Madelung filling
      !!   is a quintet, 45.4 millihartree above it in def2-SVP;
      !! * cobalt in def2-SVP, where every guess converges 84.0 millihartree
      !!   above the solution with the right pair of beta d orbitals, on a
      !!   solution that is stable;
      !! * beryllium, whose spin-restricted solution is 0.6 millihartree
      !!   above one with the two 2s electrons leaning apart.
      !!
      !! The energy of formation takes the atom's energy as it comes: with
      !! the old cobalt atom CoH at 1.54 A read -44.7 millihartree, and it is
      !! +39.3. `test_mqc_free_atoms` holds every element to krypton in two
      !! basis sets and is long; vanadium and scandium in cc-pVDZ, which need
      !! the two other parts of the search, are there.
      type(error_type), allocatable, intent(out) :: error

      type(rhf_result_t) :: scf
      type(atom_search_t) :: search
      type(error_t) :: err

      ! The ground term's multiplicity, where Hund's rule on the Madelung
      ! filling gives another, and where the filling is wrong but the spin
      ! is not.
      call check(error, ground_term_multiplicity(24) == 7 .and. &
                 ground_term_multiplicity(42) == 7, "chromium and molybdenum are 7S")
      if (allocated(error)) return
      call check(error, ground_term_multiplicity(41) == 6, "niobium is 6D")
      if (allocated(error)) return
      call check(error, ground_term_multiplicity(46) == 1, "palladium is 1S")
      if (allocated(error)) return
      call check(error, all([ground_term_multiplicity(29), ground_term_multiplicity(47), &
                             ground_term_multiplicity(44), ground_term_multiplicity(45)] &
                            == [2, 2, 5, 4]), &
                 "copper, silver, ruthenium and rhodium keep the Madelung spin")
      if (allocated(error)) return
      call check(error, all([ground_term_multiplicity(6), ground_term_multiplicity(8), &
                             ground_term_multiplicity(23), ground_term_multiplicity(26), &
                             ground_term_multiplicity(27), ground_term_multiplicity(28)] &
                            == [3, 3, 4, 5, 4, 3]), &
                 "carbon, oxygen, vanadium, iron, cobalt and nickel follow Hund's rule")
      if (allocated(error)) return

      call lowest_atom(24, "def2-svp", scf, search, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, scf%energy, CR_REFERENCE, thr=TOL_REFERENCE, &
                 more="chromium is not the septet's lowest solution")
      if (allocated(error)) return

      call lowest_atom(27, "def2-svp", scf, search, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, scf%energy, CO_REFERENCE, thr=TOL_REFERENCE, &
                 more="cobalt is not on its lowest solution")
      if (allocated(error)) return
      call check(error, search%lowered_by > 0.08_dp, &
                 "cobalt's lowest solution should lie 84 millihartree below the guesses'")
      if (allocated(error)) return

      call lowest_atom(4, "def2-svp", scf, search, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, scf%energy, BE_REFERENCE, thr=TOL_REFERENCE, &
                 more="beryllium is not on its spin-broken solution")
      if (allocated(error)) return
      call check(error, scf%spin_squared > 0.1_dp, &
                 "beryllium's lowest unrestricted solution is not a pure singlet")
   end subroutine free_atom_is_the_lowest_solution

   subroutine free_atom_past_krypton_is_refused(error)
      !! An atom nobody has held to a reference is refused by name, not computed
      !!
      !! The search is verified against PySCF for hydrogen to krypton. Past
      !! that there is no all-electron basis here in which it has been, and an
      !! open 4d shell has the same several solutions an open 3d shell has.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(uhf_free_atom_t) :: provider
      type(free_atom_t) :: atom
      type(error_t) :: err
      real(dp) :: origin(3, 1)

      call check(error, FREE_ATOM_LAST_VERIFIED == 36, &
                 "the last verified element moved: the long test and this one "// &
                 "have to move with it")
      if (allocated(error)) return
      origin = 0.0_dp
      call build_czt_molecule([37], ["Rb"], origin, "sto-3g", mol, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call provider%solve(mol, 37, atom, err)
      call check(error, err%has_error(), "rubidium's free atom should have been refused")
      if (allocated(error)) return
      call check(error, index(err%get_message(), "adaptation_split") > 0 .and. &
                 index(err%get_message(), "Z=37") > 0 .and. &
                 index(err%get_message(), "krypton") > 0, &
                 "the refusal should name the keyword, the element and the limit: "// &
                 err%get_message())
      call mol%destroy()
   end subroutine free_atom_past_krypton_is_refused

   subroutine free_atom_counts_shells_in_its_set(error)
      !! The free atom's shells are those of the set the analysis projects on
      !!
      !! Lithium is where two shipped sets disagree: the transcribed table
      !! gives it 1s and 2s, the full-valence `aambs-x2c` adds the 2p. The
      !! counts and the shells used to be read from the default set whatever
      !! the analysis was built on, so a molecule analysed on a full-valence
      !! set met a free atom with fewer orbitals than its own atom.
      !!
      !! Unrestricted lithium leaves 2p empty, and a free atom whose density
      !! does not define a shell is refused; that refusal is what shows the
      !! provider asked the named set, since on the default set the same atom
      !! solves.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: LIH_Z(2) = [3, 1]
      character(len=2), parameter :: LIH_SYM(2) = ["Li", "H "]
      real(dp), parameter :: LIH(3, 2) = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                                                  0.0_dp, 0.0_dp, 3.0_dp], [3, 2])
      type(czt_molecule_t) :: mol, atom_mol
      type(uhf_free_atom_t) :: provider, full_valence
      type(free_atom_t) :: atom
      type(error_t) :: err
      integer, allocatable :: shell_l(:)

      call minimal_shells(3, shell_l, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, size(shell_l) == 2, &
                 "lithium has 1s and 2s in the transcribed table")
      if (allocated(error)) return
      call minimal_shells(3, shell_l, err, "aambs-x2c")
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, size(shell_l) == 3, &
                 "lithium has 1s, 2s and 2p in the full-valence set")
      if (allocated(error)) return
      call check(error, all(shell_l == [0, 0, 1]), &
                 "the full-valence set's third lithium shell should be a p")
      if (allocated(error)) return

      call build_czt_molecule(LIH_Z, LIH_SYM, LIH, "sto-3g", mol, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call mol%atom_subset(1, atom_mol, err)
      call provider%solve(atom_mol, 3, atom, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, atom%n_core == 1 .and. atom%n_valence == 1, &
                 "on the default set lithium is one core and one valence orbital")
      if (allocated(error)) return

      full_valence%minimal_basis = "aambs-x2c"
      call full_valence%solve(atom_mol, 3, atom, err)
      call check(error, err%has_error(), &
                 "lithium's empty 2p should have been refused on a full-valence set")
      if (allocated(error)) return
      call check(error, index(err%get_message(), "angular momentum 1") > 0, &
                 "the refusal should name the shell the density does not define: "// &
                 err%get_message())
      call mol%destroy()
      call atom_mol%destroy()
   end subroutine free_atom_counts_shells_in_its_set

   subroutine split_runs_on_a_named_set(error)
      !! The adaptation split on a set other than the default adds up the same way
      !!
      !! Water on `aambs-nr`, whose counts are the default's and whose shells
      !! are not: every lookup inside the resolution and its free atoms goes
      !! to the named set, and the rows still sum to the energy of formation.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(ieda_formation_t) :: formation
      type(error_t) :: err

      call build_czt_molecule(WATER_Z, WATER_SYM, WATER, "6-31g", mol, err)
      call run_czt_rhf(mol, 10, 300, 1.0e-13_dp, 1.0e-10_dp, .false., scf, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call run_quao_analysis(mol, WATER_Z, WATER_SYM, WATER, scf%orbitals, 10, err, &
                             verbose=.false., minimal_basis="aambs-nr", &
                             adaptation_split=.true., formation_table=formation)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, formation%available, "the resolution on aambs-nr did not run")
      if (allocated(error)) return
      call check(error, sum(formation%rows(IEDA_ENERGY_COLUMN, :)), &
                 formation%energy - sum(formation%free_energy), thr=TOL_IDENTITY, &
                 more="the rows on aambs-nr do not sum to the energy of formation")
      call mol%destroy()
   end subroutine split_runs_on_a_named_set

   subroutine free_atom_refuses_cartesian_d(error)
      !! Six Cartesian d functions hold an s, so the shell cannot be averaged
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol, atom_mol
      type(uhf_free_atom_t) :: provider
      type(free_atom_t) :: atom
      type(error_t) :: err

      call build_czt_molecule(WATER_Z, WATER_SYM, WATER, "6-31g*", mol, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, mol%cartesian, "6-31G* is expected to be Cartesian here")
      if (allocated(error)) return
      call mol%atom_subset(1, atom_mol, err)
      call provider%solve(atom_mol, 8, atom, err)
      call check(error, err%has_error(), &
                 "a Cartesian d shell should have been refused by name")
      if (allocated(error)) return
      call check(error, index(err%get_message(), "Cartesian") > 0, &
                 "the refusal should say what it is refusing")
      call mol%destroy()
      call atom_mol%destroy()
   end subroutine free_atom_refuses_cartesian_d

   ! -------------------------------------------------------------------------
   ! the table
   ! -------------------------------------------------------------------------

   subroutine check_rows(error, formation, reference, where)
      type(error_type), allocatable, intent(out) :: error
      type(ieda_formation_t), intent(in) :: formation
      real(dp), intent(in) :: reference(IEDA_N_COLUMNS, IEDA_N_ROWS)
      character(len=*), intent(in) :: where

      character(len=*), parameter :: COLUMN(IEDA_N_COLUMNS) = ["E", "T", "V"]
      character(len=2) :: row_text
      integer :: row, col

      do row = 1, IEDA_N_ROWS
         do col = 1, IEDA_N_COLUMNS
            write (row_text, "(i0)") row
            call check(error, formation%rows(col, row), reference(col, row), &
                       thr=TOL_REFERENCE, &
                       more=where//": "//COLUMN(col)//" of row "//trim(row_text))
            if (allocated(error)) return
         end do
      end do
   end subroutine check_rows

   subroutine hydrogen_matches_the_reference(error)
      !! H2 in 6-31G against the independent implementation
      !!
      !! The smallest case with every row but the promotion in it. One
      !! electron on an atom has nothing to promote, and that row is zero to
      !! rounding rather than to a tolerance.
      type(error_type), allocatable, intent(out) :: error

      type(ieda_formation_t) :: formation
      type(error_t) :: err

      call analyse(H2_Z, H2_SYM, H2, "6-31g", formation, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, formation%available, "the resolution did not run")
      if (allocated(error)) return

      call check(error, formation%energy, H2_E_PSI, thr=TOL_REFERENCE, more="E(Psi)")
      if (allocated(error)) return
      call check(error, formation%energy_no_sharing, H2_E_ZERO, thr=TOL_REFERENCE, &
                 more="E(Psi0)")
      if (allocated(error)) return
      call check(error, formation%neutral_weight, H2_WEIGHT, thr=TOL_REFERENCE, &
                 more="the weight of the neutral determinants")
      if (allocated(error)) return
      call check(error, formation%free_energy(1), H_FREE_631G, thr=TOL_REFERENCE, &
                 more="the free hydrogen atom")
      if (allocated(error)) return
      call check_rows(error, formation, H2_ROWS, "H2")
      if (allocated(error)) return
      call check(error, maxval(abs(formation%rows(:, IEDA_ROW_PROMOTION))), 0.0_dp, &
                 thr=TOL_IDENTITY, more="one electron has no configuration to promote")
      if (allocated(error)) return
      ! What the paper is about, in its smallest instance: bonding is the
      ! kinetic interference, and the potential interference is nearly nil.
      call check(error, formation%rows(IEDA_KINETIC_COLUMN, IEDA_ROW_INTERFERENCE) < -0.5_dp, &
                 "the kinetic interference should be strongly bonding")
   end subroutine hydrogen_matches_the_reference

   subroutine water_matches_the_reference(error)
      !! Water in 6-31G against the independent implementation
      !!
      !! A core, lone pairs, a polar bond and two atoms of one element: the
      !! rows, the three steps on oxygen and on a hydrogen with the potential
      !! divided, and oxygen's steps by shell.
      type(error_type), allocatable, intent(out) :: error

      type(ieda_formation_t) :: formation
      type(error_t) :: err
      real(dp) :: got(4)
      integer :: k, shell

      call analyse(WATER_Z, WATER_SYM, WATER, "6-31g", formation, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, formation%available, "the resolution did not run")
      if (allocated(error)) return

      call check(error, formation%energy, WATER_E_PSI, thr=TOL_REFERENCE, more="E(Psi)")
      if (allocated(error)) return
      call check(error, formation%energy_no_sharing, WATER_E_ZERO, thr=TOL_REFERENCE, &
                 more="E(Psi0)")
      if (allocated(error)) return
      call check(error, formation%free_energy(1), O_FREE_631G, thr=TOL_REFERENCE, &
                 more="the free oxygen atom")
      if (allocated(error)) return
      call check_rows(error, formation, WATER_ROWS, "water")
      if (allocated(error)) return

      do k = 1, IEDA_N_STEPS
         got = step_columns(formation%atom_steps(:, :, k, 1))
         call check(error, maxval(abs(got - WATER_O_STEPS(:, k))), 0.0_dp, &
                    thr=TOL_REFERENCE, more="a step on oxygen")
         if (allocated(error)) return
         got = step_columns(formation%atom_steps(:, :, k, 2))
         call check(error, maxval(abs(got - WATER_H_STEPS(:, k))), 0.0_dp, &
                    thr=TOL_REFERENCE, more="a step on a hydrogen")
         if (allocated(error)) return
         ! The two hydrogens are images of each other.
         call check(error, maxval(abs(formation%atom_steps(:, :, k, 2) &
                                      - formation%atom_steps(:, :, k, 3))), 0.0_dp, &
                    thr=1.0e-7_dp, more="the two hydrogens differ")
         if (allocated(error)) return
         do shell = 1, IEDA_N_SHELLS
            call check(error, sum(formation%atom_steps(:, shell, k, 1)), &
                       WATER_O_SHELLS(shell, k), thr=TOL_REFERENCE, &
                       more="a shell of a step on oxygen")
            if (allocated(error)) return
         end do
      end do
   end subroutine water_matches_the_reference

   subroutine potassium_fluoride_matches_the_reference(error)
      !! KF in def2-SVP against the independent implementation
      !!
      !! The case where the core is not the lowest orbitals: the fluorine 2s
      !! lies below the potassium 3p, so the ten lowest of the fourteen
      !! occupied orbitals are nine of potassium's ten core-shell orbitals
      !! and a valence orbital of fluorine. Counting the core from the bottom
      !! made that fluorine 2s core and left a potassium 3p in the valence
      !! space. The seven rows still summed to the energy of formation, and
      !! two of them read +17.2 and -18.4 hartree; the free atom's orbitals
      !! overlapped the atom's by 0.10.
      !!
      !! The core is now the orbitals with the most weight in the atoms' core
      !! shells, here and in the reference script, which had the same count.
      type(error_type), allocatable, intent(out) :: error

      type(ieda_formation_t) :: formation
      type(error_t) :: err

      call analyse(KF_Z, KF_SYM, KF, "def2-svp", formation, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, formation%available, "the resolution did not run")
      if (allocated(error)) return

      call check(error, formation%energy, KF_E_PSI, thr=TOL_REFERENCE, more="E(Psi)")
      if (allocated(error)) return
      call check(error, formation%energy_no_sharing, KF_E_ZERO, thr=TOL_REFERENCE, &
                 more="E(Psi0)")
      if (allocated(error)) return
      call check(error, formation%free_energy(1), K_FREE_DEF2SVP, thr=TOL_REFERENCE, &
                 more="the free potassium atom")
      if (allocated(error)) return
      call check(error, formation%free_energy(2), F_FREE_DEF2SVP, thr=TOL_REFERENCE, &
                 more="the free fluorine atom")
      if (allocated(error)) return
      call check_rows(error, formation, KF_ROWS, "KF")
      if (allocated(error)) return

      ! What the wrong core looked like, held apart from the reference: a
      ! free atom whose orbitals do not match the atom's, and rows an order
      ! of magnitude past anything a bond is worth.
      call check(error, formation%free_overlap > 0.9_dp, &
                 "the free atoms' orbitals should correspond to the atoms' own")
      if (allocated(error)) return
      call check(error, maxval(abs(formation%rows)) < 5.0_dp, &
                 "a row of the table is tens of hartree: the core is not the core")
   end subroutine potassium_fluoride_matches_the_reference

   subroutine core_is_chosen_by_projection_not_by_order(error)
      !! Handing the orbitals over with the core second changes nothing
      !!
      !! Water's two lowest orbitals exchanged: a determinant does not care
      !! what order its occupied orbitals come in, and the analysis used to,
      !! taking whichever came first as the oxygen 1s.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(ieda_formation_t) :: as_given, exchanged
      type(error_t) :: err
      real(dp), allocatable :: orbitals(:, :)

      call build_czt_molecule(WATER_Z, WATER_SYM, WATER, "6-31g", mol, err)
      call run_czt_rhf(mol, 10, 300, 1.0e-13_dp, 1.0e-10_dp, .false., scf, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return

      call run_quao_analysis(mol, WATER_Z, WATER_SYM, WATER, scf%orbitals, 10, err, &
                             verbose=.false., adaptation_split=.true., &
                             formation_table=as_given)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return

      orbitals = scf%orbitals
      orbitals(:, 1) = scf%orbitals(:, 2)
      orbitals(:, 2) = scf%orbitals(:, 1)
      call run_quao_analysis(mol, WATER_Z, WATER_SYM, WATER, orbitals, 10, err, &
                             verbose=.false., adaptation_split=.true., &
                             formation_table=exchanged)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, exchanged%available, "the resolution did not run")
      if (allocated(error)) return
      call check(error, maxval(abs(exchanged%rows - as_given%rows)), 0.0_dp, &
                 thr=TOL_IDENTITY, more="the table moved with the order of the orbitals")
      if (allocated(error)) return
      call check(error, maxval(abs(exchanged%atom_steps - as_given%atom_steps)), 0.0_dp, &
                 thr=TOL_IDENTITY, more="an atom's steps moved with the order of the orbitals")
      call mol%destroy()
   end subroutine core_is_chosen_by_projection_not_by_order

   subroutine mixed_core_and_valence_is_refused(error)
      !! Occupied orbitals that are half core and half valence have no core to set apart
      !!
      !! Water's two lowest orbitals rotated into each other by 45 degrees.
      !! The determinant is the same one, but neither orbital is the oxygen
      !! 1s, and the analysis takes the orbitals as given rather than rotate
      !! them: a correlated density's natural orbitals may not be rotated at
      !! all. It says so, where it used to take the first of the two as core.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(error_t) :: err
      real(dp), allocatable :: orbitals(:, :)

      call build_czt_molecule(WATER_Z, WATER_SYM, WATER, "6-31g", mol, err)
      call run_czt_rhf(mol, 10, 300, 1.0e-13_dp, 1.0e-10_dp, .false., scf, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return

      orbitals = scf%orbitals
      orbitals(:, 1) = (scf%orbitals(:, 1) + scf%orbitals(:, 2))/sqrt(2.0_dp)
      orbitals(:, 2) = (scf%orbitals(:, 1) - scf%orbitals(:, 2))/sqrt(2.0_dp)
      call run_quao_analysis(mol, WATER_Z, WATER_SYM, WATER, orbitals, 10, err, &
                             verbose=.false.)
      call check(error, err%has_error(), &
                 "orbitals that mix core and valence should have been refused")
      if (allocated(error)) return
      call check(error, index(err%get_message(), "do not divide") > 0, &
                 "the refusal should say the orbitals do not divide: "//err%get_message())
      call mol%destroy()
   end subroutine mixed_core_and_valence_is_refused

   subroutine methane_matches_the_reference(error)
      !! Methane in STO-3G against the independent implementation
      !!
      !! A carbon, whose promotion from s2p2 to four equivalent hybrids is the
      !! textbook case of the first row, and four atoms of one element around
      !! it. Also the case that caught the free atom converging on an excited
      !! configuration: the promotion row came out at -54 millihartree for
      !! ethane where the reference had +532.
      type(error_type), allocatable, intent(out) :: error

      type(ieda_formation_t) :: formation
      type(error_t) :: err
      real(dp) :: got(4)
      integer :: k, a

      call analyse(METHANE_Z, METHANE_SYM, METHANE, "sto-3g", formation, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, formation%available, "the resolution did not run")
      if (allocated(error)) return

      call check(error, formation%energy, METHANE_E_PSI, thr=TOL_REFERENCE, more="E(Psi)")
      if (allocated(error)) return
      call check(error, formation%energy_no_sharing, METHANE_E_ZERO, thr=TOL_REFERENCE, &
                 more="E(Psi0)")
      if (allocated(error)) return
      call check(error, formation%free_energy(1), C_FREE_STO3G, thr=TOL_REFERENCE, &
                 more="the free carbon atom")
      if (allocated(error)) return
      call check_rows(error, formation, METHANE_ROWS, "methane")
      if (allocated(error)) return
      do k = 1, IEDA_N_STEPS
         got = step_columns(formation%atom_steps(:, :, k, 1))
         call check(error, maxval(abs(got - METHANE_C_STEPS(:, k))), 0.0_dp, &
                    thr=TOL_REFERENCE, more="a step on carbon")
         if (allocated(error)) return
         do a = 3, 5
            call check(error, maxval(abs(formation%atom_steps(:, :, k, a) &
                                         - formation%atom_steps(:, :, k, 2))), 0.0_dp, &
                       thr=1.0e-7_dp, more="the four hydrogens differ")
            if (allocated(error)) return
         end do
      end do
      ! Promotion costs carbon energy and it pays in potential energy: the
      ! kinetic part falls as 2s gives way to 2p.
      call check(error, formation%rows(IEDA_ENERGY_COLUMN, IEDA_ROW_PROMOTION) > 0.0_dp .and. &
                 formation%rows(IEDA_KINETIC_COLUMN, IEDA_ROW_PROMOTION) < 0.0_dp, &
                 "promotion should raise the energy and lower the kinetic energy")
   end subroutine methane_matches_the_reference

   pure function step_columns(parts) result(row)
      !! (E, T, V_ne, V_ee) of one step on one atom
      real(dp), intent(in) :: parts(IEDA_N_PARTS, IEDA_N_SHELLS)
      real(dp) :: row(4)

      row(2) = sum(parts(IEDA_KINETIC, :))
      row(3) = sum(parts(IEDA_NUCLEAR, :))
      row(4) = sum(parts(IEDA_REPULSION, :))
      row(1) = sum(row(2:4))
   end function step_columns

   subroutine water_identities_hold(error)
      !! Everything that has to add up, adds up
      !!
      !! In STO-3G, a different basis from the reference test, so the two do
      !! not stand or fall together.
      type(error_type), allocatable, intent(out) :: error

      type(ieda_formation_t) :: formation
      type(error_t) :: err
      real(dp) :: total(IEDA_N_COLUMNS), step_sum(IEDA_N_COLUMNS)
      integer :: a, k, row

      call analyse(WATER_Z, WATER_SYM, WATER, "sto-3g", formation, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return

      ! The seven rows are the energy of formation.
      total = sum(formation%rows, dim=2)
      call check(error, total(IEDA_ENERGY_COLUMN), &
                 formation%energy - sum(formation%free_energy), thr=TOL_IDENTITY, &
                 more="the rows do not sum to the energy of formation")
      if (allocated(error)) return
      call check(error, maxval(abs(total - formation%formation)), 0.0_dp, thr=TOL_EXACT, &
                 more="the stored total is not the sum of the rows")
      if (allocated(error)) return

      ! Eqs 6.1 and 6.2.
      call check(error, formation%no_sharing(IEDA_ENERGY_COLUMN), &
                 formation%energy_no_sharing - sum(formation%free_energy), &
                 thr=TOL_IDENTITY, more="rows one to four are not E(Psi0) less the atoms")
      if (allocated(error)) return
      call check(error, formation%sharing(IEDA_ENERGY_COLUMN), &
                 formation%energy - formation%energy_no_sharing, thr=TOL_IDENTITY, &
                 more="rows five to seven are not E(Psi) less E(Psi0)")
      if (allocated(error)) return

      ! Kinetic and potential make the energy, row by row; the Coulombic rows
      ! have no kinetic part at all.
      do row = 1, IEDA_N_ROWS
         call check(error, formation%rows(IEDA_KINETIC_COLUMN, row) &
                    + formation%rows(IEDA_POTENTIAL_COLUMN, row), &
                    formation%rows(IEDA_ENERGY_COLUMN, row), thr=TOL_EXACT, &
                    more="T + V is not E in a row")
         if (allocated(error)) return
      end do
      call check(error, abs(formation%rows(IEDA_KINETIC_COLUMN, IEDA_ROW_COULOMB)) &
                 + abs(formation%rows(IEDA_KINETIC_COLUMN, IEDA_ROW_SHARING_COULOMB)), &
                 0.0_dp, thr=TOL_EXACT, more="a Coulombic row has a kinetic part")
      if (allocated(error)) return

      ! Each atom's three steps take its free atom to its quasi-atom, and the
      ! quasi-atom's energy here comes from the molecule's resolution while
      ! the steps come from the one-atom expression.
      do a = 1, 3
         call check(error, sum(formation%atom_steps(:, :, :, a)), &
                    formation%quasi_atom_energy(a) - formation%free_energy(a), &
                    thr=TOL_IDENTITY, &
                    more="an atom's steps do not reach its quasi-atom")
         if (allocated(error)) return
      end do

      ! The atoms' steps are the first three rows; valence, core-valence and
      ! core are the step.
      do k = 1, IEDA_N_STEPS
         step_sum(IEDA_KINETIC_COLUMN) = sum(formation%atom_steps(IEDA_KINETIC, :, k, :))
         step_sum(IEDA_POTENTIAL_COLUMN) = &
            sum(formation%atom_steps(IEDA_NUCLEAR:IEDA_REPULSION, :, k, :))
         step_sum(IEDA_ENERGY_COLUMN) = sum(formation%atom_steps(:, :, k, :))
         call check(error, maxval(abs(step_sum - formation%rows(:, k))), 0.0_dp, &
                    thr=TOL_EXACT, more="a row is not the sum of its atoms' steps")
         if (allocated(error)) return
      end do
      call check(error, sum(formation%atom_steps(:, IEDA_VALENCE, :, :)) &
                 + sum(formation%atom_steps(:, IEDA_CORE_VALENCE, :, :)) &
                 + sum(formation%atom_steps(:, IEDA_CORE, :, :)), &
                 sum(formation%rows(IEDA_ENERGY_COLUMN, 1:IEDA_N_STEPS)), thr=TOL_EXACT, &
                 more="the shells do not sum to the steps")
      if (allocated(error)) return

      ! Hydrogen has no core: nothing in its core or core-valence shells, no
      ! electron repulsion with one electron, and nothing to promote.
      call check(error, maxval(abs(formation%atom_steps(:, IEDA_CORE_VALENCE:IEDA_CORE, :, 2))), &
                 0.0_dp, thr=TOL_EXACT, more="hydrogen was given a core")
      if (allocated(error)) return
      call check(error, maxval(abs(formation%atom_steps(IEDA_REPULSION, :, :, 2))), 0.0_dp, &
                 thr=TOL_IDENTITY, more="one electron repels itself")
      if (allocated(error)) return
      call check(error, maxval(abs(formation%atom_steps(:, :, IEDA_ROW_PROMOTION, 2))), &
                 0.0_dp, thr=TOL_IDENTITY, more="hydrogen was promoted")
      if (allocated(error)) return

      ! The exclusion leaves a core that overlaps no other core where it was.
      call check(error, maxval(abs(formation%atom_steps(:, IEDA_CORE, IEDA_ROW_EXCLUSION, 1))), &
                 0.0_dp, thr=TOL_IDENTITY, more="exclusion moved the only core orbital")
      if (allocated(error)) return

      ! The physics the signs carry: the atoms pay, sharing returns more.
      call check(error, formation%no_sharing(IEDA_ENERGY_COLUMN) > 0.0_dp .and. &
                 formation%sharing(IEDA_ENERGY_COLUMN) < 0.0_dp .and. &
                 formation%formation(IEDA_ENERGY_COLUMN) < 0.0_dp, &
                 "no sharing should be antibonding, sharing bonding and the molecule bound")
      if (allocated(error)) return
      call check(error, formation%rows(IEDA_ENERGY_COLUMN, IEDA_ROW_EXCLUSION) > 0.0_dp .and. &
                 formation%rows(IEDA_KINETIC_COLUMN, IEDA_ROW_EXCLUSION) > 0.0_dp, &
                 "exclusion should raise the energy through the kinetic energy")
      if (allocated(error)) return
      call check(error, formation%rows(IEDA_KINETIC_COLUMN, IEDA_ROW_INTERFERENCE) < 0.0_dp .and. &
                 formation%rows(IEDA_POTENTIAL_COLUMN, IEDA_ROW_INTERFERENCE) > 0.0_dp, &
                 "interference should lower the kinetic and raise the potential energy")
   end subroutine water_identities_hold

   subroutine far_atoms_leave_nothing(error)
      !! Two hydrogen atoms forty bohr apart: every row is zero
      !!
      !! In a minimal basis, where the molecule's orbitals have no freedom to
      !! be anything but the atoms'. The full valence wave function is then
      !! two neutral atoms exactly, `Psi0` is `Psi`, and there is nothing to
      !! promote, deform, exclude, attract or share.
      type(error_type), allocatable, intent(out) :: error

      type(ieda_formation_t) :: formation
      type(error_t) :: err

      call analyse(H2_Z, H2_SYM, H2_FAR, "sto-3g", formation, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, maxval(abs(formation%rows)), 0.0_dp, thr=1.0e-8_dp, &
                 more="separated atoms left something in the table")
      if (allocated(error)) return
      call check(error, formation%neutral_weight, 1.0_dp, thr=1.0e-8_dp, &
                 more="separated atoms should be neutral")
      if (allocated(error)) return
      call check(error, formation%adapted_overlap, 1.0_dp, thr=1.0e-8_dp, &
                 more="with nothing to be orthogonal to, the adapted orbital is the QUAO")
      if (allocated(error)) return
      call check(error, formation%free_overlap, 1.0_dp, thr=1.0e-8_dp, &
                 more="and both are the free atom's")
   end subroutine far_atoms_leave_nothing

   subroutine provider_is_swappable(error)
      !! A different free atom moves what depends on it and nothing else
      !!
      !! The second provider is the first with a tenth of a hartree added to
      !! the valence kinetic energy of every free atom. The promotion row is
      !! measured from the free atom, so it falls by that much per atom in E
      !! and T; no other row has the free atom's energy in it, and the report
      !! names the provider it was given.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: SHIFT = 0.1_dp
      type(ieda_formation_t) :: plain, shifted
      type(shifted_free_atom_t) :: provider
      type(error_t) :: err
      real(dp) :: moved(IEDA_N_COLUMNS, IEDA_N_ROWS)

      call analyse(H2_Z, H2_SYM, H2, "6-31g", plain, err)
      provider%shift = SHIFT
      call analyse(H2_Z, H2_SYM, H2, "6-31g", shifted, err, provider=provider)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return

      moved = shifted%rows - plain%rows
      call check(error, moved(IEDA_ENERGY_COLUMN, IEDA_ROW_PROMOTION), -2.0_dp*SHIFT, &
                 thr=TOL_IDENTITY, more="the promotion row did not follow the free atom")
      if (allocated(error)) return
      call check(error, moved(IEDA_KINETIC_COLUMN, IEDA_ROW_PROMOTION), -2.0_dp*SHIFT, &
                 thr=TOL_IDENTITY, more="nor its kinetic part")
      if (allocated(error)) return
      call check(error, maxval(abs(moved(:, IEDA_ROW_ORBITAL:IEDA_ROW_INTERFERENCE))), 0.0_dp, &
                 thr=TOL_IDENTITY, more="a row that does not involve the free atom moved")
      if (allocated(error)) return
      call check(error, shifted%free_energy(1) - plain%free_energy(1), SHIFT, &
                 thr=TOL_IDENTITY)
      if (allocated(error)) return
      call check(error, index(shifted%free_atom, "a test's free atom") > 0 .and. &
                 index(plain%free_atom, "unrestricted Hartree-Fock") > 0, &
                 "each resolution should name the free atom it used")
   end subroutine provider_is_swappable

   subroutine refuses_a_charged_molecule(error)
      !! An energy of formation from neutral atoms is defined for a neutral molecule
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(ieda_formation_t) :: formation
      type(error_t) :: err

      call build_czt_molecule(WATER_Z, WATER_SYM, WATER, "sto-3g", mol, err)
      call run_czt_rhf(mol, 10, 300, 1.0e-12_dp, 1.0e-10_dp, .false., scf, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return

      call run_quao_analysis(mol, WATER_Z, WATER_SYM, WATER, scf%orbitals, 8, err, &
                             verbose=.false., adaptation_split=.true., &
                             formation_table=formation)
      call check(error, err%has_error(), "a charged molecule should have been refused")
      if (allocated(error)) return
      call check(error, index(err%get_message(), "neutral") > 0, &
                 "the refusal should say what it is refusing")
      if (allocated(error)) return
      call check(error,.not. formation%available, &
                 "a refused resolution must not be marked available")
      call mol%destroy()
   end subroutine refuses_a_charged_molecule

   ! -------------------------------------------------------------------------
   ! what the deck alone decides is refused by the bridge, before any SCF
   ! -------------------------------------------------------------------------

   subroutine small_fragment(atomic_numbers, coordinates, charge, multiplicity, fragment)
      !! A fragment of a few atoms, as the driver would hand it to the bridge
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
   end subroutine small_fragment

   subroutine expect_bridge_refusal(settings, fragment, says, error, mcscf)
      !! The bridge turns the run away with an error naming every word in `says`
      !!
      !! An error on the result, which is what stops a run with a non-zero
      !! exit, and not the warning an analysis that fails after the SCF
      !! leaves in the log. The energy must not have been computed: the
      !! refusal is meant to come before any SCF.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      character(len=*), intent(in) :: says(:)
      type(error_type), allocatable, intent(out) :: error
      logical, intent(in), optional :: mcscf

      type(calculation_result_t) :: result
      logical :: multiconfigurational
      integer :: i

      multiconfigurational = .false.
      if (present(mcscf)) multiconfigurational = mcscf
      if (multiconfigurational) then
         call run_czt_mcscf(settings, fragment, result)
      else
         call run_czt_hf(settings, fragment, result)
      end if
      call check(error, result%has_error, "the bridge ran a deck it should refuse: "// &
                 trim(says(1)))
      if (allocated(error)) return
      call check(error,.not. result%has_energy, &
                 "the refusal came after an energy had been computed: "//trim(says(1)))
      if (allocated(error)) return
      do i = 1, size(says)
         call check(error, index(result%error%get_message(), trim(says(i))) > 0, &
                    "the refusal does not say '"//trim(says(i))//"': "// &
                    result%error%get_message())
         if (allocated(error)) return
      end do
      call result%destroy()
   end subroutine expect_bridge_refusal

   subroutine bridge_refuses_the_split_before_the_scf(error)
      !! A charge, a potential, Cartesian d and a bad CI route, each by name
      !!
      !! All four used to reach the analysis, which refused them after the
      !! SCF; the bridge logged that as a warning and the run exited cleanly
      !! with no table.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: HI_Z(2) = [1, 53]
      real(dp), parameter :: HI(3, 2) = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                                                 0.0_dp, 0.0_dp, 3.04_dp], [3, 2])
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment

      settings%basis_set = "6-31g"
      settings%bonding_analysis = "gms_quao"
      settings%bonding_adaptation_split = .true.

      ! Water with two electrons taken off: closed shell, and charged.
      call small_fragment(WATER_Z, WATER, 2, 1, fragment)
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "adaptation_split", &
                                  "carries a charge of 2", "neutral"], error)
      if (allocated(error)) return

      ! Six Cartesian d functions hold an s, so the free atom has no shells.
      call small_fragment(WATER_Z, WATER, 0, 1, fragment)
      settings%basis_set = "6-31g*"
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "adaptation_split", "Cartesian d"], &
                                 error)
      if (allocated(error)) return
      settings%basis_set = "6-31g"

      ! A route nobody implements. The schema catches the spelling in a deck;
      ! a caller through the C or Python interface never passes the schema.
      settings%bonding_no_sharing_ci = "davidson"
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "no_sharing_ci", "davidson"], error)
      if (allocated(error)) return
      settings%bonding_no_sharing_ci = ""

      ! An element past krypton, all-electron: its free atom has not been held
      ! to a reference, and the split would take its energy as it came.
      call small_fragment(HI_Z, HI, 0, 1, fragment)
      settings%basis_set = "sto-3g"
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "adaptation_split", "Z=53", &
                                  "krypton"], error)
      if (allocated(error)) return

      ! An effective core potential: named as one, and not as a charge, which
      ! is what the electron count alone would say of neutral HI.
      settings%basis_set = "def2-svp"
      settings%ecp_set = "def2-ecp"
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "adaptation_split", &
                                  "effective core potential"], error)
      if (allocated(error)) return

      ! And the tables alone are refused with one too: the minimal basis is
      ! all-electron, so its core shells count orbitals that are not there.
      settings%bonding_adaptation_split = .false.
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "properties.bonding_analysis", &
                                  "effective core potential", "all-electron"], error)
   end subroutine bridge_refuses_the_split_before_the_scf

   subroutine bridge_refuses_the_resolution_by_environment(error)
      !! A relaxed density, a continuum and chain-of-spheres exchange
      !!
      !! Each of the three energy tables -- `energy_decomposition`,
      !! `no_sharing`, `adaptation_split` -- is refused under each. The
      !! no-sharing analysis on its own switches the atom and atom-pair tables
      !! on inside the analysis, and used to get past the continuum's and the
      !! chain-of-spheres refusal because they tested the other two flags.
      type(error_type), allocatable, intent(out) :: error

      character(len=*), parameter :: KEYS(3) = [character(len=20) :: &
                                                "energy_decomposition", "no_sharing", &
                                                "adaptation_split"]
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      integer :: k

      call small_fragment(WATER_Z, WATER, 0, 1, fragment)
      ! The keys go into the constructors below untrimmed: gfortran 13 frees
      ! an invalid pointer for a `trim()` inside a typed character array
      ! constructor, and the helper trims each word itself.
      do k = 1, size(KEYS)
         call one_table(k, settings)
         settings%properties_density = "relaxed"
         call expect_bridge_refusal(settings, fragment, &
                                    [character(len=48) :: KEYS(k), &
                                     "properties.density 'relaxed'"], error)
         if (allocated(error)) return

         call one_table(k, settings)
         settings%pcm%enabled = .true.
         call expect_bridge_refusal(settings, fragment, &
                                    [character(len=48) :: KEYS(k), "keywords.pcm"], &
                                    error)
         if (allocated(error)) return

         call one_table(k, settings)
         settings%density_fitting = .true.
         settings%cosx = .true.
         call expect_bridge_refusal(settings, fragment, &
                                    [character(len=48) :: KEYS(k), &
                                     "chain-of-spheres"], error)
         if (allocated(error)) return
      end do

   contains

      subroutine one_table(which, fresh)
         !! Default settings asking for the bonding analysis and one energy table
         integer, intent(in) :: which
         type(cuest_scf_settings_t), intent(out) :: fresh

         fresh%basis_set = "6-31g"
         fresh%bonding_analysis = "gms_quao"
         fresh%bonding_energy = which == 1
         fresh%bonding_no_sharing = which == 2
         fresh%bonding_adaptation_split = which == 3
      end subroutine one_table
   end subroutine bridge_refuses_the_resolution_by_environment

   subroutine bridge_refuses_a_set_that_cannot_take_the_molecule(error)
      !! A minimal basis that is not there, and one without one of the elements
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: HBR_Z(2) = [1, 35]
      real(dp), parameter :: HBR(3, 2) = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                                                  0.0_dp, 0.0_dp, 2.672_dp], [3, 2])
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment

      settings%basis_set = "sto-3g"
      settings%bonding_analysis = "gms_quao"

      call small_fragment(WATER_Z, WATER, 0, 1, fragment)
      settings%bonding_minimal_basis = "no-such-set"
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "no-such-set", &
                                  "properties.bonding_analysis.minimal_basis"], error)
      if (allocated(error)) return

      ! The correlated sets stop at argon.
      call small_fragment(HBR_Z, HBR, 0, 1, fragment)
      settings%bonding_minimal_basis = "caambs"
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "caambs", "Z = 35", &
                                  "properties.bonding_analysis.minimal_basis"], error)
   end subroutine bridge_refuses_a_set_that_cannot_take_the_molecule

   subroutine bridge_refuses_an_open_shell_reference(error)
      !! A triplet with an even electron count, which the counting let through
      !!
      !! The analysis refuses an odd electron count and nothing else, so
      !! triplet water reached it with ten electrons and had its five alpha
      !! orbitals read as five doubly occupied ones. The bridge knows the
      !! reference is unrestricted and refuses on that. A restricted open
      !! shell is analysed: `test_mqc_open_shell_bonding`.
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment

      settings%basis_set = "sto-3g"
      settings%bonding_analysis = "gms_quao"

      call small_fragment(WATER_Z, WATER, 0, 3, fragment)
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "properties.bonding_analysis", &
                                  "unrestricted", "closed-shell"], error)
      if (allocated(error)) return
      settings%bonding_adaptation_split = .true.
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "properties.bonding_analysis", &
                                  "unrestricted"], error)
      if (allocated(error)) return
      settings%bonding_adaptation_split = .false.

      ! A doublet is the same refusal, and no longer a warning after its SCF.
      call small_fragment(WATER_Z, WATER, 1, 2, fragment)
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "properties.bonding_analysis", &
                                  "unrestricted"], error)
   end subroutine bridge_refuses_an_open_shell_reference

   subroutine open_shell_term_keeps_its_energy(error)
      !! An open-shell fragment of an expansion loses its analysis, not the run
      !!
      !! The same doublet that is refused as a molecule. As a term it used to
      !! stop the expansion from inside, after other terms had finished.
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result

      settings%basis_set = "sto-3g"
      settings%bonding_analysis = "gms_quao"
      settings%bonding_no_sharing = .true.
      call small_fragment(WATER_Z, WATER, 1, 2, fragment)
      fragment%local_to_global = [0, 1, 2]
      call run_czt_hf(settings, fragment, result)
      call check(error,.not. result%has_error, "an open-shell term must not fail: "// &
                 result%error%get_message())
      if (allocated(error)) return
      call check(error, result%has_energy .and. .not. result%has_quao_rows, &
                 "an open-shell term should carry its energy and no bonding rows")
   end subroutine open_shell_term_keeps_its_energy

   subroutine unrestricted_closed_shell_is_analysed(error)
      !! `model.unrestricted` on water converges the closed shell, and gives its table
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: restricted, unrestricted

      settings%basis_set = "sto-3g"
      settings%bonding_analysis = "gms_quao"
      settings%bonding_adaptation_split = .true.
      call small_fragment(WATER_Z, WATER, 0, 1, fragment)
      call run_czt_hf(settings, fragment, restricted)
      settings%unrestricted = .true.
      call run_czt_hf(settings, fragment, unrestricted)
      call check(error, restricted%formation_resolution%available .and. &
                 unrestricted%formation_resolution%available, &
                 "water should be resolved from either reference")
      if (allocated(error)) return
      call check(error, maxval(abs(unrestricted%formation_resolution%rows &
                                   - restricted%formation_resolution%rows)), 0.0_dp, &
                 thr=TOL_REFERENCE, more="the unrestricted closed shell has another table")
      if (allocated(error)) return

      call check(error, abs(unrestricted%energy%scf - restricted%energy%scf) < 1.0e-8_dp, &
                 "water's unrestricted solution is not the restricted one")
   end subroutine unrestricted_closed_shell_is_analysed

   subroutine lowest_singlet_is_resolved_in_c2(error)
      !! C2, where one starting determinant leads the CI to an excited triplet
      !!
      !! The lowest diagonal element belongs to an open-shell determinant of
      !! another symmetry than the ground state's. A CI started there stays in
      !! that symmetry and converges, to a residual of 1e-10, on its lowest
      !! root: a triplet 44.7 millihartree above the lowest singlet. Both
      !! routes to the expansion have to reach that singlet, and the reference
      !! is the whole CI matrix diagonalised.
      type(error_type), allocatable, intent(out) :: error

      call check_lowest_singlet([6, 6], ["C ", "C "], 1.243_dp, C2_E_SCF, C2_E_PSI, C2_ROWS, &
                                "C2", error)
   end subroutine lowest_singlet_is_resolved_in_c2

   subroutine oxygen_singlet_is_resolved(error)
      !! O2 given as a singlet has a triplet below it, and the singlet is resolved
      type(error_type), allocatable, intent(out) :: error

      call check_lowest_singlet([8, 8], ["O ", "O "], 1.2075_dp, O2_E_SCF, O2_E_PSI, O2_ROWS, &
                                "O2", error)
   end subroutine oxygen_singlet_is_resolved

   subroutine check_lowest_singlet(atomic_numbers, symbols, distance, e_scf, e_psi, rows, &
                                   label, error)
      !! A diatomic in def2-SVP by both `no_sharing_ci` routes, against the reference
      integer, intent(in) :: atomic_numbers(2)
      character(len=2), intent(in) :: symbols(2)
      real(dp), intent(in) :: distance   !! Angstrom
      real(dp), intent(in) :: e_scf, e_psi, rows(IEDA_N_COLUMNS, IEDA_N_ROWS)
      character(len=*), intent(in) :: label
      type(error_type), allocatable, intent(out) :: error

      character(len=9), parameter :: ROUTES(2) = ["transform", "resolve  "]
      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(ieda_formation_t) :: formation
      type(error_t) :: err
      real(dp) :: coordinates(3, 2)
      integer :: k

      coordinates = 0.0_dp
      coordinates(3, 2) = to_bohr(distance)
      call build_czt_molecule(atomic_numbers, symbols, coordinates, "def2-svp", mol, err)
      ! Not from the routine's default, Wolfsberg-Helmholz: C2 converges to
      ! another determinant, whose valence space has other singlets.
      call run_czt_rhf(mol, sum(atomic_numbers), 300, 1.0e-13_dp, 1.0e-10_dp, .false., &
                       scf, err, guess=SCF_GUESS_CORE)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, scf%energy, e_scf, thr=1.0e-8_dp, &
                 more=label//"'s reference is another determinant than the script's")
      if (allocated(error)) return
      do k = 1, size(ROUTES)
         call run_quao_analysis(mol, atomic_numbers, symbols, coordinates, scf%orbitals, &
                                sum(atomic_numbers), err, verbose=.false., &
                                adaptation_split=.true., no_sharing_ci=ROUTES(k), &
                                formation_table=formation)
         call check(error,.not. err%has_error(), err%get_message())
         if (allocated(error)) return
         call check(error, formation%s_squared, 0.0_dp, thr=1.0e-8_dp, &
                    more=label//" by "//trim(ROUTES(k))//" is not a singlet")
         if (allocated(error)) return
         call check(error, formation%energy, e_psi, thr=TOL_REFERENCE, &
                    more=label//" by "//trim(ROUTES(k))//" is not its lowest singlet")
         if (allocated(error)) return
         call check_rows(error, formation, rows, label//" by "//trim(ROUTES(k)))
         if (allocated(error)) return
      end do
      call mol%destroy()
   end subroutine check_lowest_singlet

   subroutine mcscf_bridge_refuses_before_its_reference(error)
      !! The multiconfigurational route asks the same question at the same point
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment

      settings%basis_set = "sto-3g"
      settings%bonding_analysis = "gms_quao"
      settings%bonding_adaptation_split = .true.
      call small_fragment(WATER_Z, WATER, 2, 1, fragment)
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "adaptation_split", &
                                  "carries a charge of 2"], error, mcscf=.true.)
      if (allocated(error)) return

      ! A set made with another Hamiltonian than the molecule's.
      settings%bonding_adaptation_split = .false.
      call small_fragment(WATER_Z, WATER, 0, 1, fragment)
      settings%bonding_minimal_basis = "aambs-x2c"
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "aambs-x2c", "sf-X2C-1e", &
                                  "properties.bonding_analysis.minimal_basis"], error, &
                                 mcscf=.true.)
      if (allocated(error)) return

      ! A relaxed density is closed-shell RI-MP2's. Asked for here it was
      ! accepted and read by nothing, where every other method without one
      ! is told so.
      settings%bonding_minimal_basis = ""
      settings%properties_density = "relaxed"
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "properties.density 'relaxed'", &
                                  "multiconfigurational", "ri-mp2"], error, mcscf=.true.)
   end subroutine mcscf_bridge_refuses_before_its_reference

   subroutine analyse_restricted(holes, formation, err, expanded)
      !! Water's lone-pair partition, its CI, and the confined analysis
      integer, intent(in) :: holes
      type(ieda_formation_t), intent(out) :: formation
      type(error_t), intent(inout) :: err
      type(ieda_formation_t), intent(out), optional :: expanded
         !! The same wave function, not another convergence of it, handed over
         !! as the complete space's rectangle with the partition beside it: the
         !! localization is then confined exactly as it is for the flat vector,
         !! and everything after runs on the 225 determinants of the complete
         !! space.

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(avas_result_t) :: valence
      type(casci_result_t) :: ci
      type(valence_wavefunction_t) :: offered
      real(dp), allocatable :: natural(:, :), occupations(:)
      integer, allocatable :: first(:), low(:), high(:)
      type(partition_windows_t) :: windows
      integer :: pairs

      call build_czt_molecule(WATER_Z, WATER_SYM, WATER, "6-31g", mol, err)
      call run_czt_rhf(mol, 10, 300, 1.0e-13_dp, 1.0e-10_dp, .false., scf, err)
      call valence_select(mol, WATER_Z, WATER_SYM, WATER, scf%orbitals, 10, valence, err)
      call lone_pair_partition(mol, WATER_Z, WATER_SYM, WATER, holes, valence, windows, err)
      if (err%has_error()) return
      first = windows%first_orbital
      low = windows%min_electrons
      high = windows%max_electrons
      pairs = valence%n_active_electrons/2
      call run_czt_ormas_ci(mol, valence%orbitals, valence%n_inactive, valence%n_active, &
                            pairs, pairs, first, low, high, ci, err, tolerance=1.0e-10_dp)
      call natural_orbitals(valence%orbitals, valence%n_inactive, valence%n_active, ci%dm1, &
                            natural, occupations, err)
      if (err%has_error()) return

      offered%n_inactive = valence%n_inactive
      offered%n_active = valence%n_active
      offered%n_alpha = pairs
      offered%n_beta = pairs
      offered%energy = ci%energy
      offered%orbitals = valence%orbitals(:, valence%n_inactive + 1: &
                                          valence%n_inactive + valence%n_active)
      offered%ormas = ci%ormas
      offered%ci_flat = ci%ci_flat
      call run_quao_analysis(mol, WATER_Z, WATER_SYM, WATER, natural, 10, err, &
                             verbose=.false., occupations=occupations, &
                             valence_wavefunction=offered, restrict_localization=.true., &
                             adaptation_split=.true., formation_table=formation)
      if (present(expanded)) then
         deallocate (offered%ci_flat)
         call scatter_restricted_ci(ci%ormas, ci%ci_flat, offered%ci, err)
         call run_quao_analysis(mol, WATER_Z, WATER_SYM, WATER, natural, 10, err, &
                                verbose=.false., occupations=occupations, &
                                valence_wavefunction=offered, &
                                restrict_localization=.true., &
                                adaptation_split=.true., formation_table=expanded)
      end if
      call mol%destroy()
   end subroutine analyse_restricted

   subroutine restricted_wave_function_stays_in_its_space(error)
      !! The analysis of a flat restricted vector, against the complete space's
      !!
      !! One wave function and one set of quasi-atomic orbitals by two routes.
      !! In place, the vector is rotated by minors of each subspace, projected
      !! and contracted on its own determinants; expanded, it goes through the
      !! string rotation, the projection and the density matrices of the whole
      !! rectangle. The second is the code every complete active space takes
      !! and is what the first is held to: both energies, the norm kept and
      !! every number of the resolution.
      type(error_type), allocatable, intent(out) :: error

      type(ieda_formation_t) :: in_place, expanded
      type(error_t) :: err
      integer :: holes

      do holes = 0, 2
         call analyse_restricted(holes, in_place, err, expanded)
         call check(error,.not. err%has_error(), err%get_message())
         if (allocated(error)) return
         call check(error, in_place%available .and. expanded%available, &
                    "the resolution did not run")
         if (allocated(error)) return

         call check(error, in_place%energy, expanded%energy, thr=TOL_IDENTITY, &
                    more="E(Psi)")
         if (allocated(error)) return
         call check(error, in_place%energy_no_sharing, expanded%energy_no_sharing, &
                    thr=TOL_IDENTITY, more="E(Psi0)")
         if (allocated(error)) return
         call check(error, in_place%neutral_weight, expanded%neutral_weight, &
                    thr=TOL_IDENTITY, more="the squared norm kept")
         if (allocated(error)) return
         call check(error, maxval(abs(in_place%rows - expanded%rows)), 0.0_dp, &
                    thr=TOL_IDENTITY, more="a row of the resolution")
         if (allocated(error)) return
         call check(error, maxval(abs(in_place%atom_steps - expanded%atom_steps)), 0.0_dp, &
                    thr=TOL_IDENTITY, more="a step on an atom")
         if (allocated(error)) return
      end do
   end subroutine restricted_wave_function_stays_in_its_space

   subroutine restricted_water_matches_the_reference(error)
      !! Water with its two lone pairs held closed, and with one hole allowed,
      !! against `ieda_formation_reference.py --lone-pair-holes`
      type(error_type), allocatable, intent(out) :: error

      type(ieda_formation_t) :: formation
      type(error_t) :: err

      call analyse_restricted(0, formation, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, formation%energy, WATER_CLOSED_E_PSI, thr=TOL_REFERENCE, &
                 more="E(Psi), no hole")
      if (allocated(error)) return
      call check(error, formation%energy_no_sharing, WATER_CLOSED_E_ZERO, &
                 thr=TOL_REFERENCE, more="E(Psi0), no hole")
      if (allocated(error)) return
      call check_rows(error, formation, WATER_CLOSED_ROWS, "water, no hole")
      if (allocated(error)) return

      call analyse_restricted(1, formation, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, formation%energy_no_sharing, WATER_HOLE_E_ZERO, &
                 thr=TOL_REFERENCE, more="E(Psi0), one hole")
      if (allocated(error)) return
      call check_rows(error, formation, WATER_HOLE_ROWS, "water, one hole")
   end subroutine restricted_water_matches_the_reference

   subroutine optimised_restricted_space_is_inherited(error)
      !! An ORMAS-SCF through the bridge: its energy, and its own wave function
      !!
      !! The bridge handed over neither the coefficients nor the partition of
      !! an optimised restricted space, so the analysis solved a full valence
      !! CI of its own and resolved that; and the energy it reported was zero.
      !! `E(Psi)` is the calculation's own only if the wave function is.
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: fixed, optimised

      settings%basis_set = "6-31g"
      settings%bonding_analysis = "gms_quao"
      settings%bonding_adaptation_split = .true.
      settings%bonding_restrict_localization = .true.
      settings%mcscf%full_valence = .true.
      settings%mcscf%ormas_lone_pair_holes = 0
      settings%mcscf%optimize_orbitals = .false.
      call small_fragment(WATER_Z, WATER, 0, 1, fragment)
      call run_czt_mcscf(settings, fragment, fixed)
      settings%mcscf%optimize_orbitals = .true.
      call run_czt_mcscf(settings, fragment, optimised)
      call check(error,.not. (fixed%has_error .or. optimised%has_error), &
                 fixed%error%get_message()//optimised%error%get_message())
      if (allocated(error)) return

      call check(error, optimised%energy%scf < fixed%energy%scf - 1.0e-3_dp, &
                 "optimising the orbitals of the restricted space did not lower its energy")
      if (allocated(error)) return
      call check(error, optimised%formation_resolution%available, &
                 "the optimised wave function was not resolved")
      if (allocated(error)) return
      call check(error, optimised%formation_resolution%energy, optimised%energy%scf, &
                 thr=TOL_IDENTITY, more="the wave function resolved is not the one optimised")
      if (allocated(error)) return
      ! A lone pair held closed is as inactive as the core. Rotations between
      ! the two were once parameters, and mixed them: the core shell of the
      ! orbital modification read seven hartree, and its valence shell minus
      ! that.
      call check(error, abs(sum(optimised%formation_resolution%atom_steps( &
                                :, IEDA_CORE, IEDA_ROW_ORBITAL, 1))) < 0.01_dp, &
                 "the core was mixed with the closed lone pairs")
   end subroutine optimised_restricted_space_is_inherited

   subroutine analyse_turned_core(angle, energy, formation, err)
      !! Hydrogen fluoride with one lone-pair hole, its core turned by `angle`
      !!
      !! Into a lone pair that is full in every determinant: the pair normal to
      !! the axis has no single excitation of the state's symmetry. The space
      !! those two orbitals span is occupied by four electrons whatever the
      !! angle, so the wave function and its energy are the same.
      real(dp), intent(in) :: angle          !! Radians
      real(dp), intent(out) :: energy        !! The CI's, hartree
      type(ieda_formation_t), intent(out) :: formation
      type(error_t), intent(inout) :: err

      integer, parameter :: HF_Z(2) = [9, 1]
      character(len=2), parameter :: HF_SYM(2) = ["F ", "H "]
      real(dp), parameter :: HF(3, 2) = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                                                 0.0_dp, 0.0_dp, 1.733_dp], [3, 2])
      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(avas_result_t) :: valence
      type(casci_result_t) :: ci
      type(valence_wavefunction_t) :: offered
      real(dp), allocatable :: natural(:, :), occupations(:), orbitals(:, :), s_ao(:, :)
      real(dp), allocatable :: core(:), full(:), share(:)
      integer, allocatable :: first(:), low(:), high(:)
      type(partition_windows_t) :: windows
      integer :: turn, i, n_in, n_act

      energy = 0.0_dp
      call build_czt_molecule(HF_Z, HF_SYM, HF, "6-31g", mol, err)
      call run_czt_rhf(mol, 10, 300, 1.0e-13_dp, 1.0e-10_dp, .false., scf, err)
      call valence_select(mol, HF_Z, HF_SYM, HF, scf%orbitals, 10, valence, err)
      call lone_pair_partition(mol, HF_Z, HF_SYM, HF, 1, valence, windows, err)
      if (err%has_error()) return
      first = windows%first_orbital
      low = windows%min_electrons
      high = windows%max_electrons
      n_in = valence%n_inactive
      n_act = valence%n_active
      orbitals = valence%orbitals
      ! The first pass finds the full lone pair, the second has the core in it.
      do turn = 1, 2
         call run_czt_ormas_ci(mol, orbitals, n_in, n_act, 4, 4, first, low, high, ci, err, &
                               tolerance=1.0e-11_dp)
         call natural_orbitals(orbitals, n_in, n_act, ci%dm1, natural, occupations, err)
         if (err%has_error()) return
         if (turn == 2) exit
         call mol%overlap(s_ao)
         core = orbitals(:, 1)
         full = natural(:, n_in + 1)
         share = matmul(matmul(full, s_ao), orbitals(:, n_in + 1:n_in + n_act))
         orbitals(:, 1) = cos(angle)*core + sin(angle)*full
         do i = 1, n_act
            orbitals(:, n_in + i) = orbitals(:, n_in + i) &
                                    + share(i)*((cos(angle) - 1.0_dp)*full - sin(angle)*core)
         end do
      end do
      energy = ci%energy

      offered%n_inactive = n_in
      offered%n_active = n_act
      offered%n_alpha = 4
      offered%n_beta = 4
      offered%energy = ci%energy
      offered%orbitals = orbitals(:, n_in + 1:n_in + n_act)
      offered%ormas = ci%ormas
      offered%ci_flat = ci%ci_flat
      call run_quao_analysis(mol, HF_Z, HF_SYM, HF, natural, 10, err, verbose=.false., &
                             occupations=occupations, valence_wavefunction=offered, &
                             restrict_localization=.true., adaptation_split=.true., &
                             formation_table=formation, reference_orbitals=scf%orbitals)
      call mol%destroy()
   end subroutine analyse_turned_core

   subroutine core_turned_into_a_closed_lone_pair_is_refused(error)
      !! Nothing in the energy says which of two full orbitals is the core
      !!
      !! What an ORMAS-SCF with a lone-pair hole does to F2 and HF, made here
      !! by hand. Its inactive orbitals carried up to 0.25 of a lone pair, a
      !! different share on every run at one energy, each under the line that
      !! `select_core_orbitals` draws, and F2's orbital modification came out
      !! between 1.9 and 37.2 hartree.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: ANGLES(2) = [0.02_dp, 0.3_dp]
         !! 4e-4 and 0.09 of the core orbital
      type(ieda_formation_t) :: formation
      type(error_t) :: err
      real(dp) :: energy, turned
      integer :: k

      call analyse_turned_core(0.0_dp, energy, formation, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, formation%available, "the reference's own core was not analysed")
      if (allocated(error)) return

      do k = 1, size(ANGLES)
         call analyse_turned_core(ANGLES(k), turned, formation, err)
         call check(error, turned, energy, thr=TOL_REFERENCE, &
                    more="the turn was meant to leave the wave function alone")
         if (allocated(error)) return
         call check(error, err%has_error(), "a core with a lone pair in it was analysed")
         if (allocated(error)) return
         call check(error,.not. formation%available, "a refused core left a table")
         if (allocated(error)) return
         call check(error, index(err%get_message(), "is not determined") > 0 &
                    .and. index(err%get_message(), "lone_pair_holes: 0") > 0 &
                    .and. index(err%get_message(), "freeze_core: true") > 0, &
                    "the refusal does not say why, or what to do: "//err%get_message())
         if (allocated(error)) return
         call err%clear()
      end do
   end subroutine core_turned_into_a_closed_lone_pair_is_refused

   subroutine core_is_judged_direction_by_direction(error)
      !! Lithium fluoride's two cores, each turned into a lone pair of its own
      !!
      !! `REFERENCE` is what the Hartree-Fock orbitals are taken to have lost
      !! and `ANALYSED` what the wave function's have, the fluorine 1s first.
      !! The third case is a semicore shell the canonical orbitals mixed by
      !! where the levels lie; in the fourth and fifth it covers for a 1s that
      !! was lost, which a comparison of the worst direction of either lets by.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: LIF_Z(2) = [3, 9], N_CASES = 5
      character(len=2), parameter :: LIF_SYM(2) = ["Li", "F "]
      real(dp), parameter :: LIF(3, 2) = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                                                  0.0_dp, 0.0_dp, 2.955_dp], [3, 2])
      real(dp), parameter :: REFERENCE(2, N_CASES) = reshape( &
                             [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.1_dp, &
                              0.0_dp, 0.12_dp, 0.0_dp, 0.1_dp], [2, N_CASES])
      real(dp), parameter :: ANALYSED(2, N_CASES) = reshape( &
                             [0.02_dp, 0.0_dp, 0.1_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                              0.08_dp, 0.0_dp, 0.1_dp, 0.0_dp], [2, N_CASES])
      logical, parameter :: REFUSED(N_CASES) = [.false., .true., .false., .true., .true.]
      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(error_t) :: err
      real(dp), allocatable :: occupations(:)
      character(len=1) :: which
      integer :: k

      call build_czt_molecule(LIF_Z, LIF_SYM, LIF, "6-31g", mol, err)
      call run_czt_rhf(mol, 12, 300, 1.0e-13_dp, 1.0e-10_dp, .false., scf, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      ! Only the core is full, so nothing rivals it.
      allocate (occupations(size(scf%orbitals, 2)), source=0.0_dp)
      occupations(1:2) = 2.0_dp
      occupations(3:6) = 1.98_dp
      occupations(7) = 0.08_dp
      do k = 1, N_CASES
         write (which, "(i1)") k
         call run_quao_analysis(mol, LIF_Z, LIF_SYM, LIF, turned(ANALYSED(:, k)), 12, err, &
                                verbose=.false., occupations=occupations, &
                                reference_orbitals=turned(REFERENCE(:, k)))
         call check(error, err%has_error() .eqv. REFUSED(k), "case "//which// &
                    " was judged wrongly: "//err%get_message())
         if (allocated(error)) return
         if (REFUSED(k)) then
            call check(error, index(err%get_message(), "are not the molecule's") > 0, &
                       "refused for another reason: "//err%get_message())
            if (allocated(error)) return
         end if
         call err%clear()
      end do
      call mol%destroy()

   contains

      function turned(share) result(orbitals)
         !! The two cores with a share of themselves in the two pi lone pairs
         real(dp), intent(in) :: share(2)
         real(dp), allocatable :: orbitals(:, :)

         integer :: i

         orbitals = scf%orbitals
         do i = 1, 2
            orbitals(:, i) = sqrt(1.0_dp - share(i))*scf%orbitals(:, i) &
                             + sqrt(share(i))*scf%orbitals(:, 4 + i)
            orbitals(:, 4 + i) = sqrt(1.0_dp - share(i))*scf%orbitals(:, 4 + i) &
                                 - sqrt(share(i))*scf%orbitals(:, i)
         end do
      end function turned

   end subroutine core_is_judged_direction_by_direction

   subroutine core_refusal_names_what_works(error)
      !! One core by every route that has one, lost or left open, and what each
      !! is told to do. Freezing it is for the core left open alone.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: N_ROUTES = 8, N_NAMES = 7
      integer, parameter :: SOURCES(N_ROUTES) = [CORE_FROM_VALENCE_SHELL, &
                                                 CORE_FROM_VALENCE_SHELL, &
                                                 CORE_FROM_VALENCE_SHELL, &
                                                 CORE_FROM_VALENCE_SHELL, &
                                                 CORE_FROM_ACTIVE_SPACE, &
                                                 CORE_FROM_ACTIVE_SPACE, &
                                                 CORE_FROM_DENSITY, CORE_FROM_VALENCE_SHELL]
      logical, parameter :: LEFT_OPEN(N_ROUTES) = [.true., .true., .false., .false., &
                                                   .true., .false., .false., .true.]
      logical, parameter :: WINDOWS_OPEN(N_ROUTES) = [.true., .false., .true., .false., &
                                                      .false., .false., .false., .false.]
      integer, parameter :: DEFAULT_COUNT(N_ROUTES) = [1, 0, 1, 1, 1, 1, 1, 1]
      integer, parameter :: AT(N_ROUTES) = [1, 1, 1, 1, 1, 1, 1, 2]
         !! Which Hartree-Fock orbital is the core
      character(len=24), parameter :: NAMES(N_NAMES) = ["freeze_core             ", &
                                                        "n_frozen_core: 1        ", &
                                                        "lone_pair_holes: 0      ", &
                                                        "optimize_orbitals: false", &
                                                        "full_valence: true      ", &
                                                        "properties.density      ", &
                                                        "model.method: 'hf'      "]
      logical, parameter :: Y = .true., N = .false.
      logical, parameter :: NAMED(N_NAMES, N_ROUTES) = reshape( &
                            [Y, N, Y, N, N, N, N, &
                             Y, Y, N, N, N, N, N, &
                             N, N, Y, Y, N, N, N, &
                             N, N, N, Y, N, N, N, &
                             N, N, N, N, Y, N, N, &
                             N, N, N, N, Y, N, N, &
                             N, N, N, N, N, Y, N, &
                             N, N, N, N, N, N, Y], [N_NAMES, N_ROUTES])
      type(core_shells_t) :: shells
      type(projected_orbitals_t) :: reference, analysed
      type(core_trial_t) :: trial
      type(core_departure_t) :: departure
      type(aambs_dimensions_t) :: dims
      type(error_t) :: err
      real(dp) :: unit(3, 3)
      integer :: i, k

      ! Three orthonormal functions, the first an atom's core, and a core
      ! orbital changed for the other occupied one altogether.
      unit = 0.0_dp
      do i = 1, 3
         unit(i, i) = 1.0_dp
      end do
      shells%offset = [0]
      shells%count = [1]
      dims%n_core = 1
      dims%n_occupied = 2
      do k = 1, N_ROUTES
         reference%coefficients = unit
         if (AT(k) == 2) reference%coefficients = unit(:, [2, 1, 3])
         reference%projection = transpose(reference%coefficients)
         analysed%coefficients = unit
         analysed%projection = unit
         trial%core = [2]
         ! What was the core is full in every determinant, or is not.
         trial%also_full = pack([1], LEFT_OPEN(k))
         trial%source = SOURCES(k)
         trial%lone_pairs_open = WINDOWS_OPEN(k)
         trial%n_frozen_default = DEFAULT_COUNT(k)
         call check_core_space(unit, reference, analysed, shells, dims, trial, departure, err)
         call check(error, err%has_error(), "a core lost altogether was taken")
         if (allocated(error)) return
         call check(error, (index(err%get_message(), "is not determined") > 0) &
                    .eqv. LEFT_OPEN(k), "refused for the other reason: "//err%get_message())
         if (allocated(error)) return
         do i = 1, N_NAMES
            call check(error, (index(err%get_message(), trim(NAMES(i))) > 0) .eqv. NAMED(i, k), &
                       trim(NAMES(i))//" is named where it does not work, or not where it "// &
                       "does: "//err%get_message())
            if (allocated(error)) return
         end do
         call err%clear()
      end do
   end subroutine core_refusal_names_what_works

   subroutine confined_and_free(settings, fragment, confined, free, error)
      !! One wave function, localized inside the subspaces and over all of them
      type(cuest_scf_settings_t), intent(inout) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      type(ieda_formation_t), intent(out) :: confined, free
      type(error_type), allocatable, intent(out) :: error

      type(calculation_result_t) :: result

      settings%bonding_restrict_localization = .true.
      call run_czt_mcscf(settings, fragment, result)
      call check(error,.not. result%has_error, result%error%get_message())
      if (allocated(error)) return
      confined = result%formation_resolution
      settings%bonding_restrict_localization = .false.
      call result%destroy()
      call run_czt_mcscf(settings, fragment, result)
      call check(error,.not. result%has_error, result%error%get_message())
      if (allocated(error)) return
      free = result%formation_resolution
      call check(error, confined%available .and. free%available, "no resolution was made")
   end subroutine confined_and_free

   subroutine lone_pairs_the_wave_function_leaves_open_are_chosen(error)
      !! HF and F2 with one lone-pair hole and the core held
      !!
      !! The optimiser stops anywhere on a curve of partitions that hold the
      !! one wave function. HF's freely localized orbitals fit one of them, so
      !! its table has to be the free localization's, the first rows by way of
      !! what each atom claims of the whole valence space.
      !! F2's do not, but its atoms have to be alike: they came out with 8.96
      !! and 9.04 electrons, and an orbital modification of 1.5 to 5 hartree.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: HF(3, 2) = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                                                 0.0_dp, 0.0_dp, 1.733_dp], [3, 2])
      real(dp), parameter :: F2(3, 2) = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                                                 0.0_dp, 0.0_dp, 2.668_dp], [3, 2])
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(ieda_formation_t) :: confined, free

      call lone_pair_settings(settings)
      settings%basis_set = "sto-3g"
      settings%mcscf%optimize_orbitals = .true.
      settings%mcscf%ormas_lone_pair_holes = 1
      settings%mcscf%freeze_core = .true.
      call small_fragment([9, 1], HF, 0, 1, fragment)
      call confined_and_free(settings, fragment, confined, free, error)
      if (allocated(error)) return
      call check(error, confined%energy_no_sharing, free%energy_no_sharing, &
                 thr=TOL_REFERENCE, more="E(Psi0) of HF")
      if (allocated(error)) return
      call check(error, confined%neutral_weight, free%neutral_weight, thr=TOL_REFERENCE, &
                 more="the norm HF keeps")
      if (allocated(error)) return
      call check(error, maxval(abs(confined%rows - free%rows)), 0.0_dp, thr=TOL_REFERENCE, &
                 more="a row of HF")
      if (allocated(error)) return

      call small_fragment([9, 9], F2, 0, 1, fragment)
      call confined_and_free(settings, fragment, confined, free, error)
      if (allocated(error)) return
      associate (steps => confined%atom_steps)
         call check(error, maxval(abs(steps(:, :, :, 1) - steps(:, :, :, 2))), 0.0_dp, &
                    thr=TOL_REFERENCE, more="the two atoms of F2 differ")
      end associate
      if (allocated(error)) return
      call check(error, confined%rows(1, IEDA_ROW_ORBITAL) < 0.2_dp, &
                 "F2's orbital modification is that of another partition")
   end subroutine lone_pairs_the_wave_function_leaves_open_are_chosen

   subroutine triplet_oxygen(n_lone, settings, fragment)
      !! O2 with its first orbitals allowed one hole
      integer, intent(in) :: n_lone
      type(cuest_scf_settings_t), intent(out) :: settings
      type(physical_fragment_t), intent(out) :: fragment

      real(dp), parameter :: O2(3, 2) = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                                                 0.0_dp, 0.0_dp, 2.2828_dp], [3, 2])

      call lone_pair_settings(settings)
      settings%basis_set = "sto-3g"
      settings%max_iter = 300
      settings%mcscf%optimize_orbitals = .true.
      settings%mcscf%freeze_core = .true.
      settings%mcscf%ormas_lone_pair_holes = -1
      settings%mcscf%ormas_subspaces = [1, n_lone + 1]
      settings%mcscf%ormas_min_electrons = [2*n_lone - 1, 12 - 2*n_lone]
      settings%mcscf%ormas_max_electrons = [2*n_lone, 13 - 2*n_lone]
      call small_fragment([8, 8], O2, 0, 3, fragment)
   end subroutine triplet_oxygen

   subroutine windows_that_took_nothing_confine_nothing(error)
      !! One orbital of O2 with at most one hole: symmetry forbids the second,
      !! so the state is the complete space's, in a partition that leans to one
      !! atom. Confined to it the atoms had 7.986 and 8.014 electrons and the
      !! orbital modification was 1353 millihartree for 261.
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(ieda_formation_t) :: confined, free

      call triplet_oxygen(1, settings, fragment)
      call confined_and_free(settings, fragment, confined, free, error)
      if (allocated(error)) return
      call check(error, maxval(abs(confined%rows - free%rows)), 0.0_dp, thr=TOL_IDENTITY, &
                 more="a row of O2")
   end subroutine windows_that_took_nothing_confine_nothing

   subroutine lone_pair_between_equal_atoms_is_refused(error)
      !! Three orbitals of O2 with at most one hole. State and partition are
      !! symmetric, and one atom got two of the three by rounding: 7.54 and
      !! 8.46 electrons.
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment

      call triplet_oxygen(3, settings, fragment)
      call expect_no_table(settings, fragment, "O2", error)
   end subroutine lone_pair_between_equal_atoms_is_refused

   subroutine semicore_does_not_cover_for_a_core_orbital(error)
      !! One direction with an oxygen 1s and a calcium 3p in it, turned into a
      !! valence orbital: the 1s loses 0.11 and the 3p gains more
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: CAO(3, 2) = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                                                  0.0_dp, 0.0_dp, 3.443081_dp], [3, 2])
      real(dp), parameter :: TURNS(5) = [0.0_dp, 0.4_dp, -0.4_dp, 0.4_dp, -0.4_dp]
      real(dp), parameter :: SEMICORE(5) = [0.6_dp, 0.6_dp, 0.6_dp, -0.6_dp, -0.6_dp]
         !! The sine of the turn into the valence orbital, and the angle between
         !! the two in what is turned. Whether the 3p gains depends on the signs
         !! of three orbitals, which are the eigensolver's, so all are tried.
      integer, parameter :: OXYGEN_1S = 2, CALCIUM_3P = 8, OXYGEN_2S = 11
         !! By orbital energy
      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(error_t) :: err
      real(dp), allocatable :: orbitals(:, :), occupations(:), both(:)
      integer :: k

      call build_czt_molecule([20, 8], ["Ca", "O "], CAO, "def2-svp", mol, err)
      call run_czt_rhf(mol, 28, 300, 1.0e-12_dp, 1.0e-9_dp, .false., scf, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      allocate (occupations(size(scf%orbitals, 2)), source=0.0_dp)
      occupations(:10) = 2.0_dp
      occupations(11:14) = 1.98_dp
      occupations(15) = 0.08_dp
      do k = 1, size(TURNS)
         orbitals = scf%orbitals
         associate (s => scf%orbitals(:, OXYGEN_1S), p => scf%orbitals(:, CALCIUM_3P), &
                    valence => scf%orbitals(:, OXYGEN_2S))
            both = cos(SEMICORE(k))*s + sin(SEMICORE(k))*p
            orbitals(:, CALCIUM_3P) = cos(SEMICORE(k))*p - sin(SEMICORE(k))*s
            orbitals(:, OXYGEN_1S) = sqrt(1.0_dp - TURNS(k)**2)*both + TURNS(k)*valence
            orbitals(:, OXYGEN_2S) = sqrt(1.0_dp - TURNS(k)**2)*valence - TURNS(k)*both
         end associate
         call run_quao_analysis(mol, [20, 8], ["Ca", "O "], CAO, orbitals, 28, err, &
                                verbose=.false., occupations=occupations, &
                                reference_orbitals=scf%orbitals)
         call check(error, err%has_error() .eqv. k > 1, "the canonical core was refused, "// &
                    "or one without its oxygen 1s was not: "//err%get_message())
         if (allocated(error)) return
         if (k == 1) cycle
         call check(error, index(err%get_message(), "are not the molecule's") > 0, &
                    "refused for another reason: "//err%get_message())
         if (allocated(error)) return
         call err%clear()
      end do
      call mol%destroy()
   end subroutine semicore_does_not_cover_for_a_core_orbital

   subroutine core_function_lost_a_little_everywhere_is_refused(error)
      !! Calcium oxide's 3p with 0.010 of itself in the oxygen 2s
      !!
      !! No direction of the core moved by more than that, but the canonical 3p
      !! is a mixture already. With one sign a calcium core function loses 0.07;
      !! with the other it gains. Which is which is the eigensolver's.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: CAO(3, 2) = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                                                  0.0_dp, 0.0_dp, 3.443081_dp], [3, 2])
      real(dp), parameter :: SHARE = 0.010_dp
      integer, parameter :: CALCIUM_3P = 8, OXYGEN_2S = 11
      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(error_t) :: err
      real(dp), allocatable :: orbitals(:, :), occupations(:)
      integer :: k, n_refused

      call build_czt_molecule([20, 8], ["Ca", "O "], CAO, "def2-svp", mol, err)
      call run_czt_rhf(mol, 28, 300, 1.0e-12_dp, 1.0e-9_dp, .false., scf, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      allocate (occupations(size(scf%orbitals, 2)), source=0.0_dp)
      occupations(:10) = 2.0_dp
      occupations(11:14) = 1.98_dp
      occupations(15) = 0.08_dp
      n_refused = 0
      do k = -1, 1, 2
         orbitals = scf%orbitals
         orbitals(:, CALCIUM_3P) = sqrt(1.0_dp - SHARE)*scf%orbitals(:, CALCIUM_3P) &
                                   + k*sqrt(SHARE)*scf%orbitals(:, OXYGEN_2S)
         orbitals(:, OXYGEN_2S) = sqrt(1.0_dp - SHARE)*scf%orbitals(:, OXYGEN_2S) &
                                  - k*sqrt(SHARE)*scf%orbitals(:, CALCIUM_3P)
         call run_quao_analysis(mol, [20, 8], ["Ca", "O "], CAO, orbitals, 28, err, &
                                verbose=.false., occupations=occupations, &
                                reference_orbitals=scf%orbitals)
         if (.not. err%has_error()) cycle
         n_refused = n_refused + 1
         call check(error, index(err%get_message(), "are not the molecule's") > 0, &
                    "refused for another reason: "//err%get_message())
         if (allocated(error)) return
         call err%clear()
      end do
      call check(error, n_refused, 1, "the sign that loses is refused and the other not")
      call mol%destroy()
   end subroutine core_function_lost_a_little_everywhere_is_refused

   subroutine subspaces_across_the_atoms_are_refused(error)
      !! Boron fluoride with one lone-pair hole. Confined to the subspaces the
      !! quasi-atomic orbitals overlap what their atom claims by 0.46, and the
      !! table read -1998 millihartree of Coulombic energy for -146.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: BF(3, 2) = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                                                 0.0_dp, 0.0_dp, 2.38672_dp], [3, 2])
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result

      call lone_pair_settings(settings)
      settings%basis_set = "sto-3g"
      settings%max_iter = 300
      settings%mcscf%optimize_orbitals = .true.
      settings%mcscf%ormas_lone_pair_holes = 1
      settings%mcscf%freeze_core = .true.
      call small_fragment([5, 9], BF, 0, 1, fragment)
      call run_czt_mcscf(settings, fragment, result)
      call check(error, result%has_quao_rows, "BF's bonds were refused with its resolution")
      if (allocated(error)) return
      call check(error,.not. result%formation_resolution%available, &
                 "BF was resolved over orbitals that are not its atoms'")
      if (allocated(error)) return
      ! The way out the refusal names
      call result%destroy()
      settings%bonding_restrict_localization = .false.
      call run_czt_mcscf(settings, fragment, result)
      call check(error, result%formation_resolution%available, &
                 "localized freely BF has no table either")
   end subroutine subspaces_across_the_atoms_are_refused

   subroutine windows_are_judged_alike_at_every_convergence(error)
      !! Water with three holes, whose windows take nothing: at the default
      !! orbital convergence without the resolution, at the one the resolution
      !! asks for, and at a looser one the deck names
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: by_default, tight, loose

      call lone_pair_settings(settings)
      settings%basis_set = "sto-3g"
      settings%bonding_adaptation_split = .false.
      settings%bonding_energy = .true.
      settings%mcscf%optimize_orbitals = .true.
      settings%mcscf%ormas_lone_pair_holes = 3
      settings%mcscf%freeze_core = .true.
      call small_fragment(WATER_Z, WATER, 0, 1, fragment)
      call run_czt_mcscf(settings, fragment, by_default)
      call check(error, by_default%has_ieda, "nothing at the default convergence")
      if (allocated(error)) return
      settings%mcscf%orbital_convergence_set = .true.
      settings%mcscf%orbital_convergence = 1.0e-8_dp
      call run_czt_mcscf(settings, fragment, tight)
      call check(error, tight%has_ieda, "nothing at 1e-8")
      if (allocated(error)) return
      call check(error, maxval(abs(by_default%ieda_atom - tight%ieda_atom)), 0.0_dp, &
                 thr=TOL_IDENTITY, more="the default is not converged as tightly")
      if (allocated(error)) return
      settings%mcscf%orbital_convergence = 1.0e-6_dp
      call run_czt_mcscf(settings, fragment, loose)
      call check(error, loose%has_ieda, "nothing at 1e-6")
   end subroutine windows_are_judged_alike_at_every_convergence

   subroutine windows_that_exclude_nothing_confine_nothing(error)
      !! HF with two holes: its two bond orbitals hold no more, so the space is
      !! complete, no partition of it is a property of the wave function, and
      !! the table is the free localization's to the last row
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: HF(3, 2) = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                                                 0.0_dp, 0.0_dp, 1.733_dp], [3, 2])
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(ieda_formation_t) :: confined, free

      call lone_pair_settings(settings)
      settings%basis_set = "sto-3g"
      settings%mcscf%ormas_lone_pair_holes = 2
      call small_fragment([9, 1], HF, 0, 1, fragment)
      call confined_and_free(settings, fragment, confined, free, error)
      if (allocated(error)) return
      call check(error, maxval(abs(confined%rows - free%rows)), 0.0_dp, thr=TOL_IDENTITY, &
                 more="a row of HF with every determinant allowed")
   end subroutine windows_that_exclude_nothing_confine_nothing

   subroutine core_lost_to_the_lone_pairs_is_refused(error)
      !! The same through the bridge, where the optimiser does it
      !!
      !! F2 mixes its cores with lone pairs that are full anyway; water swaps
      !! its core with one that is not. The energy stands in both, and no
      !! table and no bond index does. With the lone pairs closed F2's core is
      !! kept, and the two halves of the molecule agree.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: F2(3, 2) = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                                                 0.0_dp, 0.0_dp, 2.668_dp], [3, 2])
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result

      call lone_pair_settings(settings)
      settings%mcscf%optimize_orbitals = .true.
      settings%mcscf%ormas_lone_pair_holes = 1
      call small_fragment(WATER_Z, WATER, 0, 1, fragment)
      call expect_no_table(settings, fragment, "water", error)
      if (allocated(error)) return

      settings%basis_set = "sto-3g"
      call small_fragment([9, 9], F2, 0, 1, fragment)
      call expect_no_table(settings, fragment, "F2", error)
      if (allocated(error)) return

      settings%mcscf%ormas_lone_pair_holes = 0
      call run_czt_mcscf(settings, fragment, result)
      call check(error,.not. result%has_error, result%error%get_message())
      if (allocated(error)) return
      call check(error, result%formation_resolution%available, &
                 "F2 with its lone pairs closed was refused")
      if (allocated(error)) return
      associate (steps => result%formation_resolution%atom_steps)
         call check(error, maxval(abs(steps(:, :, :, 1) - steps(:, :, :, 2))), 0.0_dp, &
                    thr=TOL_REFERENCE, more="the two atoms of F2 differ")
      end associate
   end subroutine core_lost_to_the_lone_pairs_is_refused

   subroutine expect_no_table(settings, fragment, name, error)
      !! The calculation ends with an energy and its bonding analysis with nothing
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      character(len=*), intent(in) :: name
      type(error_type), allocatable, intent(out) :: error

      type(calculation_result_t) :: result

      call run_czt_mcscf(settings, fragment, result)
      call check(error,.not. result%has_error, name//": "//result%error%get_message())
      if (allocated(error)) return
      call check(error, result%has_energy, name//" lost its energy with its analysis")
      if (allocated(error)) return
      call check(error,.not. (result%formation_resolution%available .or. result%has_quao_rows), &
                 name//" was analysed over a core that is not one")
   end subroutine expect_no_table

   subroutine core_mixed_with_an_inactive_orbital_is_refused(error)
      !! An active space smaller than the valence shell, its core among the inactive
      !!
      !! What AVAS hands over: every occupied orbital its projector has nothing
      !! to say about is inactive, in whatever mixture the eigensolver returns.
      !! In HF 0.18 of the fluorine 1s lay in the other one. The mixture is
      !! rounding's to choose, so it is made by hand here.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: ANGLES(2) = [0.0_dp, 0.1_dp]   !! None, and 0.01 of the core
      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(error_t) :: err
      real(dp), allocatable :: orbitals(:, :), occupations(:)
      integer :: k

      call build_czt_molecule(WATER_Z, WATER_SYM, WATER, "6-31g", mol, err)
      call run_czt_rhf(mol, 10, 300, 1.0e-13_dp, 1.0e-10_dp, .false., scf, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      allocate (occupations(size(scf%orbitals, 2)))
      occupations = 0.0_dp
      occupations(1:5) = 2.0_dp
      do k = 1, size(ANGLES)
         orbitals = scf%orbitals
         orbitals(:, 1) = cos(ANGLES(k))*scf%orbitals(:, 1) + sin(ANGLES(k))*scf%orbitals(:, 2)
         orbitals(:, 2) = cos(ANGLES(k))*scf%orbitals(:, 2) - sin(ANGLES(k))*scf%orbitals(:, 1)
         call run_quao_analysis(mol, WATER_Z, WATER_SYM, WATER, orbitals, 10, err, &
                                verbose=.false., occupations=occupations, &
                                reference_orbitals=scf%orbitals)
         call check(error, err%has_error() .eqv. k == 2, &
                    "the reference's core was refused, or a mixed one was not: "// &
                    err%get_message())
         if (allocated(error)) return
      end do
      call check(error, index(err%get_message(), "is not determined") > 0, &
                 "refused for another reason: "//err%get_message())
      call mol%destroy()
   end subroutine core_mixed_with_an_inactive_orbital_is_refused

   subroutine restricted_space_too_large_is_refused(error)
      !! C2F4's CAS(36,24) is refused by name, and before the reference is run
      !!
      !! With the localization left free the restricted wave function would have
      !! to be written out over 1.8e10 determinants. The basis named here does
      !! hold every element, so nothing but the size can be what stops it, and
      !! an SCF limited to one iteration would fail with another message.
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      real(dp), parameter :: C2F4(3, 6) = reshape([0.0_dp, 0.0_dp, 1.238_dp, &
                                                   0.0_dp, 0.0_dp, -1.238_dp, &
                                                   0.0_dp, 2.080_dp, 2.615_dp, &
                                                   0.0_dp, -2.080_dp, 2.615_dp, &
                                                   0.0_dp, 2.080_dp, -2.615_dp, &
                                                   0.0_dp, -2.080_dp, -2.615_dp], [3, 6])

      settings%basis_set = "sto-3g"
      settings%bonding_analysis = "gms_quao"
      settings%bonding_no_sharing = .true.
      settings%mcscf%full_valence = .true.
      settings%mcscf%ormas_lone_pair_holes = 0
      settings%max_iter = 1
      call small_fragment([6, 6, 9, 9, 9, 9], C2F4, 0, 1, fragment)
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "CAS(36,24)", "restrict_localization", &
                                  "keywords.mcscf.ormas"], error, mcscf=.true.)
   end subroutine restricted_space_too_large_is_refused

   subroutine lone_pair_settings(settings)
      !! The confined analysis of a CI on Hartree-Fock orbitals, no lone-pair hole
      type(cuest_scf_settings_t), intent(out) :: settings

      settings%basis_set = "6-31g"
      settings%bonding_analysis = "gms_quao"
      settings%bonding_adaptation_split = .true.
      settings%bonding_restrict_localization = .true.
      settings%mcscf%full_valence = .true.
      settings%mcscf%ormas_lone_pair_holes = 0
      settings%mcscf%optimize_orbitals = .false.
   end subroutine lone_pair_settings

   subroutine soft_lone_pairs_match_the_reference(error)
      !! NH2F, from a localization that sweeps alone do not converge
      !!
      !! Stopped at 2000 of them without a word, `E(Psi)` was 5.5e-7 hartree
      !! from the reference and the rows up to 3.7e-4.
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result

      call lone_pair_settings(settings)
      settings%max_iter = 200
      settings%energy_tol = 1.0e-12_dp
      call small_fragment(NH2F_Z, to_bohr(NH2F_ANGSTROM), 0, 1, fragment)
      call run_czt_mcscf(settings, fragment, result)
      call check(error,.not. result%has_error, result%error%get_message())
      if (allocated(error)) return
      call check(error, result%formation_resolution%available, "no resolution was made")
      if (allocated(error)) return
      call check(error, result%energy%scf, NH2F_E_PSI, thr=1.0e-8_dp, more="E(Psi)")
      if (allocated(error)) return
      call check(error, result%formation_resolution%energy_no_sharing, NH2F_E_ZERO, &
                 thr=TOL_REFERENCE, more="E(Psi0)")
      if (allocated(error)) return
      call check_rows(error, result%formation_resolution, NH2F_ROWS, "NH2F, no hole")
   end subroutine soft_lone_pairs_match_the_reference

   subroutine partition_without_neutral_atoms_is_refused(error)
      !! Subspaces that take an atom's orbitals are refused by its name, not resolved
      !!
      !! Water cut into occupied and virtual orbitals kept 0.30% of the norm and
      !! printed an orbital modification of 4707 millihartree, where the same
      !! vector localized freely keeps 26% and gives 316. Beryllium and sodium
      !! lose the bond to a fluorine or an oxygen that counts it as a lone pair:
      !! the first has no neutral determinant, the second kept 0.04%.
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result
      real(dp), parameter :: BEHF(3, 3) = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                                                   0.0_dp, 0.0_dp, 2.589_dp, &
                                                   0.0_dp, 0.0_dp, -2.513_dp], [3, 3])
      real(dp), parameter :: NAOH(3, 3) = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                                                   0.0_dp, 0.0_dp, 3.685_dp, &
                                                   0.0_dp, 0.0_dp, 5.480_dp], [3, 3])
      real(dp), parameter :: FORMALDEHYDE(3, 4) = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                                                           0.0_dp, 0.0_dp, 2.2866_dp, &
                                                           0.0_dp, 1.7763_dp, -1.1149_dp, &
                                                           0.0_dp, -1.7763_dp, -1.1149_dp], &
                                                          [3, 4])

      call lone_pair_settings(settings)
      call small_fragment([4, 9, 1], BEHF, 0, 1, fragment)
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "F2", "to be neutral", &
                                  "keywords.mcscf.ormas.lone_pairs"], error, mcscf=.true.)
      if (allocated(error)) return

      ! Counted as one lone pair and three bent bonds to beryllium, fluorine has
      ! its orbitals back, and the table is made: a small norm is not what is
      ! refused.
      settings%mcscf%ormas_lone_pairs = [0, 1, 0]
      call run_czt_mcscf(settings, fragment, result)
      call check(error, result%formation_resolution%available, &
                 "BeHF with one lone pair counted was not resolved")
      if (allocated(error)) return
      call check(error, result%formation_resolution%neutral_weight < 0.05_dp, &
                 "BeHF is ionic, and keeps little of its norm")
      if (allocated(error)) return
      deallocate (settings%mcscf%ormas_lone_pairs)
      call small_fragment([11, 8, 1], NAOH, 0, 1, fragment)
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "Na1", "to be neutral", &
                                  "keywords.mcscf.ormas.lone_pairs"], error, mcscf=.true.)
      if (allocated(error)) return

      settings%mcscf%ormas_lone_pair_holes = -1
      settings%mcscf%ormas_subspaces = [1, 5]
      settings%mcscf%ormas_min_electrons = [6, 0]
      settings%mcscf%ormas_max_electrons = [8, 2]
      call small_fragment(WATER_Z, WATER, 0, 1, fragment)
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "O1", "4, 0 orbitals", &
                                  "to be neutral"], error, mcscf=.true.)
      if (allocated(error)) return

      ! Two atoms claiming one combination was reported as two atoms on top of
      ! each other.
      settings%mcscf%ormas_subspaces = [1, 6]
      settings%mcscf%ormas_min_electrons = [8, 0]
      settings%mcscf%ormas_max_electrons = [10, 4]
      call small_fragment([6, 8, 1, 1], FORMALDEHYDE, 0, 1, fragment)
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "occupation-restricted subspaces", &
                                  "claim the same combination"], error, mcscf=.true.)
   end subroutine partition_without_neutral_atoms_is_refused

   subroutine resolving_a_restricted_space_is_refused(error)
      !! `no_sharing_ci: "resolve"` solves the complete space, and is refused at once
      !!
      !! An SCF limited to one iteration would fail with another message.
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      integer :: k

      call lone_pair_settings(settings)
      settings%bonding_no_sharing_ci = "resolve"
      settings%max_iter = 1
      call small_fragment(WATER_Z, WATER, 0, 1, fragment)
      do k = 1, 2
         settings%bonding_restrict_localization = k == 1
         call expect_bridge_refusal(settings, fragment, &
                                    [character(len=48) :: "no_sharing_ci", "'resolve'", &
                                     "keywords.mcscf.ormas"], error, mcscf=.true.)
         if (allocated(error)) return
      end do
   end subroutine resolving_a_restricted_space_is_refused

   subroutine lone_pairs_need_bonds_beside_them(error)
      !! A molecule without a lone pair, and one whose only bond counts as one
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      real(dp), parameter :: LIF(3, 2) = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                                                  0.0_dp, 0.0_dp, 2.948_dp], [3, 2])

      call lone_pair_settings(settings)
      call small_fragment(METHANE_Z, METHANE, 0, 1, fragment)
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "none of this molecule's 4", &
                                  "no lone pairs"], error, mcscf=.true.)
      if (allocated(error)) return
      call small_fragment([3, 9], LIF, 0, 1, fragment)
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "all 4 of this molecule's", &
                                  "no bonds", "keywords.mcscf.ormas.lone_pairs"], error, &
                                 mcscf=.true.)
   end subroutine lone_pairs_need_bonds_beside_them

   subroutine bh2f_partition(distance, n_pairs, warned, err, lone_pairs)
      !! How many lone pairs BH2F has at one B-F distance, and what was said of it
      real(dp), intent(in) :: distance              !! Angstrom
      integer, intent(out) :: n_pairs
      logical, intent(out) :: warned
         !! A share close to the line was warned about, by the key that settles it
      type(error_t), intent(inout) :: err
      integer, intent(in), optional :: lone_pairs(:)

      character(len=*), parameter :: LOG_FILE = "test_mqc_ieda_formation_warning.log"
      character(len=2), parameter :: SYMBOLS(4) = ["B ", "F ", "H ", "H "]
      integer, parameter :: Z(4) = [5, 9, 1, 1]
      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(avas_result_t) :: valence
      type(partition_windows_t) :: windows
      character(len=1024) :: line
      real(dp) :: at(3, 4)
      integer :: unit, stat

      n_pairs = -1
      warned = .false.
      at = to_bohr(reshape([0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, distance, &
                            0.0_dp, 1.03_dp, -0.6_dp, 0.0_dp, -1.03_dp, -0.6_dp], [3, 4]))
      call build_czt_molecule(Z, SYMBOLS, at, "6-31g", mol, err)
      call run_czt_rhf(mol, 16, 300, 1.0e-12_dp, 1.0e-9_dp, .false., scf, err)
      call valence_select(mol, Z, SYMBOLS, at, scf%orbitals, 16, valence, err)
      call logger%configure_file_output(LOG_FILE, level=warning_level)
      call lone_pair_partition(mol, Z, SYMBOLS, at, 0, valence, windows, err, &
                               lone_pairs=lone_pairs)
      call logger%close_log_file()
      open (newunit=unit, file=LOG_FILE, status="old", action="read", iostat=stat)
      do while (stat == 0)
         read (unit, "(a)", iostat=stat) line
         if (stat == 0) warned = warned .or. index(line, "ormas.lone_pairs") > 0
      end do
      close (unit, status="delete")
      call mol%destroy()
      if (.not. err%has_error()) n_pairs = windows%first_orbital(2) - 1
   end subroutine bh2f_partition

   subroutine counted_lone_pairs_hold_the_partition(error)
      !! BH2F's B-F bond crosses the line between a bond and a lone pair at 1.31
      !!
      !! Decided by the share, two lone pairs become three over 0.02 Angstrom
      !! and the energy jumps by nine millihartree; both sides say so. Counted
      !! by the deck they stay two, and the energy is a curve. Counts that name
      !! no partition are refused.
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result
      type(error_t) :: err
      real(dp), parameter :: AT(3) = [1.30_dp, 1.31_dp, 1.32_dp]
      real(dp) :: energy(3)
      real(dp), parameter :: HF(3, 2) = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                                                 0.0_dp, 0.0_dp, 1.739_dp], [3, 2])
      integer :: near, far, k
      logical :: near_warned, far_warned

      call bh2f_partition(AT(1), near, near_warned, err)
      call bh2f_partition(AT(3), far, far_warned, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, near == 2 .and. far == 3, "the share crosses the line in between")
      if (allocated(error)) return
      call check(error, near_warned .and. far_warned, &
                 "a share within the margin of the line was not warned about")
      if (allocated(error)) return

      call bh2f_partition(AT(3), far, far_warned, err, lone_pairs=[0, 2, 0, 0])
      call check(error, far, 2, "the lone pairs counted are not the ones taken")
      if (allocated(error)) return
      call check(error,.not. far_warned, "a counted partition has no line to be near")
      if (allocated(error)) return

      call lone_pair_settings(settings)
      settings%bonding_analysis = "none"
      settings%bonding_adaptation_split = .false.
      settings%bonding_restrict_localization = .false.
      settings%mcscf%ormas_lone_pairs = [0, 2, 0, 0]
      do k = 1, 3
         call small_fragment([5, 9, 1, 1], &
                             to_bohr(reshape([0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, AT(k), &
                                              0.0_dp, 1.03_dp, -0.6_dp, &
                                              0.0_dp, -1.03_dp, -0.6_dp], [3, 4])), &
                             0, 1, fragment)
         call run_czt_mcscf(settings, fragment, result)
         call check(error,.not. result%has_error, result%error%get_message())
         if (allocated(error)) return
         energy(k) = result%energy%scf
      end do
      ! The curvature of a bond, 1e-4 over these points, and no step of 9e-3.
      call check(error, abs(energy(1) - 2.0_dp*energy(2) + energy(3)) < 2.0e-4_dp, &
                 "the energy is not smooth over one partition")
      if (allocated(error)) return

      settings%mcscf%ormas_lone_pairs = [0, 2]
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "2 entries for 4 atoms"], error, &
                                 mcscf=.true.)
      if (allocated(error)) return
      settings%mcscf%ormas_lone_pairs = [0, 5, 0, 0]
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "F2 5 lone pairs"], error, &
                                 mcscf=.true.)
      if (allocated(error)) return
      ! Fluorine's three in hydrogen fluoride are one another's images.
      settings%mcscf%ormas_lone_pairs = [1, 0]
      call small_fragment([9, 1], HF, 0, 1, fragment)
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "equivalent by symmetry"], error, &
                                 mcscf=.true.)
      if (allocated(error)) return
      settings%mcscf%ormas_lone_pairs = [0, 0]
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "counts 0 of this molecule's 4"], &
                                 error, mcscf=.true.)
   end subroutine counted_lone_pairs_hold_the_partition

   subroutine unconverged_restricted_orbitals_are_an_error(error)
      !! An ORMAS-SCF that stops short gives no energy, and the right advice
      !!
      !! The advice is more iterations, with a hole allowed as without one.
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment

      call lone_pair_settings(settings)
      settings%mcscf%optimize_orbitals = .true.
      settings%mcscf%max_macro_iter = 2
      call small_fragment(WATER_Z, WATER, 0, 1, fragment)
      settings%mcscf%ormas_lone_pair_holes = 1
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "keywords.mcscf.max_macro_iter"], &
                                 error, mcscf=.true.)
      if (allocated(error)) return
      settings%mcscf%ormas_lone_pair_holes = 0
      call expect_bridge_refusal(settings, fragment, &
                                 [character(len=48) :: "keywords.mcscf.max_macro_iter"], &
                                 error, mcscf=.true.)
   end subroutine unconverged_restricted_orbitals_are_an_error

   subroutine destroy_releases_every_component(error)
      !! `ieda_formation_t%destroy` leaves nothing allocated, the free atom's name included
      !!
      !! The two result containers that carry a resolution used to deallocate
      !! its arrays by hand and both forgot `free_atom`, so a container reused
      !! for another calculation kept the last one's description.
      type(error_type), allocatable, intent(out) :: error

      type(ieda_formation_t) :: formation

      formation%available = .true.
      formation%free_atom = "a free atom"
      allocate (formation%free_energy(2), formation%quasi_atom_energy(2))
      allocate (formation%atom_steps(IEDA_N_PARTS, IEDA_N_SHELLS, IEDA_N_STEPS, 2))
      call formation%destroy()
      call check(error,.not. formation%available, &
                 "a destroyed resolution must not be marked available")
      if (allocated(error)) return
      call check(error,.not. allocated(formation%free_atom), &
                 "the free atom's description was left allocated")
      if (allocated(error)) return
      call check(error,.not. (allocated(formation%free_energy) .or. &
                              allocated(formation%quasi_atom_energy) .or. &
                              allocated(formation%atom_steps)), &
                 "an array of the resolution was left allocated")
      if (allocated(error)) return
      ! A second call on an empty one is harmless.
      call formation%destroy()
      call check(error,.not. formation%available, &
                 "destroying an empty resolution must leave it empty")
   end subroutine destroy_releases_every_component

end module test_mqc_ieda_formation

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_ieda_formation, only: collect_mqc_ieda_formation_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_ieda_formation", collect_mqc_ieda_formation_tests)]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if
end program tester
