!! Every free atom the adaptation split measures against, held to an independent search
module test_mqc_free_atoms
   !! `properties.bonding_analysis.adaptation_split` subtracts each atom's
   !! free-atom energy from the molecule's, so that energy has to be the
   !! atom's lowest unrestricted solution and not whichever one a guess led
   !! to. For an open d shell the difference is tens of millihartree: cobalt
   !! in def2-SVP converges from every ordinary guess 84 millihartree above
   !! its lowest solution, and CoH's energy of formation changed sign with it.
   !!
   !! This holds `lowest_unrestricted_atom` to
   !! `tools/cpu_validation/free_atom_reference.py` for every element the
   !! analysis accepts, hydrogen to krypton, in two basis sets. The reference
   !! makes the same kind of search -- several guesses, a closed shell's
   !! highest orbital mixed with a virtual one, occupied valence orbitals
   !! exchanged for and mixed with virtual ones of the valence shell -- with
   !! PySCF's SCF on this repository's basis JSON, and follows PySCF's
   !! stability analysis as well, which the Fortran has none of for an
   !! unrestricted determinant. The two agree on every atom here to 1e-10
   !! hartree. Agreement is what `FREE_ATOM_LAST_VERIFIED` means; an element
   !! past it is refused by name.
   !!
   !! Long because it is seventy-one atoms, each some tens of SCFs: eight
   !! minutes on one thread.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use mqc_error, only: error_t
   use mqc_elements, only: element_number_to_symbol
   use mqc_czt_integrals, only: czt_molecule_t, build_czt_molecule
   use mqc_czt_rhf, only: rhf_result_t
   use mqc_czt_mcscf_free_atom, only: mcscf_free_atom_t
   use mqc_czt_free_atom, only: free_atom_t, ground_term_multiplicity, lowest_unrestricted_atom, &
                                atom_search_t, FREE_ATOM_LAST_VERIFIED
   use mqc_ieda_formation_types, only: IEDA_KINETIC, IEDA_VALENCE, IEDA_CORE
   implicit none
   private

   public :: collect_mqc_free_atoms_tests

   integer, parameter :: N_ELEMENTS = 36

   real(dp), parameter :: TOL_REFERENCE = 1.0e-6_dp
      !! Hartree. Two SCF programs converged independently on the same
      !! solution. Two different solutions of one atom are a tenth of a
      !! millihartree apart at the closest met (scandium), and tens of
      !! millihartree in an open d shell.

   real(dp), parameter :: TOL_KINETIC = 1.0e-6_dp
      !! Hartree, on a kinetic energy by shell. A core mixed with the valence
      !! pair is hartrees away.

   real(dp), parameter :: NOT_IN_BASIS = 0.0_dp
      !! Where a basis set has no such element: cc-pVDZ has no potassium.

   !! `free_atom_reference.py def2-svp 1 ... 36`
   real(dp), parameter :: DEF2_SVP(N_ELEMENTS) = [ &
                          -0.4992784057_dp, -2.8551604793_dp, -7.4250663561_dp, &
                          -14.5543312064_dp, -24.5005548242_dp, -37.6452298613_dp, &
                          -54.3365330037_dp, -74.7201009238_dp, -99.2840512006_dp, &
                          -128.3764068100_dp, -161.7926326363_dp, -199.5348106645_dp, &
                          -241.7893366379_dp, -288.7531284763_dp, -340.5974445505_dp, &
                          -397.3663964796_dp, -459.3193033190_dp, -526.6233849100_dp, &
                          -599.0774344036_dp, -676.6607038107_dp, -759.6286160159_dp, &
                          -848.2872923896_dp, -942.7522333826_dp, -1043.1970719703_dp, &
                          -1149.6972831931_dp, -1262.2605927889_dp, -1381.2110333757_dp, &
                          -1506.6431193104_dp, -1638.6885838318_dp, -1777.5614809238_dp, &
                          -1922.9741350936_dp, -2075.0580496172_dp, -2233.9169228484_dp, &
                          -2399.5297298408_dp, -2572.0822019243_dp, -2751.6698786066_dp]

   !! `free_atom_reference.py cc-pvdz 1 ... 18 20 ... 36`
   real(dp), parameter :: CC_PVDZ(N_ELEMENTS) = [ &
                          -0.4992784034_dp, -2.8551604772_dp, -7.4324205276_dp, &
                          -14.5726111519_dp, -24.5299616244_dp, -37.6865444373_dp, &
                          -54.3911145622_dp, -74.7921660583_dp, -99.3752403031_dp, &
                          -128.4887755517_dp, -161.8530566935_dp, -199.6082970286_dp, &
                          -241.8735095887_dp, -288.8500765667_dp, -340.7090480591_dp, &
                          -397.4968015383_dp, -459.4711434860_dp, -526.7998653097_dp, &
                          NOT_IN_BASIS, -676.7499166920_dp, -759.7381469780_dp, &
                          -848.4099122676_dp, -942.8896349917_dp, -1043.3550694227_dp, &
                          -1149.8676917608_dp, -1262.4514025695_dp, -1381.4227225509_dp, &
                          -1506.8763067688_dp, -1638.9620488874_dp, -1777.8466552079_dp, &
                          -1923.1921966418_dp, -2075.2916574497_dp, -2234.1668783026_dp, &
                          -2399.7971298023_dp, -2572.3683740441_dp, -2751.9748718144_dp]

   real(dp), parameter :: NOT_AVAILABLE = 0.0_dp
      !! Where the multiconfigurational atom is refused, scandium to zinc

   ! The six tables below are what
   !    python3 tools/cpu_validation/ieda_formation_reference.py --atom-tables
   ! prints, in about a minute: PySCF on this repository's basis JSON.

   !! `mcscf_free_atom` of `ieda_formation_reference.py`, def2-SVP in its
   !! spherical and in its Cartesian form
   real(dp), parameter :: MCSCF_SPHERICAL(N_ELEMENTS) = [ &
                          -0.4992784057_dp, -2.8551604793_dp, -7.4250640446_dp, &
                          -14.5537268707_dp, -24.5293983643_dp, -37.6589131761_dp, &
                          -54.3329250250_dp, -74.7137460162_dp, -99.2796895705_dp, &
                          -128.3764068100_dp, -161.7926096051_dp, -199.5348106645_dp, &
                          -241.8052597489_dp, -288.7603227038_dp, -340.5973684452_dp, &
                          -397.3622345977_dp, -459.3151937136_dp, -526.6233849100_dp, &
                          -599.0773718084_dp, -676.6607038107_dp, NOT_AVAILABLE, &
                          NOT_AVAILABLE, NOT_AVAILABLE, NOT_AVAILABLE, &
                          NOT_AVAILABLE, NOT_AVAILABLE, NOT_AVAILABLE, &
                          NOT_AVAILABLE, NOT_AVAILABLE, NOT_AVAILABLE, &
                          -1922.9875402143_dp, -2075.0636201263_dp, -2233.9161127764_dp, &
                          -2399.5255137511_dp, -2572.0783292619_dp, -2751.6698786066_dp]
   real(dp), parameter :: MCSCF_CARTESIAN(N_ELEMENTS) = [ &
                          -0.4992784057_dp, -2.8551604793_dp, -7.4250640446_dp, &
                          -14.5537268707_dp, -24.5320448091_dp, -37.6625023148_dp, &
                          -54.3349026499_dp, -74.7151510099_dp, -99.2811662471_dp, &
                          -128.3782395778_dp, -161.7960014891_dp, -199.5356811471_dp, &
                          -241.8108938701_dp, -288.7647015699_dp, -340.6020936800_dp, &
                          -397.3672242248_dp, -459.3203907913_dp, -526.6280170877_dp, &
                          -599.0792351865_dp, -676.6617082699_dp, NOT_AVAILABLE, &
                          NOT_AVAILABLE, NOT_AVAILABLE, NOT_AVAILABLE, &
                          NOT_AVAILABLE, NOT_AVAILABLE, NOT_AVAILABLE, &
                          NOT_AVAILABLE, NOT_AVAILABLE, NOT_AVAILABLE, &
                          -1922.9931628481_dp, -2075.0680452644_dp, -2233.9196135036_dp, &
                          -2399.5282339892_dp, -2572.0811557236_dp, -2751.6732160123_dp]

   !! The same atoms' kinetic energy in the valence and in the core
   real(dp), parameter :: T_VALENCE_SPHERICAL(N_ELEMENTS) = [ &
                          0.4992784066_dp, 2.8551604818_dp, 0.2470114329_dp, &
                          1.1373635532_dp, 2.7907065414_dp, 5.7208392633_dp, &
                          10.5571899094_dp, 16.9617223827_dp, 25.6268524258_dp, &
                          36.8983091155_dp, 0.3138617116_dp, 1.1773810338_dp, &
                          2.5726124580_dp, 4.7313477690_dp, 7.9844905122_dp, &
                          12.2298682730_dp, 17.8082758880_dp, 24.7249561756_dp, &
                          0.3059596391_dp, 1.0577915267_dp, NOT_AVAILABLE, &
                          NOT_AVAILABLE, NOT_AVAILABLE, NOT_AVAILABLE, &
                          NOT_AVAILABLE, NOT_AVAILABLE, NOT_AVAILABLE, &
                          NOT_AVAILABLE, NOT_AVAILABLE, NOT_AVAILABLE, &
                          4.0561998752_dp, 6.6595097561_dp, 10.3023599740_dp, &
                          14.8157728079_dp, 20.5070127661_dp, 27.3027944143_dp]
   real(dp), parameter :: T_CORE_SPHERICAL(N_ELEMENTS) = [ &
                          0.0000000000_dp, 0.0000000000_dp, 7.1780526083_dp, &
                          13.4163633173_dp, 21.7394431300_dp, 31.9380804490_dp, &
                          43.7757351341_dp, 57.7520236402_dp, 73.6528371464_dp, &
                          91.4780976874_dp, 161.3413476185_dp, 198.1410999617_dp, &
                          239.2433430205_dp, 284.0351949410_dp, 332.6128776239_dp, &
                          385.1323663235_dp, 441.5069185203_dp, 501.8984284303_dp, &
                          598.6779027187_dp, 675.4583312260_dp, NOT_AVAILABLE, &
                          NOT_AVAILABLE, NOT_AVAILABLE, NOT_AVAILABLE, &
                          NOT_AVAILABLE, NOT_AVAILABLE, NOT_AVAILABLE, &
                          NOT_AVAILABLE, NOT_AVAILABLE, NOT_AVAILABLE, &
                          1918.8731099419_dp, 2068.3554272688_dp, 2223.5769481257_dp, &
                          2384.6832507118_dp, 2551.5577663518_dp, 2724.3666453131_dp]
   real(dp), parameter :: T_VALENCE_CARTESIAN(N_ELEMENTS) = [ &
                          0.4992784066_dp, 2.8551604818_dp, 0.2470114329_dp, &
                          1.1373635532_dp, 2.6675594368_dp, 5.5402718679_dp, &
                          10.3926490530_dp, 16.8370681669_dp, 25.5400886574_dp, &
                          36.7534603720_dp, 0.2668483801_dp, 1.1681504140_dp, &
                          2.4276918663_dp, 4.6129416845_dp, 7.8616826786_dp, &
                          12.1093266437_dp, 17.6949818783_dp, 24.6500264866_dp, &
                          0.2653304550_dp, 1.0433698945_dp, NOT_AVAILABLE, &
                          NOT_AVAILABLE, NOT_AVAILABLE, NOT_AVAILABLE, &
                          NOT_AVAILABLE, NOT_AVAILABLE, NOT_AVAILABLE, &
                          NOT_AVAILABLE, NOT_AVAILABLE, NOT_AVAILABLE, &
                          3.8681659264_dp, 6.5252847646_dp, 10.2046277460_dp, &
                          14.7567723807_dp, 20.4508460096_dp, 27.2309376341_dp]
   real(dp), parameter :: T_CORE_CARTESIAN(N_ELEMENTS) = [ &
                          0.0000000000_dp, 0.0000000000_dp, 7.1780526083_dp, &
                          13.4163633173_dp, 21.7488026397_dp, 31.9782980763_dp, &
                          43.7035401432_dp, 57.5644651203_dp, 73.3677124367_dp, &
                          91.1514357174_dp, 161.2468454325_dp, 198.0434249218_dp, &
                          239.0618890038_dp, 283.7793071678_dp, 332.3119691216_dp, &
                          384.7851233793_dp, 441.1159784095_dp, 501.4983649893_dp, &
                          598.5569846309_dp, 675.4095375800_dp, NOT_AVAILABLE, &
                          NOT_AVAILABLE, NOT_AVAILABLE, NOT_AVAILABLE, &
                          NOT_AVAILABLE, NOT_AVAILABLE, NOT_AVAILABLE, &
                          NOT_AVAILABLE, NOT_AVAILABLE, NOT_AVAILABLE, &
                          1918.9197033353_dp, 2068.6667474266_dp, 2223.8200330431_dp, &
                          2384.5430966263_dp, 2550.8941426925_dp, 2723.2596592683_dp]

contains

   subroutine collect_mqc_free_atoms_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("hydrogen_to_krypton_in_def2_svp", test_def2_svp), &
                  new_unittest("hydrogen_to_krypton_in_cc_pvdz", test_cc_pvdz), &
                  new_unittest("mcscf_atoms_in_def2_svp", test_mcscf_atoms) &
                  ]
   end subroutine collect_mqc_free_atoms_tests

   subroutine test_def2_svp(error)
      type(error_type), allocatable, intent(out) :: error

      call check_atoms(error, "def2-svp", DEF2_SVP)
   end subroutine test_def2_svp

   subroutine test_cc_pvdz(error)
      type(error_type), allocatable, intent(out) :: error

      call check_atoms(error, "cc-pvdz", CC_PVDZ)
   end subroutine test_cc_pvdz

   subroutine test_mcscf_atoms(error)
      !! Every element the multiconfigurational atom accepts, in both forms
      !!
      !! The energy, and the kinetic energy of the valence and of the core.
      !! The energy alone passes an atom whose core s is mixed with its ns
      !! pair, since nothing in the MCSCF tells two full shells apart; the
      !! rows of the formation table are then hartrees out.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(mcscf_free_atom_t) :: provider
      type(free_atom_t) :: atom
      type(error_t) :: err
      character(len=2) :: symbol(1)
      real(dp) :: origin(3, 1), reference, valence, core
      integer :: z, form

      origin = 0.0_dp
      do z = 1, N_ELEMENTS
         if (MCSCF_SPHERICAL(z) == NOT_AVAILABLE) cycle
         symbol(1) = element_number_to_symbol(z)
         call build_czt_molecule([z], symbol, origin, "def2-svp", mol, err)
         do form = 1, 2
            reference = merge(MCSCF_SPHERICAL(z), MCSCF_CARTESIAN(z), form == 1)
            valence = merge(T_VALENCE_SPHERICAL(z), T_VALENCE_CARTESIAN(z), form == 1)
            core = merge(T_CORE_SPHERICAL(z), T_CORE_CARTESIAN(z), form == 1)
            provider%cartesian = form == 2
            call provider%solve(mol, z, atom, err)
            call check(error,.not. err%has_error(), trim(symbol(1))//": "//err%get_message())
            if (allocated(error)) return
            print "(4x,a2,1x,a,f18.10,a,f18.10,a,2es10.2)", symbol(1), &
               merge("MCSCF Cartesian", "MCSCF spherical", form == 2), atom%energy, " ref ", &
               reference, "  T(valence), T(core) off by ", &
               atom%parts(IEDA_KINETIC, IEDA_VALENCE) - valence, &
               atom%parts(IEDA_KINETIC, IEDA_CORE) - core
            call check(error, atom%energy, reference, thr=TOL_REFERENCE, &
                       more=trim(symbol(1))//" is not the reference's MCSCF atom")
            if (allocated(error)) return
            call check(error, atom%parts(IEDA_KINETIC, IEDA_VALENCE), valence, &
                       thr=TOL_KINETIC, &
                       more=trim(symbol(1))//"'s valence has another kinetic energy")
            if (allocated(error)) return
            call check(error, atom%parts(IEDA_KINETIC, IEDA_CORE), core, thr=TOL_KINETIC, &
                       more=trim(symbol(1))//"'s core has another kinetic energy")
            if (allocated(error)) return
         end do
         call mol%destroy()
      end do
   end subroutine test_mcscf_atoms

   subroutine check_atoms(error, basis, reference)
      !! Every element of the table at the reference's energy
      type(error_type), allocatable, intent(out) :: error
      character(len=*), intent(in) :: basis
      real(dp), intent(in) :: reference(:)

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(atom_search_t) :: search
      type(error_t) :: err
      character(len=2) :: symbol(1)
      real(dp) :: origin(3, 1)
      integer :: z

      call check(error, size(reference) == FREE_ATOM_LAST_VERIFIED, &
                 "the table and the last verified element have to move together")
      if (allocated(error)) return
      origin = 0.0_dp
      do z = 1, size(reference)
         if (reference(z) == NOT_IN_BASIS) cycle
         symbol(1) = element_number_to_symbol(z)
         call build_czt_molecule([z], symbol, origin, basis, mol, err)
         call check(error,.not. err%has_error(), trim(symbol(1))//": "//err%get_message())
         if (allocated(error)) return
         call lowest_unrestricted_atom(mol, z, ground_term_multiplicity(z), scf, search, err)
         call check(error,.not. err%has_error(), trim(symbol(1))//": "//err%get_message())
         if (allocated(error)) return
         print "(4x,a2,1x,a,f18.10,a,f18.10,a,i0,a,i0,a,es9.2,a,i0,a,es9.2)", symbol(1), &
            basis, scf%energy, " ref ", reference(z), "  guesses ", search%n_converged, &
            "/", search%n_guesses, " apart ", search%guess_spread, "  rearranged ", &
            search%n_rearranged, " lowered ", search%lowered_by
         call check(error, scf%energy, reference(z), thr=TOL_REFERENCE, &
                    more=trim(symbol(1))//" in "//basis//" is not the lowest solution "// &
                    "the reference finds")
         if (allocated(error)) return
         call mol%destroy()
      end do
   end subroutine check_atoms

end module test_mqc_free_atoms

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_free_atoms, only: collect_mqc_free_atoms_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_free_atoms", collect_mqc_free_atoms_tests)]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, '(i0, 1x, a)') stat, "test(s) failed!"
      error stop
   end if
end program tester
