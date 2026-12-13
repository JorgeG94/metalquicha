!! The spin-orbit operator and the TDA state interaction, against PySCF
module test_mqc_czt_spin_orbit
   !! References are `tools/cpu_validation/soc_tda_reference.py` over PySCF 2.15
   !! integrals on this repository's basis JSON, spherical functions. H2S in
   !! STO-3G (11 functions), geometry in Bohr:
   !!
   !!     S   0.0     0.0  0.0
   !!     H   1.8172  0.0  1.7515
   !!     H  -1.8172  0.0  1.7515
   !!
   !! The operator is compared with the overlap matrix standing in for the
   !! density, so the mean-field contraction is tested on its own rather than
   !! through an SCF: each component's Frobenius norm and its largest element.
   !! The element indices are this program's, whose shells come in the basis
   !! file's order: sulfur's first p shell is functions 3, 4, 5 (x, y, z),
   !! where PySCF, which puts the three s shells first, has it at 4, 5, 6.
   !! The state interaction is compared on the converged RHF and three TDA
   !! roots of each spin, through the numbers a deck reports: the couplings
   !! summed over the triplet's components and the levels, both independent
   !! of the phase either code gives a state. The reference's own closed
   !! formula agrees with a brute-force sum over Slater determinants to 2e-19.
   !! Given the dipole integrals the same call reports phosphorescence: each
   !! level's oscillator strength from the lowest, and the lowest triplet's
   !! sublevel rates. The reference's dipole matrix agrees with the
   !! determinant sum to 2e-15, and with the coupling switched off its
   !! singlet strengths are PySCF's own `oscillator_strength` to 5e-16.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use mqc_error, only: error_t
   use mqc_physical_constants, only: HARTREE_TO_CM1
   use mqc_calculation_defaults, only: STATE_SPIN_SINGLET, STATE_SPIN_TRIPLET
   use mqc_czt_integrals, only: czt_molecule_t, build_czt_molecule
   use mqc_czt_rhf, only: rhf_result_t, run_czt_rhf
   use mqc_czt_tddft, only: response_excitations
   use mqc_czt_spin_orbit, only: spin_orbit_operator, SO_ONE_ELECTRON, SO_KOSEKI, SO_SOMF
   use mqc_czt_soc_tda, only: spin_orbit_states_t, spin_orbit_states
   use mqc_czt_multipole, only: multipole_matrices
   implicit none
   private
   public :: collect_mqc_czt_spin_orbit

   real(dp), parameter :: H2S_BOHR(3, 3) = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                                                    1.8172_dp, 0.0_dp, 1.7515_dp, &
                                                    -1.8172_dp, 0.0_dp, 1.7515_dp], [3, 3])
   real(dp), parameter :: OPERATOR_TOL = 1.0e-10_dp
      !! Relative. The same integrals contracted the same way; what is left is
      !! the order of a floating-point sum.
   real(dp), parameter :: COUPLING_TOL = 1.0e-4_dp
      !! cm^-1, on couplings up to 220. The roots are converged to a 1e-9
      !! residual, so an amplitude is good to about 1e-8 of its norm and a
      !! coupling to as much of its size.
   real(dp), parameter :: LEVEL_TOL = 1.0e-9_dp
      !! Hartree. An eigenvalue's error goes as the square of the residual.
   real(dp), parameter :: WEIGHT_TOL = 1.0e-7_dp
      !! Of a weight that runs from 1e-6 to one.
   real(dp), parameter :: ZERO_COUPLING = 1.0e-6_dp
      !! cm^-1. A coupling symmetry forbids is zero to rounding in both codes.
   real(dp), parameter :: STRENGTH_TOL = 1.0e-9_dp
      !! Of strengths up to 0.4; an amplitude good to 1e-8 of its norm.
   real(dp), parameter :: RATE_TOL = 1.0e-6_dp
      !! Relative, of rates from 2.5e3 to 1.5e4 s^-1 and the lifetime.

contains

   subroutine collect_mqc_czt_spin_orbit(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("one_electron_operator_matches_pyscf", test_one_electron), &
                  new_unittest("koseki_operator_matches_pyscf", test_koseki), &
                  new_unittest("somf_operator_matches_pyscf", test_somf), &
                  new_unittest("koseki_is_the_bare_operator_for_hydrogen", test_koseki_hydrogen), &
                  new_unittest("koseki_is_refused_above_argon", test_koseki_refused), &
                  new_unittest("an_ecp_is_refused_for_every_operator", test_ecp_refused), &
                  new_unittest("tda_couplings_and_levels_match_pyscf", test_states), &
                  new_unittest("a_degenerate_lowest_triplet_keeps_all_its_sublevels", &
                               test_degenerate_triplet) &
                  ]
   end subroutine collect_mqc_czt_spin_orbit

   subroutine hydrogen_sulfide(mol, error)
      type(czt_molecule_t), intent(out) :: mol
      type(error_type), allocatable, intent(out) :: error

      type(error_t) :: err

      call build_czt_molecule([16, 1, 1], ["S ", "H ", "H "], H2S_BOHR, "sto-3g", mol, err)
      call check(error,.not. err%has_error(), "building H2S")
      if (allocated(error)) return
      call check(error, mol%nao, 11, "number of functions")
   end subroutine hydrogen_sulfide

   subroutine check_operator(error, kind, norms, rows, cols, elements)
      !! One operator over H2S against its reference
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: kind
      real(dp), intent(in) :: norms(3)     !! Frobenius norm of each component
      integer, intent(in) :: rows(3), cols(3)
      real(dp), intent(in) :: elements(3)  !! hso(rows(k), cols(k), k)

      type(czt_molecule_t) :: mol
      type(error_t) :: err
      real(dp), allocatable :: hso(:, :, :), overlap(:, :)
      integer :: comp

      call hydrogen_sulfide(mol, error)
      if (allocated(error)) return
      call mol%overlap(overlap)
      call spin_orbit_operator(mol, kind, hso, err, density=overlap)
      call check(error,.not. err%has_error(), "spin_orbit_operator: "//err%get_message())
      if (allocated(error)) return
      do comp = 1, 3
         call check(error, maxval(abs(hso(:, :, comp) + transpose(hso(:, :, comp)))) &
                    < 1.0e-14_dp, "the operator is antisymmetric")
         if (allocated(error)) return
         call check(error, norm2(hso(:, :, comp)), norms(comp), "Frobenius norm", &
                    thr=OPERATOR_TOL, rel=.true.)
         if (allocated(error)) return
         call check(error, hso(rows(comp), cols(comp), comp), elements(comp), &
                    "largest element", thr=OPERATOR_TOL, rel=.true.)
         if (allocated(error)) return
      end do
   end subroutine check_operator

   subroutine test_one_electron(error)
      type(error_type), allocatable, intent(out) :: error

      call check_operator(error, SO_ONE_ELECTRON, &
                          [3.640899047131078e-02_dp, 3.640555678964814e-02_dp, &
                           3.640873823373737e-02_dp], [4, 5, 3], [5, 3, 4], &
                          [-2.568682188701941e-02_dp, -2.568424625252643e-02_dp, &
                           -2.568663901208361e-02_dp])
   end subroutine test_one_electron

   subroutine test_koseki(error)
      type(error_type), allocatable, intent(out) :: error

      call check_operator(error, SO_KOSEKI, &
                          [3.094784717850440e-02_dp, 3.094436507342681e-02_dp, &
                           3.094758956744904e-02_dp], [4, 3, 3], [5, 5, 4], &
                          [-2.183393652943794e-02_dp, 2.183136089494495e-02_dp, &
                           -2.183375365450214e-02_dp])
   end subroutine test_koseki

   subroutine test_somf(error)
      type(error_type), allocatable, intent(out) :: error

      call check_operator(error, SO_SOMF, &
                          [3.145120804709500e-02_dp, 3.145631403469965e-02_dp, &
                           3.145143812983851e-02_dp], [4, 5, 3], [5, 3, 4], &
                          [-2.219923705220784e-02_dp, -2.220256124037509e-02_dp, &
                           -2.219940356841815e-02_dp])
   end subroutine test_somf

   subroutine test_koseki_hydrogen(error)
      !! Koseki's charge for hydrogen is its own, so the two operators are one
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(error_t) :: err
      real(dp), allocatable :: bare(:, :, :), koseki(:, :, :)
      real(dp) :: c(3, 2)

      c = 0.0_dp
      c(3, 2) = 1.4_dp
      call build_czt_molecule([1, 1], ["H ", "H "], c, "cc-pvdz", mol, err)
      call spin_orbit_operator(mol, SO_ONE_ELECTRON, bare, err)
      call spin_orbit_operator(mol, SO_KOSEKI, koseki, err)
      call check(error,.not. err%has_error(), "spin_orbit_operator: "//err%get_message())
      if (allocated(error)) return
      ! 1.4065909443689446e-4 is PySCF's Frobenius norm of the whole operator.
      call check(error, norm2(bare), 1.4065909443689446e-4_dp, "operator norm", &
                 thr=OPERATOR_TOL, rel=.true.)
      if (allocated(error)) return
      call check(error, maxval(abs(bare - koseki)) < 1.0e-16_dp, &
                 "Koseki with Z_eff = Z differs from the bare operator")
   end subroutine test_koseki_hydrogen

   subroutine test_koseki_refused(error)
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(error_t) :: err
      real(dp), allocatable :: hso(:, :, :)
      real(dp) :: c(3, 2)

      c = 0.0_dp
      c(3, 2) = 2.672_dp
      call build_czt_molecule([1, 35], ["H ", "Br"], c, "sto-3g", mol, err)
      call check(error,.not. err%has_error(), "building HBr")
      if (allocated(error)) return
      call spin_orbit_operator(mol, SO_KOSEKI, hso, err)
      call check(error, err%has_error(), "Koseki charges for bromine were not refused")
      if (allocated(error)) return
      call check(error, index(err%get_message(), "argon") > 0, &
                 "the refusal does not say where the fit ends: "//err%get_message())
   end subroutine test_koseki_refused

   subroutine test_ecp_refused(error)
      !! An effective core potential is refused for every operator, by name
      !!
      !! The potential's own spin-orbit term is not implemented, and the
      !! one-electron term would see only the reduced core charge. HI in
      !! def2-SVP with def2-ECP on iodine.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(error_t) :: err
      real(dp), allocatable :: hso(:, :, :)
      real(dp) :: coords(3, 2)
      integer :: k
      integer, parameter :: kinds(3) = [SO_ONE_ELECTRON, SO_KOSEKI, SO_SOMF]

      coords = 0.0_dp
      coords(3, 2) = 3.04_dp
      call build_czt_molecule([1, 53], ["H ", "I "], coords, "def2-svp", mol, err, &
                              ecp_name="def2-ecp")
      call check(error,.not. err%has_error(), "building HI with an ECP: "//err%get_message())
      if (allocated(error)) return
      do k = 1, size(kinds)
         call err%clear()
         call spin_orbit_operator(mol, kinds(k), hso, err)
         call check(error, err%has_error(), "a spin-orbit operator with an ECP was built")
         if (allocated(error)) return
         call check(error, index(err%get_message(), "effective core potential") > 0, &
                    "the refusal does not name the ECP: "//err%get_message())
         if (allocated(error)) return
      end do
   end subroutine test_ecp_refused

   subroutine test_states(error)
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: excitations_ref(6) = [ &
                             0.31581329333508557_dp, 0.3550327825984888_dp, &
                             0.392323445720744_dp, 0.40744141541300155_dp, &
                             0.4565672857023425_dp, 0.5621084298231351_dp]
      integer, parameter :: spins_ref(6) = [STATE_SPIN_TRIPLET, STATE_SPIN_SINGLET, &
                                            STATE_SPIN_TRIPLET, STATE_SPIN_TRIPLET, &
                                            STATE_SPIN_SINGLET, STATE_SPIN_SINGLET]
      real(dp), parameter :: ground_ref(3) = [219.97543350683685_dp, &
                                              194.95957907061396_dp, 110.61216132110548_dp]
      ! (singlet, triplet), written row by row.
      real(dp), parameter :: singlet_triplet_ref(3, 3) = transpose(reshape([ &
                                                 1.0406878995271793e-12_dp, 120.25743778785139_dp, 123.4394306480148_dp, &
                                                 120.25740741645716_dp, 2.4381911320404335e-12_dp, 37.79694259108657_dp, &
                                                  126.3112176853692_dp, 28.61879861217357_dp, 5.537668329345876e-12_dp], &
                                                                           [3, 3]))
      real(dp), parameter :: levels_ref(13) = [ &
                             -5.819948252253814e-06_dp, 0.3158077186447118_dp, &
                             0.31580802039249406_dp, 0.31580915248608593_dp, &
                             0.3550186461125689_dp, 0.3923272756769275_dp, &
                             0.39232733888637256_dp, 0.3923297344125954_dp, &
                             0.40744426862715_dp, 0.4074474830446251_dp, &
                             0.4074492632070703_dp, 0.4565700071785676_dp, &
                             0.5621098728095433_dp]
      real(dp), parameter :: strengths_ref(13) = [ &
                             0.0_dp, 7.87093696929226e-07_dp, 4.7582161653997425e-06_dp, &
                             1.0889121807708832e-06_dp, 5.982038062866391e-29_dp, &
                             1.7008820281010556e-06_dp, 2.123526468052729e-06_dp, &
                             6.5324549752719285e-28_dp, 1.5195042291845844e-06_dp, &
                             1.721475568481395e-07_dp, 1.344552180444492e-29_dp, &
                             0.04696744326555048_dp, 0.4000757486276443_dp]
      real(dp), parameter :: rates_ref(3) = [2522.31200041326_dp, 15248.15751380839_dp, &
                                             3489.547955310218_dp]
      real(dp), parameter :: lifetime_ref = 0.000141109949900058_dp
      real(dp), parameter :: weights_ref(13) = [ &
                             0.9999832468972387_dp, 1.5210649061912781e-05_dp, &
                             5.477333496258797e-06_dp, 1.0136346858066521e-05_dp, &
                             0.9996667732595028_dp, 5.531133543116845e-07_dp, &
                             5.11112185452549e-06_dp, 0.00022056227822903193_dp, &
                             1.1814386310018695e-05_dp, 1.5056340488782388e-06_dp, &
                             0.00011266446226953395_dp, 0.9999729749646291_dp, &
                             0.9999939695531499_dp]

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(error_t) :: err
      type(spin_orbit_states_t) :: so, so_dipole
      real(dp), allocatable :: omega(:), x(:, :), y(:, :), hso(:, :, :), dipole(:, :, :)
      integer, allocatable :: spins(:)
      integer :: m, t

      call hydrogen_sulfide(mol, error)
      if (allocated(error)) return
      call run_czt_rhf(mol, 18, 200, 1.0e-14_dp, 1.0e-12_dp, .false., scf, err, &
                       in_core=.true., grad_tol=1.0e-12_dp)
      call check(error,.not. err%has_error(), "RHF: "//err%get_message())
      if (allocated(error)) return
      call check(error, scf%energy, -394.31155613627044_dp, "RHF energy", thr=1.0e-9_dp)
      if (allocated(error)) return
      call response_excitations(mol, scf%orbitals, scf%orbital_energies, scf%n_occupied, &
                                3, "tda", "both", omega, spins, x, y, err, &
                                tolerance=1.0e-9_dp)
      call check(error,.not. err%has_error(), "TDA: "//err%get_message())
      if (allocated(error)) return
      call check(error, size(omega), 6, "roots")
      if (allocated(error)) return
      call check(error, all(spins == spins_ref), "the spins of the merged roots")
      if (allocated(error)) return
      call check(error, maxval(abs(omega - excitations_ref)) < LEVEL_TOL, "excitation energies")
      if (allocated(error)) return

      call spin_orbit_operator(mol, SO_SOMF, hso, err, density=scf%density)
      call spin_orbit_states(hso, scf%orbitals, scf%n_occupied, omega, spins, x, so, err)
      call check(error,.not. err%has_error(), "spin_orbit_states: "//err%get_message())
      if (allocated(error)) return

      call check(error, all(so%singlet_states == [2, 5, 6]) .and. &
                 all(so%triplet_states == [1, 3, 4]), "which roots are singlets and triplets")
      if (allocated(error)) return
      do t = 1, 3
         call check(error, so%ground_triplet(t)*HARTREE_TO_CM1, ground_ref(t), &
                    "<S0|H_SO|T>, cm^-1", thr=COUPLING_TOL)
         if (allocated(error)) return
         do m = 1, 3
            if (singlet_triplet_ref(m, t) < 1.0_dp) then
               call check(error, so%singlet_triplet(m, t)*HARTREE_TO_CM1 < ZERO_COUPLING, &
                          "a coupling symmetry forbids is not zero")
            else
               call check(error, so%singlet_triplet(m, t)*HARTREE_TO_CM1, &
                          singlet_triplet_ref(m, t), "<S|H_SO|T>, cm^-1", thr=COUPLING_TOL)
            end if
            if (allocated(error)) return
         end do
      end do
      call check(error, size(so%level_energies), 13, "levels")
      if (allocated(error)) return
      call check(error, maxval(abs(so%level_energies - levels_ref)) < LEVEL_TOL, &
                 "spin-orbit levels")
      if (allocated(error)) return
      call check(error, maxval(abs(so%level_singlet_weight - weights_ref)) < WEIGHT_TOL, &
                 "singlet weights of the levels")
      if (allocated(error)) return
      call check(error,.not. allocated(so%level_oscillator_strength), &
                 "strengths reported without the dipole integrals")
      if (allocated(error)) return

      ! Phosphorescence: the same state interaction, given the dipole.
      call multipole_matrices(mol, [0.0_dp, 0.0_dp, 0.0_dp], 1, dipole, err)
      call spin_orbit_states(hso, scf%orbitals, scf%n_occupied, omega, spins, x, so_dipole, &
                             err, dipole_ao=dipole)
      call check(error,.not. err%has_error(), "spin_orbit_states with the dipole: "// &
                 err%get_message())
      if (allocated(error)) return
      call check(error, all(so_dipole%level_energies == so%level_energies), &
                 "the dipole changed the levels")
      if (allocated(error)) return
      call check(error, maxval(abs(so_dipole%level_oscillator_strength - strengths_ref)) &
                 < STRENGTH_TOL, "oscillator strengths of the levels")
      if (allocated(error)) return
      call check(error, so_dipole%lowest_triplet, 1, "which root is the lowest triplet")
      if (allocated(error)) return
      call check(error, all(so_dipole%phosphorescence_levels == [2, 3, 4]), &
                 "the levels the lowest triplet went to")
      if (allocated(error)) return
      call check(error, maxval(abs(so_dipole%phosphorescence_rates - rates_ref)/rates_ref) &
                 < RATE_TOL, "sublevel radiative rates")
      if (allocated(error)) return
      call check(error, so_dipole%phosphorescence_lifetime, lifetime_ref, &
                 "average radiative lifetime", rel=.true., thr=RATE_TOL)
   end subroutine test_states

   subroutine test_degenerate_triplet(error)
      !! A 3-Pi lowest triplet: all six sublevels, and the lifetime over six
      !!
      !! HCl in STO-3G, whose two lowest roots are the partners of a 3-Pi.
      !! Spin-orbit mixes them, so each partner's components spread over all
      !! six sublevels; keeping three would pick half the manifold by rounding
      !! and average the lifetime over it. Against `soc_tda_reference.py`,
      !! which counts the partners the same way: SOMF, three roots per spin,
      !! Cl at the origin and H 2.4087 bohr up z.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: energy_ref = -455.13481156740283_dp
      integer, parameter :: BRIGHT(3) = [3, 4, 6]
         !! Of the six sublevels; the other three are dark by symmetry
      real(dp), parameter :: bright_rates_ref(3) = [26162.085042956624_dp, &
                                                    26162.085042956805_dp, &
                                                    140606.49403806648_dp]
      real(dp), parameter :: lifetime_ref = 3.109925540993482e-05_dp
      real(dp), parameter :: DARK_RATE = 1.0e-10_dp
         !! s^-1. A rate symmetry forbids, zero to rounding in both codes.

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(error_t) :: err
      type(spin_orbit_states_t) :: so
      real(dp), allocatable :: omega(:), x(:, :), y(:, :), hso(:, :, :), dipole(:, :, :)
      integer, allocatable :: spins(:)
      real(dp) :: coords(3, 2)

      coords = 0.0_dp
      coords(3, 2) = 2.4087_dp
      call build_czt_molecule([17, 1], ["Cl", "H "], coords, "sto-3g", mol, err)
      call check(error,.not. err%has_error(), "building HCl")
      if (allocated(error)) return
      call run_czt_rhf(mol, 18, 200, 1.0e-14_dp, 1.0e-12_dp, .false., scf, err, &
                       in_core=.true., grad_tol=1.0e-12_dp)
      call check(error,.not. err%has_error(), "RHF: "//err%get_message())
      if (allocated(error)) return
      call check(error, scf%energy, energy_ref, "RHF energy", thr=1.0e-9_dp)
      if (allocated(error)) return
      call response_excitations(mol, scf%orbitals, scf%orbital_energies, scf%n_occupied, &
                                3, "tda", "both", omega, spins, x, y, err, &
                                tolerance=1.0e-9_dp)
      call check(error,.not. err%has_error(), "TDA: "//err%get_message())
      if (allocated(error)) return
      call check(error, all(spins(1:2) == STATE_SPIN_TRIPLET) .and. &
                 abs(omega(2) - omega(1)) < 1.0e-10_dp, "the lowest triplet is not a 3-Pi pair")
      if (allocated(error)) return

      call spin_orbit_operator(mol, SO_SOMF, hso, err, density=scf%density)
      call multipole_matrices(mol, [0.0_dp, 0.0_dp, 0.0_dp], 1, dipole, err)
      call spin_orbit_states(hso, scf%orbitals, scf%n_occupied, omega, spins, x, so, err, &
                             dipole_ao=dipole)
      call check(error,.not. err%has_error(), "spin_orbit_states: "//err%get_message())
      if (allocated(error)) return

      call check(error, size(so%phosphorescence_levels), 6, "sublevels of a 3-Pi")
      if (allocated(error)) return
      call check(error, all(so%phosphorescence_levels == [2, 3, 4, 5, 6, 7]), &
                 "the levels the lowest triplet went to")
      if (allocated(error)) return
      call check(error, all(so%phosphorescence_triplet_weight > 0.999_dp), &
                 "a chosen level is not lowest-triplet in character")
      if (allocated(error)) return
      call check(error, all(so%phosphorescence_rates([1, 2, 5]) < DARK_RATE), &
                 "a dark sublevel radiates")
      if (allocated(error)) return
      call check(error, maxval(abs(so%phosphorescence_rates(BRIGHT) - bright_rates_ref) &
                               /bright_rates_ref) < RATE_TOL, "sublevel radiative rates")
      if (allocated(error)) return
      call check(error, so%phosphorescence_lifetime, lifetime_ref, &
                 "average radiative lifetime over six sublevels", rel=.true., thr=RATE_TOL)
   end subroutine test_degenerate_triplet

end module test_mqc_czt_spin_orbit

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_czt_spin_orbit, only: collect_mqc_czt_spin_orbit
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_czt_spin_orbit", collect_mqc_czt_spin_orbit)]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, '(i0, 1x, a)') stat, "test(s) failed!"
      error stop
   end if
end program tester
