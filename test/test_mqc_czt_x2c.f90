!! The sf-X2C-1e core Hamiltonian, against PySCF
module test_mqc_czt_x2c
   !! References are PySCF 2.15 `scf.RHF(mol).sfx2c1e()` on this repository's
   !! basis JSON (read through `tools/cpu_validation/gen_cpu_validation.py`'s
   !! `bse_to_pyscf`), spherical functions, with
   !! `lib.param.LIGHT_SPEED = 1/7.2973525693e-3` so both sides use the same
   !! speed of light. Geometries in Bohr, hydrogen at the origin and the
   !! halogen on +z:
   !!
   !!     HBr  r = 2.672 bohr, cc-pVDZ   (32 functions)
   !!     HI   r = 3.04  bohr, STO-3G    (28 functions)
   !!
   !! Two molecules because they reach different code: cc-pVDZ on bromine is a
   !! general contraction that shares exponents between shells, so it tests
   !! the merge of duplicate primitives; STO-3G on iodine is segmented and
   !! has a relativistic shift of 132 hartree in the total energy, large
   !! enough that a wrong sign anywhere in the decoupling cannot hide.
   !!
   !! The matrix is compared through its trace, its Frobenius norm and three
   !! elements. Each of those moves by hartrees if the operator is wrong; the
   !! SCF energy then checks that the whole matrix, not only its diagonal,
   !! is the one PySCF builds.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use mqc_error, only: error_t
   use mqc_czt_integrals, only: czt_molecule_t, build_czt_molecule
   use mqc_cgto, only: molecular_basis_type, ANGULAR_FORM_SPHERICAL
   use pic_lapack_interfaces, only: pic_syev
   use mqc_czt_x2c, only: apply_sfx2c1e, sfx2c1e_core_hamiltonian, sfx2c1e_hcore_gradient
   use mqc_czt_rhf, only: run_czt_rhf, rhf_result_t
   use mqc_czt_bridge, only: run_czt_hf
   use mqc_cuest_iface, only: cuest_scf_settings_t
   use mqc_physical_fragment, only: physical_fragment_t
   use mqc_result_types, only: calculation_result_t
   implicit none
   private
   public :: collect_mqc_czt_x2c

   real(dp), parameter :: MATRIX_TOL = 1.0e-8_dp
      !! The matrix is built by the same algebra on the same integrals; what
      !! separates the two is eigensolver rounding on elements of order 10^3.
   real(dp), parameter :: FD_STEP = 1.0e-2_dp
      !! Bohr. Central differences at h and h/2 combined by Richardson
      !! extrapolation, which leaves an error of order h^4.
   real(dp), parameter :: FD_TOL = 2.0e-7_dp
      !! Hartree/bohr, on components up to 45. The differences are of traces
      !! of order 10^3, so they are limited by rounding, not by the step:
      !! the worst component falls from 7e-7 at h = 1e-3 to 2e-7 at 4e-3 and
      !! 9e-8 at 1e-2. A missing or wrong term is of order one.
   real(dp), parameter :: ENERGY_TOL = 1.0e-8_dp
      !! Both SCFs converged to 1e-10 or tighter in the density.

contains

   subroutine collect_mqc_czt_x2c(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("hbr_ccpvdz_core_hamiltonian_matches_pyscf", test_hbr_matrix), &
                  new_unittest("hi_sto3g_core_hamiltonian_matches_pyscf", test_hi_matrix), &
                  new_unittest("hbr_ccpvdz_rhf_energy_matches_pyscf", test_hbr_energy), &
                  new_unittest("hi_sto3g_rhf_energy_matches_pyscf", test_hi_energy), &
                  new_unittest("hbr_ccpvdz_cartesian_rhf_energy_matches_pyscf", &
                               test_hbr_cartesian_energy), &
                  new_unittest("an_ecp_is_refused", test_ecp_refused), &
                  new_unittest("hcore_gradient_matches_finite_differences", &
                               test_gradient_fd), &
                  new_unittest("hbr_ccpvdz_mp2_gradient_matches_pyscf", &
                               test_mp2_gradient), &
                  new_unittest("the_bridge_refuses_what_x2c_does_not_carry", &
                               test_bridge_refusals), &
                  new_unittest("kinetic_part_is_the_dirac_kinetic_energy", &
                               test_kinetic_part) &
                  ]
   end subroutine collect_mqc_czt_x2c

   subroutine test_kinetic_part(error)
      !! The kinetic and potential parts of the X2C core Hamiltonian, on Zn 29+
      !!
      !! X2C-1e is exact for one electron, so the lowest state of a
      !! hydrogen-like ion is the Dirac 1s in the basis given, and the two
      !! parts are the expectation values of the Dirac kinetic energy (rest
      !! energy removed) and of the nuclear attraction. Both are known in
      !! closed form: with `g = sqrt(1 - (Z/c)^2)`,
      !!
      !!     E = c^2 (g - 1),   <V> = -Z^2 / g,   <T> = E - <V>
      !!
      !! which at Z = 30 are -455.52491, -922.37433 and 466.84942 hartree. The
      !! tight references are the same split written out with PySCF's
      !! integrals in this basis -- twenty-five s primitives, 2.0 * 2.5^k --
      !! by `tools/aambs/x2c_kinetic_reference.py`; the closed forms are held
      !! to what that basis can resolve of the Dirac cusp.
      !!
      !! The last check is why the split exists. The non-relativistic kinetic
      !! operator on the same state gives 492.56 hartree, 26 above the kinetic
      !! energy the state has, and it is what the kinetic bond orders would be
      !! made of without it.
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol
      type(molecular_basis_type) :: basis
      type(error_t) :: err
      real(dp), allocatable :: s(:, :), h(:, :), t(:, :), root(:, :), work(:, :)
      real(dp), allocatable :: values(:), state(:)
      real(dp) :: coordinates(3, 1), energy, kinetic, potential, plain
      integer :: k, n, info
      integer, parameter :: N_PRIMITIVES = 25
      real(dp), parameter :: E_REF = -455.5240779919_dp
      real(dp), parameter :: V_REF = -922.3742775377_dp
      real(dp), parameter :: T_REF = 466.8501995534_dp
      real(dp), parameter :: PLAIN_T_REF = 492.5624115065_dp
      real(dp), parameter :: E_DIRAC = -455.5249062691_dp
      real(dp), parameter :: V_DIRAC = -922.3743274362_dp
      real(dp), parameter :: SAME_BASIS_TOL = 2.0e-6_dp
      real(dp), parameter :: BASIS_LIMIT_TOL = 2.0e-3_dp

      call basis%allocate_elements(1)
      basis%angular_form = ANGULAR_FORM_SPHERICAL
      basis%elements(1)%element = "Zn"
      basis%elements(1)%angular_form = ANGULAR_FORM_SPHERICAL
      call basis%elements(1)%allocate_shells(N_PRIMITIVES)
      do k = 1, N_PRIMITIVES
         basis%elements(1)%shells(k)%ang_mom = 0
         call basis%elements(1)%shells(k)%allocate_arrays(1)
         basis%elements(1)%shells(k)%exponents(1) = 2.0_dp*2.5_dp**(k - 1)
         basis%elements(1)%shells(k)%coefficients(1) = 1.0_dp
      end do
      coordinates = 0.0_dp
      call mol%build([30], coordinates, basis, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call apply_sfx2c1e(mol, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, allocated(mol%relativistic_kinetic), &
                 "applying X2C should leave the kinetic part on the molecule")
      if (allocated(error)) return

      ! The lowest eigenvector of h in the metric S, through S^(-1/2).
      n = mol%nao
      call mol%overlap(s)
      allocate (values(n))
      root = s
      call pic_syev(root, values, jobz="V", uplo="U", info=info)
      call check(error, info, 0, "the overlap should diagonalise")
      if (allocated(error)) return
      do k = 1, n
         root(:, k) = root(:, k)/sqrt(sqrt(values(k)))
      end do
      root = matmul(root, transpose(root))
      call mol%core_hamiltonian(h)
      work = matmul(root, matmul(h, root))
      call pic_syev(work, values, jobz="V", uplo="U", info=info)
      call check(error, info, 0, "the core Hamiltonian should diagonalise")
      if (allocated(error)) return
      state = matmul(root, work(:, 1))

      energy = dot_product(state, matmul(h, state))
      kinetic = dot_product(state, matmul(mol%relativistic_kinetic, state))
      potential = energy - kinetic
      call mol%kinetic(t)
      plain = dot_product(state, matmul(t, state))

      call check(error, energy, E_REF, thr=SAME_BASIS_TOL, &
                 message="the 1s energy of Zn 29+ against PySCF in the same basis")
      if (allocated(error)) return
      call check(error, kinetic, T_REF, thr=SAME_BASIS_TOL, &
                 message="the kinetic part against the same split in PySCF's integrals")
      if (allocated(error)) return
      call check(error, potential, V_REF, thr=SAME_BASIS_TOL, &
                 message="the potential part against the same split in PySCF's integrals")
      if (allocated(error)) return
      call check(error, energy, E_DIRAC, thr=BASIS_LIMIT_TOL, &
                 message="the 1s energy against the Dirac closed form")
      if (allocated(error)) return
      call check(error, potential, V_DIRAC, thr=BASIS_LIMIT_TOL, &
                 message="<V> against the Dirac closed form, -Z^2/g")
      if (allocated(error)) return
      call check(error, plain, PLAIN_T_REF, thr=SAME_BASIS_TOL, &
                 message="the non-relativistic kinetic operator on the same state")
      if (allocated(error)) return
      call check(error, plain - kinetic > 25.0_dp, &
                 "the non-relativistic operator should overshoot the kinetic "// &
                 "energy of a Z = 30 1s electron by tens of hartree")
   end subroutine test_kinetic_part

   subroutine hydrogen_halide(z, symbol, r, basis, mol, err)
      integer, intent(in) :: z
      character(len=*), intent(in) :: symbol, basis
      real(dp), intent(in) :: r   !! bohr
      type(czt_molecule_t), intent(out) :: mol
      type(error_t), intent(inout) :: err

      real(dp) :: c(3, 2)
      character(len=2) :: symbols(2)

      c = 0.0_dp
      c(3, 2) = r
      symbols = [character(len=2) :: "H", symbol]
      call build_czt_molecule([1, z], symbols, c, basis, mol, err)
   end subroutine hydrogen_halide

   subroutine check_matrix(error, mol, trace_ref, fro_ref, h11_ref, h12_ref, hnn_ref)
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: trace_ref, fro_ref, h11_ref, h12_ref, hnn_ref

      real(dp), allocatable :: h(:, :)
      real(dp) :: trace
      integer :: i, n

      call mol%core_hamiltonian(h)
      n = size(h, 1)
      trace = 0.0_dp
      do i = 1, n
         trace = trace + h(i, i)
      end do
      call check(error, trace, trace_ref, "trace", thr=MATRIX_TOL, rel=.true.)
      if (allocated(error)) return
      call check(error, sqrt(sum(h**2)), fro_ref, "Frobenius norm", thr=MATRIX_TOL, rel=.true.)
      if (allocated(error)) return
      call check(error, h(1, 1), h11_ref, "h(1,1)", thr=MATRIX_TOL, rel=.true.)
      if (allocated(error)) return
      call check(error, h(1, 2), h12_ref, "h(1,2)", thr=MATRIX_TOL, rel=.true.)
      if (allocated(error)) return
      call check(error, h(n, n), hnn_ref, "h(n,n)", thr=MATRIX_TOL, rel=.true.)
   end subroutine check_matrix

   subroutine relativistic_molecule(z, symbol, r, basis, nao, mol, error)
      integer, intent(in) :: z, nao
      character(len=*), intent(in) :: symbol, basis
      real(dp), intent(in) :: r
      type(czt_molecule_t), intent(out) :: mol
      type(error_type), allocatable, intent(out) :: error

      type(error_t) :: err

      call hydrogen_halide(z, symbol, r, basis, mol, err)
      call check(error,.not. err%has_error(), "building the molecule")
      if (allocated(error)) return
      call check(error, mol%nao, nao, "number of functions")
      if (allocated(error)) return
      call apply_sfx2c1e(mol, err)
      if (err%has_error()) then
         call check(error, .false., "apply_sfx2c1e: "//err%get_message())
      end if
   end subroutine relativistic_molecule

   subroutine test_hbr_matrix(error)
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol

      call relativistic_molecule(35, "Br", 2.672_dp, "cc-pvdz", 32, mol, error)
      if (allocated(error)) return
      call check_matrix(error, mol, -2037.0696504185341_dp, 719.2181452471855_dp, &
                        -13.372252599861737_dp, -11.860813905695675_dp, -17.953039263446883_dp)
   end subroutine test_hbr_matrix

   subroutine test_hi_matrix(error)
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol

      call relativistic_molecule(53, "I", 3.04_dp, "sto-3g", 28, mol, error)
      if (allocated(error)) return
      call check_matrix(error, mol, -5192.137814049329_dp, 1971.2573225757537_dp, &
                        -17.857008850924874_dp, -0.938174822905411_dp, -65.55098875379636_dp)
   end subroutine test_hi_matrix

   subroutine check_energy(error, mol, nelec, e_ref)
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t), intent(in) :: mol
      integer, intent(in) :: nelec
      real(dp), intent(in) :: e_ref

      type(rhf_result_t) :: scf
      type(error_t) :: err

      call run_czt_rhf(mol, nelec, 200, 1.0e-11_dp, 1.0e-9_dp, .false., scf, err)
      call check(error,.not. err%has_error(), "the SCF")
      if (allocated(error)) return
      call check(error, scf%energy, e_ref, "sf-X2C-1e RHF energy", thr=ENERGY_TOL)
   end subroutine check_energy

   subroutine test_hbr_energy(error)
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol

      ! Non-relativistic: -2572.97024145427
      call relativistic_molecule(35, "Br", 2.672_dp, "cc-pvdz", 32, mol, error)
      if (allocated(error)) return
      call check_energy(error, mol, 36, -2597.626993294223_dp)
   end subroutine test_hbr_energy

   subroutine test_hi_energy(error)
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol

      ! Non-relativistic: -6851.2547028402505
      call relativistic_molecule(53, "I", 3.04_dp, "sto-3g", 28, mol, error)
      if (allocated(error)) return
      call check_energy(error, mol, 54, -6983.129188285821_dp)
   end subroutine test_hi_energy

   subroutine test_hbr_cartesian_energy(error)
      !! HBr in Cartesian cc-pVDZ: bromine's d shells become six functions, so
      !! the primitive integrals and the decontraction take the Cartesian
      !! branch
      !!
      !! Reference: the same PySCF run with `mol.cart = True`, 34 functions.
      !! Not HI in Cartesian STO-3G: there a d shell's r^2 component nearly
      !! repeats iodine's s primitives (smallest decontracted overlap
      !! eigenvalue 7e-13), and the X2C energy then depends at 1e-4 hartree on
      !! how that mode is projected out -- PySCF's own number moves 3e-6 under
      !! 1e-15 noise in its integrals. HBr's smallest is 7e-5.
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol
      type(error_t) :: err
      real(dp) :: c(3, 2)
      character(len=2) :: symbols(2)

      c = 0.0_dp
      c(3, 2) = 2.672_dp
      symbols = [character(len=2) :: "H", "Br"]
      call build_czt_molecule([1, 35], symbols, c, "cc-pvdz", mol, err, force_cartesian=.true.)
      call check(error,.not. err%has_error(), "building the Cartesian molecule")
      if (allocated(error)) return
      call check(error, mol%nao, 34, "number of Cartesian functions")
      if (allocated(error)) return
      call apply_sfx2c1e(mol, err)
      call check(error,.not. err%has_error(), "apply_sfx2c1e: "//err%get_message())
      if (allocated(error)) return
      call check_energy(error, mol, 36, -2597.9345906685676_dp)
   end subroutine test_hbr_cartesian_energy

   subroutine test_ecp_refused(error)
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol
      type(error_t) :: err
      real(dp) :: c(3, 2)
      character(len=2) :: symbols(2)

      c = 0.0_dp
      c(3, 2) = 3.04_dp
      symbols = [character(len=2) :: "H", "I"]
      call build_czt_molecule([1, 53], symbols, c, "def2-svp", mol, err, ecp_name="def2-ecp")
      call check(error,.not. err%has_error(), "building the molecule with an ECP")
      if (allocated(error)) return
      call apply_sfx2c1e(mol, err)
      call check(error, err%has_error(), "X2C on an ECP molecule must be refused")
      if (allocated(error)) return
      call check(error, index(err%get_message(), "effective core potential") > 0, &
                 "the refusal names the ECP: "//err%get_message())
   end subroutine test_ecp_refused

   subroutine test_gradient_fd(error)
      !! `sum D dh/dR` against differences of `tr(D h(R))` at a fixed AO density
      !!
      !! Independent of PySCF: whatever the derivative of the decoupling gets
      !! wrong, the differences of the energy-like trace see. A bent H-Br-H, so
      !! no component of any atom vanishes by symmetry, and a fixed density
      !! with off-diagonal structure, so every element of dh is weighted.
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol
      type(error_t) :: err
      real(dp), allocatable :: density(:, :), grad(:, :)
      real(dp) :: coords(3, 3), fd(2), richardson
      character(len=160) :: what
      integer :: i, j, ia, comp, k

      coords = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                        0.3_dp, -0.2_dp, 2.672_dp, &
                        2.1_dp, 0.4_dp, 3.5_dp], [3, 3])
      call build_three(coords, mol, err)
      call check(error,.not. err%has_error(), "building the molecule")
      if (allocated(error)) return
      allocate (density(mol%nao, mol%nao))
      do j = 1, mol%nao
         do i = 1, mol%nao
            density(i, j) = 1.0_dp/(1.0_dp + abs(i - j)) + 0.01_dp*real(i + j, dp)
         end do
      end do

      allocate (grad(3, 3))
      grad = 0.0_dp
      call sfx2c1e_hcore_gradient(mol, density, grad, err)
      call check(error,.not. err%has_error(), "the gradient")
      if (allocated(error)) return

      do ia = 1, 3
         do comp = 1, 3
            do k = 1, 2
               fd(k) = (trace_at(ia, comp, FD_STEP/k) - trace_at(ia, comp, -FD_STEP/k)) &
                       /(2.0_dp*FD_STEP/k)
            end do
            richardson = (4.0_dp*fd(2) - fd(1))/3.0_dp
            write (what, "(a,i0,a,i0,2(a,es22.14))") "atom ", ia, " component ", comp, &
               ": analytic ", grad(comp, ia), " differences ", richardson
            call check(error, grad(comp, ia), richardson, trim(what), thr=FD_TOL)
            if (allocated(error)) return
         end do
      end do

   contains

      function trace_at(atom, direction, step) result(tr)
         !! tr(D h) at a displaced geometry; NaN if building it failed, so the
         !! comparison fails with its message rather than the test crashing
         use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
         integer, intent(in) :: atom, direction
         real(dp), intent(in) :: step
         real(dp) :: tr

         type(czt_molecule_t) :: moved
         type(error_t) :: e
         real(dp) :: c(3, 3)
         real(dp), allocatable :: h(:, :)

         c = coords
         c(direction, atom) = c(direction, atom) + step
         tr = ieee_value(tr, ieee_quiet_nan)
         call build_three(c, moved, e)
         if (e%has_error()) return
         call sfx2c1e_core_hamiltonian(moved, h, e)
         if (e%has_error()) return
         tr = sum(density*h)
      end function trace_at

   end subroutine test_gradient_fd

   subroutine build_three(coords, mol, err)
      real(dp), intent(in) :: coords(3, 3)
      type(czt_molecule_t), intent(out) :: mol
      type(error_t), intent(inout) :: err

      character(len=2) :: symbols(3)

      symbols = [character(len=2) :: "H", "Br", "H"]
      call build_czt_molecule([1, 35, 1], symbols, coords, "sto-3g", mol, err)
   end subroutine build_three

   subroutine test_mp2_gradient(error)
      !! The MP2 gradient over X2C, frozen core, through the bridge
      !!
      !! Reference: PySCF `mp.MP2(mf, frozen=9).Gradients()` over the same
      !! `.sfx2c1e()` reference, its Z-vector solved densely. The
      !! non-relativistic gradient here is -2.259e-3, so a relaxed density
      !! contracted with dT + dV fails by five orders of the tolerance. The
      !! validation suite holds the fitted and unrestricted routines.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: REFERENCE = 3.017079581e-4_dp
         !! dE/dz of bromine, hartree/bohr
      real(dp), parameter :: GRADIENT_TOL = 1.0e-8_dp
      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result

      call hbr_fragment(fragment)
      settings%basis_set = "cc-pvdz"
      settings%relativistic = "sfx2c1e"
      settings%run_mp2 = .true.
      settings%freeze_core = .true.
      settings%n_frozen_core = 9
      settings%energy_tol = 1.0e-12_dp
      settings%grad_tol = 1.0e-8_dp
      call run_czt_hf(settings, fragment, result, want_gradient=.true.)
      if (result%has_error) then
         call check(error, .false., "the MP2 gradient: "//result%error%get_message())
         return
      end if
      call check(error, result%has_gradient, "no gradient came back")
      if (allocated(error)) return
      call check(error, result%gradient(3, 2), REFERENCE, "bromine", thr=GRADIENT_TOL)
      if (allocated(error)) return
      call check(error, result%gradient(3, 1), -REFERENCE, "hydrogen", thr=GRADIENT_TOL)
   end subroutine test_mp2_gradient

   subroutine hbr_fragment(fragment)
      !! HBr at 2.672 bohr along z, hydrogen at the origin
      type(physical_fragment_t), intent(out) :: fragment

      fragment%n_atoms = 2
      fragment%charge = 0
      fragment%multiplicity = 1
      fragment%nelec = 36
      fragment%n_caps = 0
      allocate (fragment%element_numbers(2), fragment%coordinates(3, 2))
      fragment%element_numbers = [1, 35]
      fragment%coordinates = 0.0_dp
      fragment%coordinates(3, 2) = 2.672_dp
   end subroutine hbr_fragment

   subroutine test_bridge_refusals(error)
      !! What would come back non-relativistic beside an X2C energy is refused
      !! by name in the bridge, before the SCF runs
      !!
      !! These are the refusals that keep a property computed from
      !! non-relativistic operators out of an X2C run. The schema cannot make
      !! them: it does not know which driver will ask for what.
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(physical_fragment_t) :: fragment
      type(calculation_result_t) :: result

      call hbr_fragment(fragment)
      settings%basis_set = "sto-3g"
      settings%relativistic = "sfx2c1e"

      settings%nmr_shielding = .true.
      call run_czt_hf(settings, fragment, result)
      call expect_refusal("NMR properties")
      if (allocated(error)) return
      settings%nmr_shielding = .false.

      settings%polarizability = .true.
      call run_czt_hf(settings, fragment, result)
      call expect_refusal("polarizability")
      if (allocated(error)) return
      settings%polarizability = .false.

      settings%charges_scheme = "hirshfeld"
      call run_czt_hf(settings, fragment, result)
      call expect_refusal("Hirshfeld")
      if (allocated(error)) return
      deallocate (settings%charges_scheme)

      ! The Fukui indices reach the same free atoms, by default.
      settings%fukui_population = "hirshfeld"
      call run_czt_hf(settings, fragment, result)
      call expect_refusal("Fukui")
      if (allocated(error)) return
      deallocate (settings%fukui_population)

      ! The bonding tables run under X2C; resolving the energy does not,
      ! because the nuclear attraction is not split nucleus by nucleus there.
      settings%bonding_analysis = "gms_quao"
      settings%bonding_energy = .true.
      call run_czt_hf(settings, fragment, result)
      call expect_refusal("energy resolution")
      if (allocated(error)) return
      settings%bonding_energy = .false.

      ! The no-sharing analysis and the adaptation split are that resolution
      ! under two other keywords.
      settings%bonding_no_sharing = .true.
      call run_czt_hf(settings, fragment, result)
      call expect_refusal("energy resolution", also="no_sharing")
      if (allocated(error)) return
      settings%bonding_no_sharing = .false.

      settings%bonding_adaptation_split = .true.
      call run_czt_hf(settings, fragment, result)
      call expect_refusal("energy resolution", also="adaptation_split")
      if (allocated(error)) return
      settings%bonding_adaptation_split = .false.

      ! The tables themselves run under X2C, on a minimal basis made with it.
      ! The default set was not, and neither was the regenerated one: both
      ! are refused before the SCF, where they used to be a warning after it.
      call run_czt_hf(settings, fragment, result)
      call expect_refusal("properties.bonding_analysis.minimal_basis", also="'aambs'")
      if (allocated(error)) return
      settings%bonding_minimal_basis = "aambs-nr"
      call run_czt_hf(settings, fragment, result)
      call expect_refusal("'aambs-nr'")
      if (allocated(error)) return

      ! And the other way round: the X2C set under a non-relativistic molecule.
      settings%relativistic = "none"
      settings%bonding_minimal_basis = "aambs-x2c"
      call run_czt_hf(settings, fragment, result)
      call check(error, result%has_error, &
                 "an sf-X2C-1e minimal basis on a non-relativistic molecule was not refused")
      if (allocated(error)) return
      call check(error,.not. result%has_energy, &
                 "the mismatch was found after the SCF and not before it")
      if (allocated(error)) return
      call check(error, index(result%error%get_message(), "'aambs-x2c'") > 0 .and. &
                 index(result%error%get_message(), "non-relativistic") > 0 .and. &
                 index(result%error%get_message(), &
                       "properties.bonding_analysis.minimal_basis") > 0, &
                 "the refusal does not name the set and the keyword: "// &
                 result%error%get_message())

   contains

      subroutine expect_refusal(what, also)
         character(len=*), intent(in) :: what
         character(len=*), intent(in), optional :: also
            !! Something else the message has to say

         call check(error, result%has_error, what//" with X2C was not refused")
         if (allocated(error)) return
         call check(error,.not. result%has_energy, &
                    what//" with X2C was refused after the SCF and not before it")
         if (allocated(error)) return
         call check(error, index(result%error%get_message(), "sfx2c1e") > 0 .and. &
                    index(result%error%get_message(), what) > 0, &
                    "the refusal does not name "//what//": "//result%error%get_message())
         if (allocated(error)) return
         if (present(also)) then
            call check(error, index(result%error%get_message(), also) > 0, &
                       "the refusal does not say "//also//": "//result%error%get_message())
         end if
         call result%destroy()
      end subroutine expect_refusal
   end subroutine test_bridge_refusals

end module test_mqc_czt_x2c

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_czt_x2c, only: collect_mqc_czt_x2c
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_czt_x2c", collect_mqc_czt_x2c)]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, '(i0, 1x, a)') stat, "test(s) failed!"
      error stop
   end if
end program tester
