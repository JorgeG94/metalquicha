!! A symmetry-adapted SCF against the same SCF without symmetry
module test_mqc_czt_sym_scf
   !! `run_czt_rhf` and `run_czt_uhf` with a `symmetry` argument.
   !!
   !! Symmetry changes how the orbitals are found, not what they are, so the
   !! reference for every energy here is the same driver run without it. What
   !! symmetry adds is the label of each orbital, and that is pinned to
   !! PySCF 2.15.1's occupations per irrep -- which also pins the frame and the
   !! irrep order, because swapping two axes swaps B1 with B2.
   !!
   !! Every molecule is turned off its axes first: the SCF runs in the frame the
   !! atoms were given in, and an aligned molecule would not test that.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp, int64
   use mqc_error, only: error_t
   use mqc_physical_constants, only: ANGSTROM_TO_BOHR
   use mqc_sym_geom, only: sym_geom_t, sym_geom_detect
   use mqc_czt_integrals, only: czt_molecule_t, build_czt_molecule
   use mqc_czt_sym_ao, only: sym_ao_t
   use mqc_czt_sym_frame, only: sym_ao_in_input_frame
   use mqc_czt_rhf, only: rhf_result_t, run_czt_rhf, run_czt_uhf
   use mqc_czt_xc, only: xc_context_t, xc_context_create, xc_available
   use mqc_czt_direct, only: schwarz_bounds, build_fock_direct, direct_stats_t
   use mqc_scf_symmetry, only: symmetry_orthogonalizer, symmetrize_blocked
   use mqc_czt_gradient, only: two_electron_gradient, symmetrize_gradient, czt_scf_gradient
   implicit none
   private
   public :: collect_mqc_czt_sym_scf_tests

   real(dp), parameter :: E_TOL = 1.0e-11_dp, D_TOL = 1.0e-9_dp
   real(dp), parameter :: SAME = 1.0e-9_dp   !! two converged runs of one state

contains

   subroutine collect_mqc_czt_sym_scf_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("water_rhf_c2v", test_water_rhf), &
                  new_unittest("ethylene_rhf_d2h", test_ethylene_rhf), &
                  new_unittest("water_cation_uhf", test_cation_uhf), &
                  new_unittest("water_cation_rohf", test_cation_rohf), &
                  new_unittest("water_b3lyp", test_water_dft), &
                  new_unittest("skeleton_fock_build", test_skeleton), &
                  new_unittest("skeleton_gradient", test_skeleton_gradient), &
                  new_unittest("occupations_per_irrep", test_occupations), &
                  new_unittest("direct_minimisation_is_refused", test_refused) &
                  ]
   end subroutine collect_mqc_czt_sym_scf_tests

   pure function turn(axis, theta) result(m)
      !! The rotation by `theta` about `axis` (Rodrigues)
      real(dp), intent(in) :: axis(3), theta
      real(dp) :: m(3, 3), a(3), kx(3, 3)
      integer :: i

      a = axis/norm2(axis)
      kx = reshape([0.0_dp, a(3), -a(2), -a(3), 0.0_dp, a(1), a(2), -a(1), 0.0_dp], [3, 3])
      m = sin(theta)*kx + (1.0_dp - cos(theta))*matmul(kx, kx)
      do i = 1, 3
         m(i, i) = m(i, i) + 1.0_dp
      end do
   end function turn

   subroutine water(basis, mol, ao, group, error, spherical)
      !! C2v water, turned and moved off the origin, with its SO basis
      character(len=*), intent(in) :: basis
      logical, intent(in), optional :: spherical   !! Default false: Cartesian d
      type(czt_molecule_t), intent(out) :: mol
      type(sym_ao_t), intent(out) :: ao
      character(len=3), intent(out) :: group
      type(error_t), intent(inout) :: error

      type(sym_geom_t) :: geom
      real(dp) :: r(3, 3)
      integer :: i
      logical :: cartesian

      cartesian = .true.
      if (present(spherical)) cartesian = .not. spherical
      r = ANGSTROM_TO_BOHR*reshape([0.0_dp, 0.0_dp, 0.1173_dp, &
                                    0.0_dp, 0.7572_dp, -0.4692_dp, &
                                    0.0_dp, -0.7572_dp, -0.4692_dp], [3, 3])
      r = matmul(turn([1.0_dp, -2.0_dp, 0.5_dp], 0.83_dp), r)
      do i = 1, 3
         r(:, i) = r(:, i) + [0.4_dp, -0.3_dp, 0.9_dp]
      end do
      geom = sym_geom_detect(r, [8, 1, 1], error)
      if (error%has_error()) return
      group = geom%group%name
      call build_czt_molecule([8, 1, 1], ["O ", "H ", "H "], geom%r_sym, basis, mol, error, &
                              force_cartesian=cartesian)
      if (error%has_error()) return
      call sym_ao_in_input_frame(mol, geom, ao, error)
   end subroutine water

   subroutine ethylene(r)
      !! Planar D2h ethylene lying along no axis, Bohr
      real(dp), intent(out) :: r(3, 6)

      r = ANGSTROM_TO_BOHR*reshape([ &
                                   0.526520450515_dp, 0.324448380767_dp, 0.256397569036_dp, &
                                   -0.526520450515_dp, -0.324448380767_dp, -0.256397569036_dp, &
                                   0.451912789164_dp, 1.363287665810_dp, 0.564038003178_dp, &
                                   1.485992847902_dp, -0.169126365123_dp, 0.379656194986_dp, &
                                   -1.485992847902_dp, 0.169126365123_dp, -0.379656194986_dp, &
                                   -0.451912789164_dp, -1.363287665810_dp, -0.564038003178_dp], [3, 6])
   end subroutine ethylene

   pure function occupied(irreps, n_occ, n_irrep) result(counts)
      !! How many of the first `n_occ` orbitals fall in each irrep
      integer, intent(in) :: irreps(:), n_occ, n_irrep
      integer :: counts(n_irrep)
      integer :: i

      counts = 0
      do i = 1, n_occ
         counts(irreps(i)) = counts(irreps(i)) + 1
      end do
   end function occupied

   subroutine test_water_rhf(error)
      !! Energy and orbital energies are those of the run without symmetry,
      !! and the occupied orbitals are 3 A1, 1 B1 and 1 B2.
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol
      type(sym_ao_t) :: ao
      type(rhf_result_t) :: plain, sym
      type(error_t) :: err
      character(len=3) :: group

      call water("6-31g*", mol, ao, group, err)
      call check(error,.not. err%has_error() .and. group == "C2v", "water must be C2v: "//err%get_message())
      if (allocated(error)) return
      call run_czt_rhf(mol, 10, 100, E_TOL, D_TOL, .false., plain, err)
      call run_czt_rhf(mol, 10, 100, E_TOL, D_TOL, .false., sym, err, symmetry=ao)
      call check(error,.not. err%has_error() .and. plain%converged .and. sym%converged, &
                 "both must converge: "//err%get_message())
      if (allocated(error)) return
      call check(error, abs(sym%energy - plain%energy) < SAME, "symmetry changed the energy")
      if (allocated(error)) return
      call check(error, maxval(abs(sym%orbital_energies - plain%orbital_energies)) < 1.0e-7_dp, &
                 "symmetry changed the orbital energies")
      if (allocated(error)) return
      call check(error, allocated(sym%orbital_irreps) .and. .not. allocated(plain%orbital_irreps), &
                 "labels come with symmetry and only with it")
      if (allocated(error)) return
      call check(error, all(occupied(sym%orbital_irreps, 5, 4) == [3, 0, 1, 1]), &
                 "occupied orbitals per irrep are not pyscf's")
   end subroutine test_water_rhf

   subroutine test_ethylene_rhf(error)
      !! D2h, spherical d functions, and a molecule lying along no axis
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: Z(6) = [6, 6, 1, 1, 1, 1]
      character(len=2), parameter :: SYMBOLS(6) = ["C ", "C ", "H ", "H ", "H ", "H "]
      type(sym_geom_t) :: geom
      type(czt_molecule_t) :: mol
      type(sym_ao_t) :: ao
      type(rhf_result_t) :: plain, sym
      type(error_t) :: err
      real(dp) :: r(3, 6)

      call ethylene(r)
      geom = sym_geom_detect(r, Z, err)
      call build_czt_molecule(Z, SYMBOLS, geom%r_sym, "cc-pvdz", mol, err)
      call sym_ao_in_input_frame(mol, geom, ao, err)
      call check(error,.not. err%has_error() .and. geom%group%name == "D2h", &
                 "ethylene must be D2h: "//err%get_message())
      if (allocated(error)) return
      call run_czt_rhf(mol, 16, 100, E_TOL, D_TOL, .false., plain, err)
      call run_czt_rhf(mol, 16, 100, E_TOL, D_TOL, .false., sym, err, symmetry=ao)
      call check(error,.not. err%has_error() .and. plain%converged .and. sym%converged, &
                 "both must converge: "//err%get_message())
      if (allocated(error)) return
      call check(error, abs(sym%energy - plain%energy) < SAME, "symmetry changed the energy")
      if (allocated(error)) return
      ! Ag B1g B2g B3g Au B1u B2u B3u
      call check(error, all(occupied(sym%orbital_irreps, 8, 8) == [3, 0, 0, 1, 0, 2, 1, 1]), &
                 "occupied orbitals per irrep are not pyscf's")
   end subroutine test_ethylene_rhf

   subroutine test_cation_uhf(error)
      !! The 2B1 cation: the hole is in the beta B1 orbital
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol
      type(sym_ao_t) :: ao
      type(rhf_result_t) :: plain, sym
      type(error_t) :: err
      character(len=3) :: group

      call water("6-31g*", mol, ao, group, err)
      call run_czt_uhf(mol, 9, 2, 200, E_TOL, D_TOL, .false., plain, err)
      call run_czt_uhf(mol, 9, 2, 200, E_TOL, D_TOL, .false., sym, err, symmetry=ao)
      call check(error,.not. err%has_error() .and. plain%converged .and. sym%converged, &
                 "both must converge: "//err%get_message())
      if (allocated(error)) return
      call check(error, abs(sym%energy - plain%energy) < SAME, "symmetry changed the energy")
      if (allocated(error)) return
      call check(error, all(occupied(sym%orbital_irreps, 5, 4) == [3, 0, 1, 1]) .and. &
                 all(occupied(sym%orbital_irreps_beta, 4, 4) == [3, 0, 0, 1]), &
                 "occupied orbitals per irrep and spin are not pyscf's")
   end subroutine test_cation_uhf

   subroutine test_cation_rohf(error)
      !! A restricted open shell has one set of orbitals, so one set of labels
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol
      type(sym_ao_t) :: ao
      type(rhf_result_t) :: plain, sym
      type(error_t) :: err
      character(len=3) :: group

      call water("6-31g*", mol, ao, group, err)
      call run_czt_uhf(mol, 9, 2, 200, E_TOL, D_TOL, .false., plain, err, restricted_open=.true.)
      call run_czt_uhf(mol, 9, 2, 200, E_TOL, D_TOL, .false., sym, err, restricted_open=.true., &
                       symmetry=ao)
      call check(error,.not. err%has_error() .and. plain%converged .and. sym%converged, &
                 "both must converge: "//err%get_message())
      if (allocated(error)) return
      call check(error, abs(sym%energy - plain%energy) < SAME, "symmetry changed the energy")
      if (allocated(error)) return
      call check(error, all(sym%orbital_irreps == sym%orbital_irreps_beta) .and. &
                 all(occupied(sym%orbital_irreps, 5, 4) == [3, 0, 1, 1]), &
                 "the singly occupied orbital is not B1")
   end subroutine test_cation_rohf

   subroutine test_water_dft(error)
      !! The quadrature grid is not symmetric in the frame the molecule is
      !! given in, so this is the case where the Fock matrix really does carry
      !! something between irreps for the SCF to take out.
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol
      type(sym_ao_t) :: ao
      type(rhf_result_t) :: plain, sym
      type(xc_context_t) :: xc
      type(error_t) :: err
      character(len=3) :: group
      real(dp), allocatable :: g_plain(:, :), g_sym(:, :), part(:, :)

      if (.not. xc_available()) return
      call water("6-31g*", mol, ao, group, err)
      call xc_context_create(mol, "b3lyp", xc, err, level=3)
      call check(error,.not. err%has_error(), "the context must build: "//err%get_message())
      if (allocated(error)) return
      call run_czt_rhf(mol, 10, 100, E_TOL, D_TOL, .false., plain, err, xc=xc)
      call run_czt_rhf(mol, 10, 100, E_TOL, D_TOL, .false., sym, err, xc=xc, symmetry=ao)
      call check(error,.not. err%has_error() .and. plain%converged .and. sym%converged, &
                 "both must converge: "//err%get_message())
      if (allocated(error)) return
      call check(error, abs(sym%energy - plain%energy) < 1.0e-8_dp, "symmetry changed the energy")
      if (allocated(error)) return
      call check(error, all(occupied(sym%orbital_irreps, 5, 4) == [3, 0, 1, 1]), &
                 "occupied orbitals per irrep are not pyscf's")
      if (allocated(error)) return

      ! The same grid puts a part into the gradient that is not totally
      ! symmetric. With the group it is taken out, and what is left is the
      ! symmetric part of the plain gradient.
      call czt_scf_gradient(mol, plain%density, orbitals=plain%orbitals, &
                            orbital_energies=plain%orbital_energies, &
                            n_occupied=plain%n_occupied, gradient=g_plain, error=err, xc=xc)
      call czt_scf_gradient(mol, sym%density, orbitals=sym%orbitals, &
                            orbital_energies=sym%orbital_energies, &
                            n_occupied=sym%n_occupied, gradient=g_sym, error=err, xc=xc, &
                            atom_images=ao%atom_images, atom_ops=ao%atom_ops)
      call check(error,.not. err%has_error(), "gradients: "//err%get_message())
      if (allocated(error)) return
      part = g_plain
      call symmetrize_gradient(part, ao%atom_images, ao%atom_ops)
      ! 4.8e-7 here; were it nothing, the checks below would prove nothing.
      call check(error, maxval(abs(part - g_plain)) > 1.0e-8_dp, &
                 "the plain gradient has no asymmetric part to remove")
      if (allocated(error)) return
      call check(error, maxval(abs(part - g_sym)) < 1.0e-8_dp, &
                 "the gradient with the group is not the symmetric part of the plain one")
      if (allocated(error)) return
      part = g_sym
      call symmetrize_gradient(part, ao%atom_images, ao%atom_ops)
      call check(error, maxval(abs(part - g_sym)) < 1.0e-12_dp, &
                 "the gradient with the group is not totally symmetric")
   end subroutine test_water_dft

   subroutine test_skeleton(error)
      !! One quartet of every symmetry-equivalent set, weighted by the size of
      !! the set, gives a matrix whose totally symmetric part is the Fock
      !! matrix -- and it has to cost fewer integrals, or it is not a skeleton.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: Z(6) = [6, 6, 1, 1, 1, 1]
      character(len=2), parameter :: SYMBOLS(6) = ["C ", "C ", "H ", "H ", "H ", "H "]
      type(sym_geom_t) :: geom
      type(czt_molecule_t) :: mol
      type(sym_ao_t) :: ao
      type(rhf_result_t) :: scf
      type(direct_stats_t) :: full_stats, skel_stats
      type(error_t) :: err
      real(dp), allocatable :: s(:, :), h(:, :), bounds(:, :), full(:, :), skel(:, :), x(:, :)
      integer, allocatable :: blocks(:), no_images(:, :)
      real(dp) :: r(3, 6)
      integer :: n_mo

      call ethylene(r)
      geom = sym_geom_detect(r, Z, err)
      call build_czt_molecule(Z, SYMBOLS, geom%r_sym, "cc-pvdz", mol, err)
      call sym_ao_in_input_frame(mol, geom, ao, err)
      call run_czt_rhf(mol, 16, 100, E_TOL, D_TOL, .false., scf, err, symmetry=ao)
      call check(error,.not. err%has_error() .and. scf%converged, "reference: "//err%get_message())
      if (allocated(error)) return

      call mol%overlap(s)
      allocate (h(mol%nao, mol%nao), full(mol%nao, mol%nao), skel(mol%nao, mol%nao))
      h = 0.0_dp
      call schwarz_bounds(mol, bounds, err)
      ! Unallocated images are the same as none: the plain build.
      call build_fock_direct(mol, h, scf%density, bounds, full, full_stats, err, &
                             atom_images=no_images)
      call build_fock_direct(mol, h, scf%density, bounds, skel, skel_stats, err, &
                             atom_images=ao%atom_images)
      call check(error,.not. err%has_error(), "builds: "//err%get_message())
      if (allocated(error)) return
      call check(error, maxval(abs(skel - full)) > 1.0e-3_dp, &
                 "a skeleton is not the Fock matrix until it is symmetrised")
      if (allocated(error)) return

      call symmetry_orthogonalizer(s, ao%u, ao%irrep_dim, x, blocks, n_mo, err)
      call symmetrize_blocked(skel, s, x, blocks)
      call symmetrize_blocked(full, s, x, blocks)
      call check(error, maxval(abs(skel - full)) < 1.0e-9_dp, &
                 "the symmetrised skeleton is not the Fock matrix")
      if (allocated(error)) return
      ! D2h has eight operations, but every atom of ethylene lies on a mirror
      ! plane, so many quartets are their own images: 1520 of 5562 are computed.
      call check(error, 3*skel_stats%quartets_computed < full_stats%quartets_computed, &
                 "the skeleton build computed too many quartets to be one")
   end subroutine test_skeleton

   subroutine test_skeleton_gradient(error)
      !! The two-electron gradient from one quartet of every equivalent set
      !! is the one from all of them, on a molecule lying along no axis so
      !! that the operations are not diagonal in the frame the forces are in.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: Z(6) = [6, 6, 1, 1, 1, 1]
      character(len=2), parameter :: SYMBOLS(6) = ["C ", "C ", "H ", "H ", "H ", "H "]
      type(sym_geom_t) :: geom
      type(czt_molecule_t) :: mol
      type(sym_ao_t) :: ao
      type(rhf_result_t) :: scf
      type(error_t) :: err
      real(dp), allocatable :: full(:, :), skel(:, :), again(:, :), half(:, :)
      integer, allocatable :: no_images(:, :)
      integer(int64) :: n_full, n_skel
      real(dp) :: r(3, 6)

      call ethylene(r)
      geom = sym_geom_detect(r, Z, err)
      call build_czt_molecule(Z, SYMBOLS, geom%r_sym, "cc-pvdz", mol, err)
      call sym_ao_in_input_frame(mol, geom, ao, err)
      call run_czt_rhf(mol, 16, 100, E_TOL, D_TOL, .false., scf, err, symmetry=ao)
      call check(error,.not. err%has_error() .and. scf%converged, "reference: "//err%get_message())
      if (allocated(error)) return

      allocate (full(3, 6), skel(3, 6))
      full = 0.0_dp
      skel = 0.0_dp
      ! Unallocated images are the same as none: every quartet.
      call two_electron_gradient(mol, scf%density, full, err, atom_images=no_images, &
                                 n_quartets=n_full)
      call two_electron_gradient(mol, scf%density, skel, err, atom_images=ao%atom_images, &
                                 atom_ops=ao%atom_ops, n_quartets=n_skel)
      call check(error,.not. err%has_error(), "gradients: "//err%get_message())
      if (allocated(error)) return
      call check(error, maxval(abs(full)) > 1.0e-2_dp, "the full gradient is empty")
      if (allocated(error)) return
      call check(error, maxval(abs(skel - full)) < 1.0e-9_dp, &
                 "the skeleton gradient is not the gradient")
      if (allocated(error)) return
      ! The same bound as the Fock build's, and for the same reason.
      call check(error, 3_int64*n_skel < n_full, &
                 "the skeleton gradient differentiated too many quartets to be one")
      if (allocated(error)) return

      ! The operations themselves: a gradient that is already symmetric is
      ! left alone, which it is not if they are in the wrong frame.
      again = full
      call symmetrize_gradient(again, ao%atom_images, ao%atom_ops)
      call check(error, maxval(abs(again - full)) < 1.0e-9_dp, &
                 "symmetrising moved a symmetric gradient")
      if (allocated(error)) return

      ! Spin densities take the other exchange branch; halves of a closed
      ! shell must give the closed-shell answer.
      half = 0.5_dp*scf%density
      skel = 0.0_dp
      call two_electron_gradient(mol, scf%density, skel, err, density_alpha=half, &
                                 density_beta=half, atom_images=ao%atom_images, &
                                 atom_ops=ao%atom_ops)
      call check(error,.not. err%has_error() .and. maxval(abs(skel - full)) < 1.0e-9_dp, &
                 "the skeleton gradient from spin densities is not the gradient")
      if (allocated(error)) return

      ! The long-range exchange pass of a range-separated functional.
      full = 0.0_dp
      skel = 0.0_dp
      call two_electron_gradient(mol, scf%density, full, err, exx_fraction=0.5_dp, &
                                 omega=0.3_dp, with_coulomb=.false.)
      call two_electron_gradient(mol, scf%density, skel, err, exx_fraction=0.5_dp, &
                                 omega=0.3_dp, with_coulomb=.false., &
                                 atom_images=ao%atom_images, atom_ops=ao%atom_ops)
      call check(error,.not. err%has_error() .and. maxval(abs(full)) > 1.0e-3_dp &
                 .and. maxval(abs(skel - full)) < 1.0e-9_dp, &
                 "the attenuated skeleton exchange gradient is not the gradient")
      if (allocated(error)) return

      ! Images without operations cannot be put back together.
      call two_electron_gradient(mol, scf%density, skel, err, atom_images=ao%atom_images)
      call check(error, err%has_error(), "images without operations were accepted")
   end subroutine test_skeleton_gradient

   subroutine test_occupations(error)
      !! States the aufbau filling does not reach, against PySCF 2.15.1 with
      !! `irrep_nelec`: the water cation with its hole in the 3a1 orbital
      !! (unrestricted, 2A1) and in the 1b2 orbital (restricted open, 2B2).
      !! cc-pVDZ, whose tables here and in PySCF agree; the 6-31G* ones differ
      !! in the eighth decimal.
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: E_2A1_UHF = -75.5472698010_dp
      real(dp), parameter :: E_2B2_ROHF = -75.3857022230_dp
      type(czt_molecule_t) :: mol
      type(sym_ao_t) :: ao
      type(rhf_result_t) :: r
      type(error_t) :: err
      character(len=3) :: group
      integer, allocatable :: alpha(:), beta(:)

      call water("cc-pvdz", mol, ao, group, err, spherical=.true.)
      alpha = [3, 0, 1, 1]
      beta = [2, 0, 1, 1]
      call run_czt_uhf(mol, 9, 2, 200, E_TOL, D_TOL, .false., r, err, symmetry=ao, &
                       irrep_occupied=alpha, irrep_occupied_beta=beta)
      call check(error,.not. err%has_error() .and. r%converged, "2A1: "//err%get_message())
      if (allocated(error)) return
      call check(error, abs(r%energy - E_2A1_UHF) < 1.0e-8_dp, "2A1 is not pyscf's")
      if (allocated(error)) return
      call check(error, all(occupied(r%orbital_irreps_beta, 4, 4) == beta), &
                 "the beta orbitals are not the ones asked for")
      if (allocated(error)) return

      beta = [3, 0, 1, 0]
      call run_czt_uhf(mol, 9, 2, 200, E_TOL, D_TOL, .false., r, err, symmetry=ao, &
                       irrep_occupied=alpha, irrep_occupied_beta=beta, restricted_open=.true.)
      call check(error,.not. err%has_error() .and. r%converged, "2B2: "//err%get_message())
      if (allocated(error)) return
      call check(error, abs(r%energy - E_2B2_ROHF) < 1.0e-8_dp, "2B2 is not pyscf's")
      if (allocated(error)) return
      ! One set of orbitals: the four doubly occupied ones, then the open b2.
      call check(error, all(occupied(r%orbital_irreps, 4, 4) == beta) .and. &
                 r%orbital_irreps(5) == 4, "the open shell is not the b2 orbital")
      if (allocated(error)) return

      ! Eleven orbitals for nine electrons.
      alpha = [4, 0, 1, 1]
      call run_czt_uhf(mol, 9, 2, 200, E_TOL, D_TOL, .false., r, err, symmetry=ao, &
                       irrep_occupied=alpha, irrep_occupied_beta=beta)
      call check(error, err%has_error(), "occupations that do not add up must be refused")
   end subroutine test_occupations

   subroutine test_refused(error)
      !! What rotates orbitals between irreps is named, not run
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol
      type(sym_ao_t) :: ao
      type(rhf_result_t) :: r
      type(error_t) :: err
      character(len=3) :: group

      call water("6-31g*", mol, ao, group, err)
      call run_czt_rhf(mol, 10, 100, E_TOL, D_TOL, .false., r, err, gdm=.true., symmetry=ao)
      call check(error, err%has_error(), "direct minimisation with symmetry must be refused")
      if (allocated(error)) return
      call check(error, index(err%get_message(), "keywords.scf.gdm") > 0, &
                 "the refusal must name the keyword: "//err%get_message())
   end subroutine test_refused

end module test_mqc_czt_sym_scf

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_czt_sym_scf, only: collect_mqc_czt_sym_scf_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0

   testsuites = [ &
                new_testsuite("mqc_czt_sym_scf", collect_mqc_czt_sym_scf_tests) &
                ]

   do is = 1, size(testsuites)
      write (*, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if

end program tester
