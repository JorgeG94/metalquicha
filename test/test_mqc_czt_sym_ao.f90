!! AO maps of the point-group operations and the SO basis
module test_mqc_czt_sym_ao
   !! `mqc_czt_sym_ao`.
   !!
   !! Most cases run on a hand-made shell list with a hand-made atom
   !! permutation: no molecule, no basis file and no integral, so what they pin
   !! is the map itself. The component signs of the spherical harmonics are
   !! compared with the closed form for a real harmonic, which is independent
   !! of the transform table they are read from.
   !!
   !! Two cases use a real molecule, for the one thing arrays cannot show: that
   !! the maps are those of *this* basis, so the overlap matrix is invariant and
   !! block diagonal in the SO basis. Their SO counts per irrep are pyscf
   !! 2.14.0's (`mol.symm_orb`) for the same molecule and basis.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use mqc_error, only: error_t
   use mqc_physical_constants, only: ANGSTROM_TO_BOHR
   use mqc_sym_group, only: sym_group_t, sym_group_from_name
   use mqc_sym_geom, only: sym_geom_t, sym_geom_detect
   use mqc_czt_integrals, only: czt_molecule_t, build_czt_molecule
   use mqc_czt_sym_ao, only: sym_shells_t, sym_ao_t, sym_ao_build, sym_ao_from_molecule, &
                             sym_ao_symmetrize, sym_ao_component_signs
   implicit none
   private
   public :: collect_mqc_czt_sym_ao_tests

contains

   subroutine collect_mqc_czt_sym_ao_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("cartesian_component_signs", test_cartesian_signs), &
                  new_unittest("spherical_signs_match_the_closed_form", test_spherical_signs), &
                  new_unittest("spherical_shell_beyond_the_tables_is_refused", test_lmax_refused), &
                  new_unittest("minimal_water_maps_and_so_counts", test_minimal_water), &
                  new_unittest("so_basis_is_orthonormal_and_complete", test_so_basis), &
                  new_unittest("general_contraction_keeps_its_layout", test_general_contraction), &
                  new_unittest("symmetrize_is_a_projection", test_symmetrize), &
                  new_unittest("unequal_shells_on_equivalent_atoms_are_refused", test_unequal_refused), &
                  new_unittest("permutation_table_must_match_the_group", test_bad_perm), &
                  new_unittest("water_ccpvdz_overlap_blocks", test_water_overlap), &
                  new_unittest("ethylene_ccpvdz_overlap_blocks", test_ethylene_overlap), &
                  new_unittest("molecule_off_the_standard_frame_is_refused", test_frame_refused) &
                  ]
   end subroutine collect_mqc_czt_sym_ao_tests

   subroutine minimal_water(shells, group, perm)
      !! O with two s shells and a p shell, an s shell on each H, in C2v with
      !! the molecule in the yz plane: C2z and the mirror that flips y swap the
      !! hydrogens, the mirror that flips x fixes every atom.
      type(sym_shells_t), intent(out) :: shells
      type(sym_group_t), intent(out) :: group
      integer, allocatable, intent(out) :: perm(:, :)
      type(error_t) :: err

      shells%cartesian = .true.
      shells%nao = 7
      shells%atom = [1, 1, 1, 2, 3]
      shells%l = [0, 0, 1, 0, 0]
      shells%nctr = [1, 1, 1, 1, 1]
      shells%first = [1, 2, 3, 6, 7]
      shells%radial = [1, 2, 3, 4, 4]
      group = sym_group_from_name("C2v", err)
      ! operations in the group's order: E, C2z, sx, sy
      perm = reshape([1, 2, 3, 1, 3, 2, 1, 2, 3, 1, 3, 2], [3, 4])
   end subroutine minimal_water

   subroutine test_cartesian_signs(error)
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      integer :: s(10)

      ! d components are xx, xy, xz, yy, yz, zz; C2z (mask 3) flips x and y
      call sym_ao_component_signs(.true., 2, 3, s, err)
      call check(error, all(s(1:6) == [1, 1, -1, 1, -1, 1]), "d under C2z")
      if (allocated(error)) return
      ! the mirror that flips x (mask 1)
      call sym_ao_component_signs(.true., 2, 1, s, err)
      call check(error, all(s(1:6) == [1, -1, -1, 1, 1, 1]), "d under sx")
      if (allocated(error)) return
      ! f starts xxx, xxy, xxz and ends zzz; the inversion (mask 7) is odd on all ten
      call sym_ao_component_signs(.true., 3, 7, s, err)
      call check(error, all(s == -1), "f under the inversion")
      if (allocated(error)) return
      call sym_ao_component_signs(.true., 1, 4, s, err)
      call check(error, all(s(1:3) == [1, 1, -1]), "p under sz")
   end subroutine test_cartesian_signs

   pure function harmonic_sign(l, m, mask) result(sg)
      !! Sign of the real solid harmonic (l, m) under a sign operation: the
      !! cosine-type ones (m >= 0) go as (-1)^m when x flips and are even in y,
      !! the sine-type ones as (-1)^(|m|+1) and are odd in y, and both as
      !! (-1)^(l-|m|) when z flips.
      integer, intent(in) :: l, m, mask
      integer :: sg

      sg = 1
      if (btest(mask, 0) .and. mod(abs(m) + merge(0, 1, m >= 0), 2) == 1) sg = -sg
      if (btest(mask, 1) .and. m < 0) sg = -sg
      if (btest(mask, 2) .and. mod(l - abs(m), 2) == 1) sg = -sg
   end function harmonic_sign

   subroutine test_spherical_signs(error)
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      integer :: s(9), expected(9), l, mask, k
      ! libcint keeps the p shell as x, y, z, which is m = 1, -1, 0
      integer, parameter :: P_ORDER(3) = [1, -1, 0]

      do l = 0, 4
         do mask = 0, 7
            call sym_ao_component_signs(.false., l, mask, s, err)
            call check(error,.not. err%has_error(), "no error: "//err%get_message())
            if (allocated(error)) return
            do k = 1, 2*l + 1
               if (l == 1) then
                  expected(k) = harmonic_sign(l, P_ORDER(k), mask)
               else
                  expected(k) = harmonic_sign(l, k - l - 1, mask)
               end if
            end do
            call check(error, all(s(1:2*l + 1) == expected(1:2*l + 1)), "signs of a spherical shell")
            if (allocated(error)) return
         end do
      end do
   end subroutine test_spherical_signs

   subroutine test_lmax_refused(error)
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      integer :: s(13)

      call sym_ao_component_signs(.false., 6, 3, s, err)
      call check(error, err%has_error(), "l = 6 spherical is refused")
   end subroutine test_lmax_refused

   subroutine test_minimal_water(error)
      type(error_type), allocatable, intent(out) :: error
      type(sym_shells_t) :: shells
      type(sym_group_t) :: group
      type(sym_ao_t) :: ao
      type(error_t) :: err
      integer, allocatable :: perm(:, :)
      integer :: a, k

      call minimal_water(shells, group, perm)
      call sym_ao_build(shells, group, perm, ao, err)
      call check(error,.not. err%has_error(), "no error: "//err%get_message())
      if (allocated(error)) return

      ! AOs: 1, 2 the O s; 3, 4, 5 the O px, py, pz; 6, 7 the H s
      call check(error, all(ao%ao_map(:, 1) == [1, 2, 3, 4, 5, 6, 7]), "E is the identity map")
      if (allocated(error)) return
      call check(error, all(ao%ao_map(:, 2) == [1, 2, 3, 4, 5, 7, 6]), "C2z swaps the hydrogens")
      if (allocated(error)) return
      call check(error, all(ao%ao_sign(:, 2) == [1, 1, -1, -1, 1, 1, 1]), "C2z flips px and py")
      if (allocated(error)) return
      call check(error, all(ao%ao_map(:, 3) == [1, 2, 3, 4, 5, 6, 7]), "sx fixes every atom")
      if (allocated(error)) return
      call check(error, all(ao%ao_sign(:, 3) == [1, 1, -1, 1, 1, 1, 1]), "sx flips px")
      if (allocated(error)) return
      call check(error, all(ao%ao_sign(:, 4) == [1, 1, 1, -1, 1, 1, 1]), "sy flips py")
      if (allocated(error)) return

      ! every operation is its own inverse
      do k = 1, ao%nop
         do a = 1, ao%nao
            call check(error, ao%ao_map(ao%ao_map(a, k), k) == a .and. &
                       ao%ao_sign(a, k)*ao%ao_sign(ao%ao_map(a, k), k) == 1, "an operation squares to the identity")
            if (allocated(error)) return
         end do
      end do

      ! A1: both O s, pz, H+H.  A2: nothing.  B1: px.  B2: py, H-H.
      call check(error, all(ao%irrep_dim == [4, 0, 1, 2]), "SO counts per irrep")
      if (allocated(error)) return
      call check(error, all(ao%irrep_off == [0, 4, 4, 5]), "irrep offsets")
      if (allocated(error)) return
      ! the last B2 column is the antisymmetric pair of hydrogen s functions
      call check(error, abs(ao%u(6, 7) - sqrt(0.5_dp)) < 1.0e-14_dp .and. &
                 abs(ao%u(7, 7) + sqrt(0.5_dp)) < 1.0e-14_dp, "H - H is the B2 combination")
   end subroutine test_minimal_water

   subroutine test_so_basis(error)
      type(error_type), allocatable, intent(out) :: error
      type(sym_shells_t) :: shells
      type(sym_group_t) :: group
      type(sym_ao_t) :: ao
      type(error_t) :: err
      integer, allocatable :: perm(:, :)
      real(dp) :: m(7, 7)
      integer :: i

      call minimal_water(shells, group, perm)
      call sym_ao_build(shells, group, perm, ao, err)
      call check(error, sum(ao%irrep_dim) == ao%nao, "the SOs are as many as the AOs")
      if (allocated(error)) return
      m = matmul(transpose(ao%u), ao%u)
      do i = 1, 7
         m(i, i) = m(i, i) - 1.0_dp
      end do
      call check(error, maxval(abs(m)) < 1.0e-14_dp, "U^T U = 1")
   end subroutine test_so_basis

   subroutine test_general_contraction(error)
      !! One atom, one p shell of two contractions, in Cs (the mirror flips z):
      !! the contraction index is outermost, so AOs 3 and 6 are the two pz.
      type(error_type), allocatable, intent(out) :: error
      type(sym_shells_t) :: shells
      type(sym_group_t) :: group
      type(sym_ao_t) :: ao
      type(error_t) :: err

      shells%cartesian = .false.
      shells%nao = 6
      shells%atom = [1]
      shells%l = [1]
      shells%nctr = [2]
      shells%first = [1]
      shells%radial = [1]
      group = sym_group_from_name("Cs", err)
      call sym_ao_build(shells, group, reshape([1, 1], [1, 2]), ao, err)
      call check(error,.not. err%has_error(), "no error: "//err%get_message())
      if (allocated(error)) return
      call check(error, all(ao%ao_sign(:, 2) == [1, 1, -1, 1, 1, -1]), "both pz are odd")
      if (allocated(error)) return
      call check(error, all(ao%irrep_dim == [4, 2]), "four A', two A''")
   end subroutine test_general_contraction

   function off_block(ao, a) result(worst)
      !! Largest element of U^T a U between SOs of different irreps
      type(sym_ao_t), intent(in) :: ao
      real(dp), intent(in) :: a(:, :)
      real(dp) :: worst
      real(dp), allocatable :: m(:, :)
      integer, allocatable :: col_irrep(:)
      integer :: i, j, ir

      allocate (col_irrep(ao%nao))
      do ir = 1, ao%nop
         col_irrep(ao%irrep_off(ir) + 1:ao%irrep_off(ir) + ao%irrep_dim(ir)) = ir
      end do
      m = matmul(transpose(ao%u), matmul(a, ao%u))
      worst = 0.0_dp
      do j = 1, ao%nao
         do i = 1, ao%nao
            if (col_irrep(i) /= col_irrep(j)) worst = max(worst, abs(m(i, j)))
         end do
      end do
   end function off_block

   subroutine test_symmetrize(error)
      !! An arbitrary symmetric matrix is not block diagonal in the SO basis;
      !! its group average is, and averaging again changes nothing.
      type(error_type), allocatable, intent(out) :: error
      type(sym_shells_t) :: shells
      type(sym_group_t) :: group
      type(sym_ao_t) :: ao
      type(error_t) :: err
      integer, allocatable :: perm(:, :)
      real(dp) :: a(7, 7), once(7, 7)
      integer :: i, j

      call minimal_water(shells, group, perm)
      call sym_ao_build(shells, group, perm, ao, err)
      do j = 1, 7
         do i = 1, 7
            a(i, j) = sin(real(3*min(i, j) + 7*max(i, j), dp))
         end do
      end do
      call check(error, off_block(ao, a) > 1.0e-2_dp, "the test matrix has no symmetry to begin with")
      if (allocated(error)) return
      call sym_ao_symmetrize(ao, a)
      once = a
      call check(error, off_block(ao, a) < 1.0e-14_dp, "the average is block diagonal")
      if (allocated(error)) return
      call sym_ao_symmetrize(ao, a)
      call check(error, maxval(abs(a - once)) < 1.0e-14_dp, "averaging twice is averaging once")
   end subroutine test_symmetrize

   subroutine test_unequal_refused(error)
      type(error_type), allocatable, intent(out) :: error
      type(sym_shells_t) :: shells
      type(sym_group_t) :: group
      type(sym_ao_t) :: ao
      type(error_t) :: err
      integer, allocatable :: perm(:, :)

      call minimal_water(shells, group, perm)
      shells%radial(5) = 5   ! the second hydrogen now carries a different s shell
      call sym_ao_build(shells, group, perm, ao, err)
      call check(error, err%has_error(), "different exponents on equivalent atoms")
      if (allocated(error)) return

      call minimal_water(shells, group, perm)
      shells%atom = [1, 1, 1, 2, 2]   ! both s shells on one hydrogen
      call err%clear()
      call sym_ao_build(shells, group, perm, ao, err)
      call check(error, err%has_error(), "different shell counts on equivalent atoms")
   end subroutine test_unequal_refused

   subroutine test_bad_perm(error)
      type(error_type), allocatable, intent(out) :: error
      type(sym_shells_t) :: shells
      type(sym_group_t) :: group
      type(sym_ao_t) :: ao
      type(error_t) :: err
      integer, allocatable :: perm(:, :)

      call minimal_water(shells, group, perm)
      call sym_ao_build(shells, group, perm(:, 1:2), ao, err)
      call check(error, err%has_error(), "two columns for a group of four operations")
   end subroutine test_bad_perm

   subroutine overlap_case(error, z, symbols, r, cartesian, group_name, dims)
      !! Detect the group, build the molecule on the standard frame, and test
      !! the overlap matrix against the maps and the SO basis.
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: z(:), dims(:)
      character(len=*), intent(in) :: symbols(:), group_name
      real(dp), intent(in) :: r(:, :)
      logical, intent(in) :: cartesian
      type(sym_geom_t) :: geom
      type(czt_molecule_t) :: mol
      type(sym_ao_t) :: ao
      type(error_t) :: err
      real(dp), allocatable :: s(:, :), s0(:, :)

      geom = sym_geom_detect(r, z, err)
      call check(error,.not. err%has_error(), "detection: "//err%get_message())
      if (allocated(error)) return
      call check(error, geom%group%name, group_name, "detected group")
      if (allocated(error)) return
      call build_czt_molecule(z, symbols, geom%r_std, "cc-pvdz", mol, err, force_cartesian=cartesian)
      call check(error,.not. err%has_error(), "molecule: "//err%get_message())
      if (allocated(error)) return
      call sym_ao_from_molecule(mol, geom, ao, err)
      call check(error,.not. err%has_error(), "AO maps: "//err%get_message())
      if (allocated(error)) return

      call check(error, all(ao%irrep_dim == dims), "SO counts per irrep are pyscf's")
      if (allocated(error)) return
      call mol%overlap(s)
      s0 = s
      call sym_ao_symmetrize(ao, s)
      call check(error, maxval(abs(s - s0)) < 1.0e-12_dp, "the overlap is invariant under the group")
      if (allocated(error)) return
      call check(error, off_block(ao, s0) < 1.0e-12_dp, "U^T S U is block diagonal")
   end subroutine overlap_case

   subroutine test_water_overlap(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: r(3, 3)

      r = ANGSTROM_TO_BOHR*reshape([0.0_dp, 0.0_dp, 0.1173_dp, &
                                    0.0_dp, 0.7572_dp, -0.4692_dp, &
                                    0.0_dp, -0.7572_dp, -0.4692_dp], [3, 3])
      call overlap_case(error, [8, 1, 1], ["O ", "H ", "H "], r, .false., "C2v", [11, 2, 4, 7])
      if (allocated(error)) return
      call overlap_case(error, [8, 1, 1], ["O ", "H ", "H "], r, .true., "C2v", [12, 2, 4, 7])
   end subroutine test_water_overlap

   subroutine ethylene(r)
      !! Planar D2h ethylene turned by an arbitrary rotation, Bohr, so that the
      !! standard frame is not the input frame.
      real(dp), intent(out) :: r(3, 6)

      r = ANGSTROM_TO_BOHR*reshape([ &
                                   0.526520450515_dp, 0.324448380767_dp, 0.256397569036_dp, &
                                   -0.526520450515_dp, -0.324448380767_dp, -0.256397569036_dp, &
                                   0.451912789164_dp, 1.363287665810_dp, 0.564038003178_dp, &
                                   1.485992847902_dp, -0.169126365123_dp, 0.379656194986_dp, &
                                   -1.485992847902_dp, 0.169126365123_dp, -0.379656194986_dp, &
                                   -0.451912789164_dp, -1.363287665810_dp, -0.564038003178_dp], [3, 6])
   end subroutine ethylene

   subroutine test_ethylene_overlap(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: r(3, 6)

      call ethylene(r)
      call overlap_case(error, [6, 6, 1, 1, 1, 1], ["C ", "C ", "H ", "H ", "H ", "H "], r, .false., "D2h", &
                        [11, 2, 4, 7, 2, 11, 7, 4])
      if (allocated(error)) return
      call overlap_case(error, [6, 6, 1, 1, 1, 1], ["C ", "C ", "H ", "H ", "H ", "H "], r, .true., "D2h", &
                        [12, 2, 4, 7, 2, 12, 7, 4])
   end subroutine test_ethylene_overlap

   subroutine test_frame_refused(error)
      !! The same ethylene built on its input coordinates: the sign operations
      !! do not map its centres onto each other there.
      type(error_type), allocatable, intent(out) :: error
      type(sym_geom_t) :: geom
      type(czt_molecule_t) :: mol
      type(sym_ao_t) :: ao
      type(error_t) :: err
      real(dp) :: r(3, 6)

      call ethylene(r)
      geom = sym_geom_detect(r, [6, 6, 1, 1, 1, 1], err)
      call build_czt_molecule([6, 6, 1, 1, 1, 1], ["C ", "C ", "H ", "H ", "H ", "H "], r, "cc-pvdz", mol, err)
      call check(error,.not. err%has_error(), "molecule: "//err%get_message())
      if (allocated(error)) return
      call sym_ao_from_molecule(mol, geom, ao, err)
      call check(error, err%has_error(), "a molecule on the input frame is refused")
   end subroutine test_frame_refused

end module test_mqc_czt_sym_ao

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_czt_sym_ao, only: collect_mqc_czt_sym_ao_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0

   testsuites = [ &
                new_testsuite("mqc_czt_sym_ao", collect_mqc_czt_sym_ao_tests) &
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
