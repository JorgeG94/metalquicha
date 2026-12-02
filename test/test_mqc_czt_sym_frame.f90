!! AO rotation between the standard frame of a point group and the input frame
module test_mqc_czt_sym_frame
   !! `mqc_czt_sym_frame`.
   !!
   !! The blocks are checked as what they are, a representation of the
   !! rotation: the identity gives the identity, the p block is the rotation
   !! itself, spherical blocks are orthogonal, and two rotations compose. One
   !! case then needs integrals, because only they can say that the blocks
   !! belong to *this* basis's component order and normalisation: the overlap
   !! of a molecule built on turned atoms is the turned overlap.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use mqc_error, only: error_t
   use mqc_physical_constants, only: ANGSTROM_TO_BOHR
   use mqc_sym_geom, only: sym_geom_t, sym_geom_detect
   use mqc_czt_integrals, only: czt_molecule_t, build_czt_molecule
   use mqc_czt_sym_ao, only: sym_shells_t, sym_ao_t, sym_shells_from_molecule
   use mqc_czt_sym_frame, only: sym_frame_blocks, sym_frame_rotate_rows, sym_ao_in_input_frame
   implicit none
   private
   public :: collect_mqc_czt_sym_frame_tests

contains

   subroutine collect_mqc_czt_sym_frame_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("identity_rotation_gives_identity_blocks", test_identity), &
                  new_unittest("p_block_is_the_rotation", test_p_block), &
                  new_unittest("spherical_blocks_are_orthogonal", test_orthogonal), &
                  new_unittest("blocks_compose", test_compose), &
                  new_unittest("overlap_of_turned_ethylene", test_overlap), &
                  new_unittest("so_basis_in_the_input_frame", test_input_frame), &
                  new_unittest("molecule_off_the_symmetrised_geometry_is_refused", test_refused) &
                  ]
   end subroutine collect_mqc_czt_sym_frame_tests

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

   pure function n_comp(cartesian, l) result(n)
      logical, intent(in) :: cartesian
      integer, intent(in) :: l
      integer :: n

      n = merge((l + 1)*(l + 2)/2, 2*l + 1, cartesian)
   end function n_comp

   subroutine test_identity(error)
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      real(dp), allocatable :: dl(:, :, :)
      real(dp) :: eye(3, 3)
      integer :: l, i, j, n, pass
      logical :: cartesian

      eye = reshape([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
      do pass = 1, 2
         cartesian = pass == 1
         call sym_frame_blocks(eye, cartesian, 4, dl, err)
         call check(error,.not. err%has_error(), "no error: "//err%get_message())
         if (allocated(error)) return
         do l = 0, 4
            n = n_comp(cartesian, l)
            do j = 1, n
               do i = 1, n
                  call check(error, abs(dl(i, j, l) - merge(1.0_dp, 0.0_dp, i == j)) < 1.0e-13_dp, "identity block")
                  if (allocated(error)) return
               end do
            end do
         end do
      end do
   end subroutine test_identity

   subroutine test_p_block(error)
      !! p_mu(rot y) = sum_nu rot(mu, nu) y_nu, so D(nu, mu) = rot(mu, nu);
      !! libcint keeps a spherical p shell as x, y, z, so both forms agree.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      real(dp), allocatable :: dl(:, :, :)
      real(dp) :: rot(3, 3)
      integer :: pass

      rot = turn([0.3_dp, -0.5_dp, 0.8_dp], 0.7_dp)
      do pass = 1, 2
         call sym_frame_blocks(rot, pass == 1, 1, dl, err)
         call check(error, maxval(abs(dl(1:3, 1:3, 1) - transpose(rot))) < 1.0e-13_dp, "p block")
         if (allocated(error)) return
      end do
   end subroutine test_p_block

   subroutine test_orthogonal(error)
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      real(dp), allocatable :: dl(:, :, :), m(:, :)
      integer :: l, i, n

      call sym_frame_blocks(turn([0.3_dp, -0.5_dp, 0.8_dp], 0.7_dp), .false., 4, dl, err)
      do l = 0, 4
         n = 2*l + 1
         m = matmul(transpose(dl(1:n, 1:n, l)), dl(1:n, 1:n, l))
         do i = 1, n
            m(i, i) = m(i, i) - 1.0_dp
         end do
         call check(error, maxval(abs(m)) < 1.0e-12_dp, "D^T D = 1 for a spherical shell")
         if (allocated(error)) return
      end do
   end subroutine test_orthogonal

   subroutine test_compose(error)
      !! p(R1 R2 y) expands first in the components at R2 y, then at y, so
      !! D(R1 R2) = D(R2) D(R1).
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      real(dp), allocatable :: d1(:, :, :), d2(:, :, :), d12(:, :, :)
      real(dp) :: r1(3, 3), r2(3, 3)
      integer :: l, n, pass
      logical :: cartesian

      r1 = turn([0.3_dp, -0.5_dp, 0.8_dp], 0.7_dp)
      r2 = turn([-0.6_dp, 0.1_dp, 0.4_dp], -1.9_dp)
      do pass = 1, 2
         cartesian = pass == 1
         call sym_frame_blocks(r1, cartesian, 4, d1, err)
         call sym_frame_blocks(r2, cartesian, 4, d2, err)
         call sym_frame_blocks(matmul(r1, r2), cartesian, 4, d12, err)
         do l = 0, 4
            n = n_comp(cartesian, l)
            call check(error, maxval(abs(d12(1:n, 1:n, l) - matmul(d2(1:n, 1:n, l), d1(1:n, 1:n, l)))) < 1.0e-12_dp, &
                       "D(R1 R2) = D(R2) D(R1)")
            if (allocated(error)) return
         end do
      end do
   end subroutine test_compose

   subroutine ethylene(r)
      !! Planar D2h ethylene turned by an arbitrary rotation, Bohr
      real(dp), intent(out) :: r(3, 6)

      r = ANGSTROM_TO_BOHR*reshape([ &
                                   0.526520450515_dp, 0.324448380767_dp, 0.256397569036_dp, &
                                   -0.526520450515_dp, -0.324448380767_dp, -0.256397569036_dp, &
                                   0.451912789164_dp, 1.363287665810_dp, 0.564038003178_dp, &
                                   1.485992847902_dp, -0.169126365123_dp, 0.379656194986_dp, &
                                   -1.485992847902_dp, 0.169126365123_dp, -0.379656194986_dp, &
                                   -0.451912789164_dp, -1.363287665810_dp, -0.564038003178_dp], [3, 6])
   end subroutine ethylene

   subroutine test_overlap(error)
      !! S_std = D^T S_in D, in cc-pVTZ so that the carbons carry f shells and
      !! the hydrogens d shells, spherical and Cartesian.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: Z(6) = [6, 6, 1, 1, 1, 1]
      character(len=2), parameter :: SYMBOLS(6) = ["C ", "C ", "H ", "H ", "H ", "H "]
      type(sym_geom_t) :: geom
      type(czt_molecule_t) :: mol_in, mol_std
      type(sym_shells_t) :: shells
      type(error_t) :: err
      real(dp), allocatable :: s_in(:, :), s_std(:, :), dl(:, :, :), d(:, :)
      real(dp) :: r(3, 6)
      integer :: pass, i

      call ethylene(r)
      geom = sym_geom_detect(r, Z, err)
      do pass = 1, 2
         call build_czt_molecule(Z, SYMBOLS, geom%r_sym, "cc-pvtz", mol_in, err, force_cartesian=pass == 1)
         call build_czt_molecule(Z, SYMBOLS, geom%r_std, "cc-pvtz", mol_std, err, force_cartesian=pass == 1)
         call check(error,.not. err%has_error(), "molecule: "//err%get_message())
         if (allocated(error)) return
         call mol_in%overlap(s_in)
         call mol_std%overlap(s_std)
         call check(error, maxval(abs(s_in - s_std)) > 1.0e-2_dp, "the two frames do differ")
         if (allocated(error)) return

         call sym_shells_from_molecule(mol_in, shells)
         call sym_frame_blocks(geom%rot, shells%cartesian, maxval(shells%l), dl, err)
         call check(error,.not. err%has_error(), "blocks: "//err%get_message())
         if (allocated(error)) return
         ! D as a full matrix: the blocks applied to the rows of the identity
         if (allocated(d)) deallocate (d)
         allocate (d(mol_in%nao, mol_in%nao))
         d = 0.0_dp
         do i = 1, mol_in%nao
            d(i, i) = 1.0_dp
         end do
         call sym_frame_rotate_rows(shells, dl, d)
         call check(error, maxval(abs(matmul(transpose(d), matmul(s_in, d)) - s_std)) < 1.0e-11_dp, &
                    "S_std = D^T S_in D")
         if (allocated(error)) return
         call mol_in%destroy()
         call mol_std%destroy()
      end do
   end subroutine test_overlap

   subroutine test_input_frame(error)
      !! The rotated SO basis block-diagonalises the overlap of the molecule
      !! as given, and still counts the SOs of each irrep as pyscf does.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: Z(6) = [6, 6, 1, 1, 1, 1]
      character(len=2), parameter :: SYMBOLS(6) = ["C ", "C ", "H ", "H ", "H ", "H "]
      type(sym_geom_t) :: geom
      type(czt_molecule_t) :: mol
      type(sym_ao_t) :: ao
      type(error_t) :: err
      real(dp), allocatable :: s(:, :), m(:, :)
      real(dp) :: r(3, 6), worst
      integer :: i, j, ir
      integer, allocatable :: col_irrep(:)

      call ethylene(r)
      geom = sym_geom_detect(r, Z, err)
      call build_czt_molecule(Z, SYMBOLS, geom%r_sym, "cc-pvdz", mol, err, force_cartesian=.true.)
      call sym_ao_in_input_frame(mol, geom, ao, err)
      call check(error,.not. err%has_error(), "SO basis: "//err%get_message())
      if (allocated(error)) return
      call check(error,.not. ao%standard_frame .and. .not. allocated(ao%ao_map), &
                 "the maps are released off the standard frame")
      if (allocated(error)) return
      call check(error, all(ao%irrep_dim == [12, 2, 4, 7, 2, 12, 7, 4]), "SO counts per irrep are pyscf's")
      if (allocated(error)) return

      call mol%overlap(s)
      m = matmul(transpose(ao%u), matmul(s, ao%u))
      allocate (col_irrep(ao%nao))
      do ir = 1, ao%nop
         col_irrep(ao%irrep_off(ir) + 1:ao%irrep_off(ir) + ao%irrep_dim(ir)) = ir
      end do
      worst = 0.0_dp
      do j = 1, ao%nao
         do i = 1, ao%nao
            if (col_irrep(i) /= col_irrep(j)) worst = max(worst, abs(m(i, j)))
         end do
      end do
      call check(error, worst < 1.0e-12_dp, "U^T S U is block diagonal in the input frame")
   end subroutine test_input_frame

   subroutine test_refused(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: Z(6) = [6, 6, 1, 1, 1, 1]
      character(len=2), parameter :: SYMBOLS(6) = ["C ", "C ", "H ", "H ", "H ", "H "]
      type(sym_geom_t) :: geom
      type(czt_molecule_t) :: mol
      type(sym_ao_t) :: ao
      type(error_t) :: err
      real(dp) :: r(3, 6)

      call ethylene(r)
      geom = sym_geom_detect(r, Z, err)
      ! on the standard frame, which is not where `sym_ao_in_input_frame` wants it
      call build_czt_molecule(Z, SYMBOLS, geom%r_std, "cc-pvdz", mol, err)
      call sym_ao_in_input_frame(mol, geom, ao, err)
      call check(error, err%has_error(), "a molecule on other coordinates is refused")
   end subroutine test_refused

end module test_mqc_czt_sym_frame

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_czt_sym_frame, only: collect_mqc_czt_sym_frame_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0

   testsuites = [ &
                new_testsuite("mqc_czt_sym_frame", collect_mqc_czt_sym_frame_tests) &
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
