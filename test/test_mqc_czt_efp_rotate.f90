!! Placing a fragment in an arbitrary orientation
module test_mqc_czt_efp_rotate
   !! The rotation machinery, checked on its own rather than only through an energy.
   !!
   !! `test_mqc_czt_efp_energy` asserts that the whole interaction is invariant under a
   !! rigid rotation, which is the statement that matters -- but it is one number at
   !! the end of a long chain, so when it breaks it does not say where. These are the
   !! pieces, each against a property that pins it without a reference value:
   !!
   !!   * `superpose` must recover a transform that was applied deliberately.
   !!   * `cartesian_rotation` must be a representation: `D(R1) D(R2) = D(R1 R2)`,
   !!     `D(I) = I`, and for `l = 1` it must *be* the rotation, since `p` functions
   !!     transform as vectors.
   !!   * `rotate_fragment` must preserve every rotational invariant the fragment
   !!     carries, and must leave the orbitals orthonormal in the rotated basis.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use mqc_czt_efp_potential, only: efp_potential_t, make_efp_potential, &
                                    write_efp_potential, from_gamess_ao_order
   use mqc_czt_efp_read, only: efp_fragment_t, read_efp_potential
   use mqc_czt_efp_rotate, only: superpose, rotate_fragment, cartesian_rotation, &
                                 turned_coefficients
   use mqc_czt_efp_pair, only: fragment_molecule
   use mqc_czt_integrals, only: czt_molecule_t, build_czt_molecule
   use libcint_fortran, only: LIBCINT_NCTR_OF
   use pic_blas_interfaces, only: pic_gemm
   use mqc_error, only: error_t
   implicit none
   private

   public :: collect_mqc_czt_efp_rotate_tests

   real(dp), parameter :: ANG = 1.0_dp/0.52917724924_dp

   !! Built once by `water_fragment` and copied thereafter: it is an SCF plus
   !! the response solves behind the polarizabilities, identical every time,
   !! and every test here wants one.
   type(efp_fragment_t), save :: cached_water
   logical, save :: cached_ready = .false.

   !! Functions in `one_atom`: two Cartesian shells each of p, d and f
   integer, parameter :: N_ONE_ATOM = 2*(3 + 6 + 10)

contains

   subroutine collect_mqc_czt_efp_rotate_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("rotate_superpose_recovers_transform", test_superpose), &
                  new_unittest("rotate_superpose_refuses_degenerate", test_degenerate), &
                  new_unittest("rotate_cartesian_is_a_representation", test_representation), &
                  new_unittest("rotate_cartesian_p_is_the_rotation", test_p_shell), &
                  new_unittest("rotate_turned_coefficients", test_turned), &
                  new_unittest("rotate_fragment_keeps_invariants", test_invariants), &
                  new_unittest("rotate_fragment_keeps_orbitals_orthonormal", test_orbitals), &
                  new_unittest("rotate_merged_shells_as_split_ones", test_merged_shells), &
                  new_unittest("rotate_refuses_a_spherical_basis", test_spherical) &
                  ]
   end subroutine collect_mqc_czt_efp_rotate_tests

   pure function sample_rotation(a, b, c) result(rot)
      !! Three successive axis rotations, so nothing is aligned with a coordinate axis
      real(dp), intent(in) :: a, b, c
      real(dp) :: rot(3, 3)

      real(dp) :: rx(3, 3), ry(3, 3), rz(3, 3)

      rx = reshape([1.0_dp, 0.0_dp, 0.0_dp, &
                    0.0_dp, cos(a), sin(a), &
                    0.0_dp, -sin(a), cos(a)], [3, 3])
      ry = reshape([cos(b), 0.0_dp, -sin(b), &
                    0.0_dp, 1.0_dp, 0.0_dp, &
                    sin(b), 0.0_dp, cos(b)], [3, 3])
      rz = reshape([cos(c), sin(c), 0.0_dp, &
                    -sin(c), cos(c), 0.0_dp, &
                    0.0_dp, 0.0_dp, 1.0_dp], [3, 3])
      rot = matmul(rz, matmul(ry, rx))
   end function sample_rotation

   subroutine test_turned(error)
      !! `turned_coefficients` against differences of `cartesian_rotation`, p to g
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: H = 1.0e-3_dp
      type(czt_molecule_t) :: shell
      type(error_t) :: err
      real(dp), allocatable :: unit(:, :), turned(:, :, :), slope(:, :), d(:, :)
      real(dp), parameter :: WEIGHT(-2:2) = [1.0_dp, -8.0_dp, 0.0_dp, 8.0_dp, -1.0_dp]/12.0_dp
      integer :: l, dim, k, axis, p
      real(dp) :: angle(3)

      do l = 1, 4
         dim = (l + 1)*(l + 2)/2
         ! Only the shell list is read, so one bare shell is a molecule enough.
         shell%nbas = 1
         shell%cartesian = .true.
         if (allocated(shell%bas)) deallocate (shell%bas, shell%shell_offset)
         allocate (shell%bas(8, 1), shell%shell_offset(2))
         shell%bas = 0
         shell%bas(2, 1) = l
         shell%bas(4, 1) = 1
         shell%shell_offset = [0, dim]
         if (allocated(unit)) deallocate (unit)
         allocate (unit(dim, dim))
         unit = 0.0_dp
         do k = 1, dim
            unit(k, k) = 1.0_dp
         end do
         call turned_coefficients(shell, unit, turned, err)
         call check(error,.not. err%has_error(), "turning a shell failed: "//err%get_full_trace())
         if (allocated(error)) return
         do axis = 1, 3
            slope = 0.0_dp*unit
            do p = -2, 2
               if (p == 0) cycle
               angle = 0.0_dp
               angle(axis) = p*H
               call cartesian_rotation(l, sample_rotation(angle(1), angle(2), angle(3)), d)
               slope = slope + WEIGHT(p)/H*d
            end do
            call check(error, maxval(abs(slope - turned(:, :, axis))), 0.0_dp, thr=1.0e-9_dp, &
                       message="the turn of a shell is not the derivative of its rotation")
            if (allocated(error)) return
         end do
      end do
   end subroutine test_turned

   subroutine water_fragment(frag, err)
      type(efp_fragment_t), intent(out) :: frag
      type(error_t), intent(inout) :: err

      type(efp_potential_t) :: pot
      real(dp) :: c(3, 3)
      integer :: z(3)
      character(len=2) :: symbols(3)
      character(len=*), parameter :: path = "test_efp_rotate.efp"
      integer :: unit, stat

      if (cached_ready) then
         frag = cached_water
         return
      end if
      z = [8, 1, 1]
      symbols = ["O ", "H ", "H "]
      c = reshape([0.00000000000000_dp, 0.00000000009155_dp, 0.10077199490609_dp, &
                   0.00000000000000_dp, 0.77250895271063_dp, -0.46780199741728_dp, &
                   0.00000000000000_dp, -0.77250895280218_dp, -0.46780199748881_dp], &
                  [3, 3])*ANG
      call make_efp_potential(z, symbols, c, "6-31g*", "WATER", pot, err)
      if (err%has_error()) return
      call write_efp_potential(pot, path, err)
      if (err%has_error()) return
      call read_efp_potential(path, frag, err)
      call pot%destroy()
      open (newunit=unit, file=path, status="old", iostat=stat)
      if (stat == 0) close (unit, status="delete")
      if (.not. err%has_error()) then
         cached_water = frag
         cached_ready = .true.
      end if
   end subroutine water_fragment

   subroutine test_superpose(error)
      !! A transform applied on purpose comes back out
      type(error_type), allocatable, intent(out) :: error

      type(error_t) :: err
      real(dp) :: own(3, 4), deck(3, 4), rot(3, 3), got(3, 3)
      real(dp) :: shift(3), translation(3), rmsd
      integer :: k

      ! Four points in general position -- not planar, so nothing is accidentally
      ! invariant under a reflection the frame construction should have excluded.
      own = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                     1.3_dp, 0.0_dp, 0.0_dp, &
                     0.2_dp, 1.1_dp, 0.0_dp, &
                     0.4_dp, 0.3_dp, 0.9_dp], [3, 4])
      rot = sample_rotation(0.41_dp, -0.87_dp, 1.27_dp)
      shift = [2.5_dp, -1.25_dp, 0.75_dp]
      do k = 1, 4
         deck(:, k) = matmul(rot, own(:, k)) + shift
      end do

      call superpose(own, deck, got, translation, rmsd, err)
      call check(error,.not. err%has_error(), "superpose failed: "//err%get_full_trace())
      if (allocated(error)) return
      call check(error, maxval(abs(got - rot)) < 1.0e-13_dp, &
                 "superpose did not recover the rotation")
      if (allocated(error)) return
      call check(error, maxval(abs(translation - shift)) < 1.0e-13_dp, &
                 "superpose did not recover the translation")
      if (allocated(error)) return
      ! Exact, because the placement is rigid by construction rather than fitted.
      call check(error, rmsd < 1.0e-13_dp, "a rigid placement should leave no residual")
      if (allocated(error)) return

      ! And the fourth atom, which took no part in building the frame, must land where
      ! the transform says -- that is what makes the rmsd a real check on the rest.
      call check(error, maxval(abs(matmul(got, own(:, 4)) + translation - deck(:, 4))) &
                 < 1.0e-13_dp, "an atom outside the frame triple was not placed")
   end subroutine test_superpose

   subroutine test_degenerate(error)
      !! Placements that fix no orientation are refused rather than guessed
      type(error_type), allocatable, intent(out) :: error

      type(error_t) :: err
      real(dp) :: own(3, 3), deck(3, 3), rot(3, 3), translation(3), rmsd
      real(dp) :: two_own(3, 2), two_deck(3, 2)

      ! Two atoms leave a free rotation about their axis, and a fragment's tensors are
      ! not invariant under it, so there is nothing to choose.
      two_own = reshape([0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp], [3, 2])
      two_deck = two_own
      call superpose(two_own, two_deck, rot, translation, rmsd, err)
      call check(error, err%has_error(), "a two-atom fragment should be refused")
      if (allocated(error)) return
      call err%clear()

      ! Three collinear atoms fix an axis but not a rotation about it.
      own = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                     1.0_dp, 0.0_dp, 0.0_dp, &
                     2.0_dp, 0.0_dp, 0.0_dp], [3, 3])
      deck = own
      call superpose(own, deck, rot, translation, rmsd, err)
      call check(error, err%has_error(), "collinear atoms should be refused")
   end subroutine test_degenerate

   subroutine test_representation(error)
      !! `D` is a representation of the rotation group, for every shell it handles
      !!
      !! `D(R1) D(R2) = D(R1 R2)` is the property that fails if the monomial expansion
      !! has a transposed index or a missing multinomial factor, and it holds for no
      !! reason other than the transformation being right. Checked for `d` and `f` as
      !! well as `p`, since those are where the combinatorics actually does work.
      type(error_type), allocatable, intent(out) :: error

      real(dp) :: r1(3, 3), r2(3, 3), r12(3, 3), ident(3, 3)
      real(dp), allocatable :: d1(:, :), d2(:, :), d12(:, :), di(:, :)
      integer :: l, k

      r1 = sample_rotation(0.31_dp, 0.92_dp, -0.44_dp)
      r2 = sample_rotation(-1.05_dp, 0.23_dp, 0.68_dp)
      r12 = matmul(r1, r2)
      ident = 0.0_dp
      do k = 1, 3
         ident(k, k) = 1.0_dp
      end do

      do l = 1, 4
         call cartesian_rotation(l, r1, d1)
         call cartesian_rotation(l, r2, d2)
         call cartesian_rotation(l, r12, d12)
         call cartesian_rotation(l, ident, di)

         call check(error, maxval(abs(matmul(d1, d2) - d12)) < 1.0e-11_dp, &
                    "D(R1) D(R2) /= D(R1 R2)")
         if (allocated(error)) then
            deallocate (d1, d2, d12, di)
            return
         end if
         call check(error, maxval(abs(di - identity(size(di, 1)))) < 1.0e-13_dp, &
                    "D(identity) is not the identity")
         if (allocated(error)) then
            deallocate (d1, d2, d12, di)
            return
         end if
         deallocate (d1, d2, d12, di)
      end do
   end subroutine test_representation

   pure function identity(n) result(m)
      integer, intent(in) :: n
      real(dp) :: m(n, n)
      integer :: k

      m = 0.0_dp
      do k = 1, n
         m(k, k) = 1.0_dp
      end do
   end function identity

   subroutine test_p_shell(error)
      !! A `p` shell transforms as a vector, so its block must be the rotation itself
      !!
      !! This is the one case where the answer is known independently of the
      !! expansion, which makes it the anchor for the convention: it fixes whether the
      !! matrix acts as `R` or as its transpose, and everything above `l = 1` inherits
      !! that from the same code path.
      type(error_type), allocatable, intent(out) :: error

      real(dp) :: rot(3, 3)
      real(dp), allocatable :: d(:, :)

      rot = sample_rotation(0.77_dp, -0.35_dp, 1.4_dp)
      call cartesian_rotation(1, rot, d)
      call check(error, size(d, 1) == 3, "a p shell should have three components")
      if (allocated(error)) return
      call check(error, maxval(abs(d - rot)) < 1.0e-13_dp, &
                 "the p block is not the rotation itself")
      deallocate (d)
   end subroutine test_p_shell

   subroutine test_invariants(error)
      !! Rotating a fragment preserves every scalar built out of what it carries
      !!
      !! Traces and isotropic averages cannot change under a rotation, so they are
      !! free checks on the tensor ranks that no reference value is needed for -- and
      !! they are sensitive to exactly the mistakes that are easy to make, since a
      !! transposed or mis-packed tensor almost never preserves its own trace.
      type(error_type), allocatable, intent(out) :: error

      type(efp_fragment_t) :: plain, spun
      type(error_t) :: err
      real(dp) :: rot(3, 3), before, after, span_before, span_after
      integer :: k

      call water_fragment(plain, err)
      call water_fragment(spun, err)
      call check(error,.not. err%has_error(), "building the fragments failed: "//err%get_full_trace())
      if (allocated(error)) return

      rot = sample_rotation(0.53_dp, -1.17_dp, 0.61_dp)
      call rotate_fragment(spun, rot, err)
      call check(error,.not. err%has_error(), "rotating failed: "//err%get_full_trace())
      if (allocated(error)) return

      ! The quadrupole trace, summed over points: a rotational invariant of a rank-2
      ! tensor, and the thing a wrong packing destroys first.
      !
      ! `plain` and `spun` are two independent SCFs, so the invariant holds only to
      ! their agreement, not to machine precision. That is usually ~2e-15, but the
      ! threaded Fock build is not bit-reproducible and about one run in thirty
      ! lands ~1e-10 apart -- so the tolerance is 1e-8, well above that and far
      ! below the O(1) shift a genuinely wrong packing would make.
      before = sum(plain%quadrupole(1, :) + plain%quadrupole(2, :) + plain%quadrupole(3, :))
      after = sum(spun%quadrupole(1, :) + spun%quadrupole(2, :) + spun%quadrupole(3, :))
      call check(error, abs(after - before) < 1.0e-8_dp, &
                 "the quadrupole trace changed under rotation")
      if (allocated(error)) return

      ! The isotropic dynamic polarizability of every orbital at every frequency,
      ! which is what E6 and E8 consume.
      before = 0.0_dp
      after = 0.0_dp
      do k = 1, size(plain%dyn_pol, 3)
         before = before + sum([(plain%dyn_pol(1, 1, k, 1) + plain%dyn_pol(2, 2, k, 1) &
                                 + plain%dyn_pol(3, 3, k, 1))])
         after = after + sum([(spun%dyn_pol(1, 1, k, 1) + spun%dyn_pol(2, 2, k, 1) &
                               + spun%dyn_pol(3, 3, k, 1))])
      end do
      call check(error, abs(after - before) < 1.0e-12_dp, &
                 "the dynamic polarizability trace changed under rotation")
      if (allocated(error)) return

      ! Distances between expansion points: a rigid rotation moves none of them.
      span_before = 0.0_dp
      span_after = 0.0_dp
      do k = 1, plain%n_points
         span_before = span_before + sqrt(sum(plain%points(:, k)**2))
         span_after = span_after + sqrt(sum(spun%points(:, k)**2))
      end do
      call check(error, abs(span_after - span_before) < 1.0e-12_dp, &
                 "the fragment's own geometry was distorted")
      if (allocated(error)) return

      ! The dipole's magnitude, which pins that it rotated as a vector rather than
      ! being left alone -- and it must actually have moved, or this proves nothing.
      before = sqrt(sum(plain%dipole(:, 1)**2))
      after = sqrt(sum(spun%dipole(:, 1)**2))
      call check(error, abs(after - before) < 1.0e-12_dp, &
                 "the dipole magnitude changed under rotation")
      if (allocated(error)) return
      call check(error, maxval(abs(spun%dipole - plain%dipole)) > 1.0e-6_dp, &
                 "the dipole did not move at all, so nothing was tested")

      call plain%destroy()
      call spun%destroy()
   end subroutine test_invariants

   subroutine test_orbitals(error)
      !! The rotated orbitals are still orthonormal, in the rotated basis
      !!
      !! `C^T S C = I` is the property that catches a wrong Cartesian `d` block, and it
      !! catches it *specifically*: the multipole ranks can all be right while the
      !! orbitals are wrong, and then exchange repulsion, charge transfer and every
      !! damped dispersion term are wrong with nothing to object. Here the overlap is
      !! built from the fragment's own rotated geometry, so this asks whether the
      !! coefficients were transformed consistently with the basis moving.
      type(error_type), allocatable, intent(out) :: error

      type(efp_fragment_t) :: spun
      type(czt_molecule_t) :: mol
      type(error_t) :: err
      real(dp), allocatable :: s(:, :), c(:, :), sc(:, :), gram(:, :)
      real(dp) :: rot(3, 3), worst
      integer :: i, j

      call water_fragment(spun, err)
      call check(error,.not. err%has_error(), "building the fragment failed: "//err%get_full_trace())
      if (allocated(error)) return

      rot = sample_rotation(-0.64_dp, 1.02_dp, 0.29_dp)
      call rotate_fragment(spun, rot, err)
      call check(error,.not. err%has_error(), "rotating failed: "//err%get_full_trace())
      if (allocated(error)) return

      call fragment_molecule(spun, [0.0_dp, 0.0_dp, 0.0_dp], mol, err)
      call check(error,.not. err%has_error(), "building the molecule failed: "//err%get_full_trace())
      if (allocated(error)) return
      call mol%overlap(s)
      call from_gamess_ao_order(mol, spun%lmo_gamess, c, err)
      call check(error,.not. err%has_error(), "converting the orbitals failed: "//err%get_full_trace())
      if (allocated(error)) return

      allocate (sc(size(s, 1), size(c, 2)), gram(size(c, 2), size(c, 2)))
      call pic_gemm(s, c, sc)
      call pic_gemm(c, sc, gram, transa="T")

      worst = 0.0_dp
      do j = 1, size(gram, 2)
         do i = 1, size(gram, 1)
            if (i == j) then
               worst = max(worst, abs(gram(i, j) - 1.0_dp))
            else
               worst = max(worst, abs(gram(i, j)))
            end if
         end do
      end do
      ! The same 1e-6 the unrotated orbitals are held to: the tolerance is the
      ! potential's ten printed decimals, not the rotation.
      call check(error, worst < 1.0e-6_dp, &
                 "the rotated orbitals are not orthonormal in the rotated basis")

      call mol%destroy()
      call spun%destroy()
      deallocate (s, c, sc, gram)
   end subroutine test_orbitals

   subroutine one_atom(frag, merged)
      !! An oxygen with two p, two d and two f shells, and made-up orbitals
      !!
      !! In each pair the first shell contracts two primitives and the second is
      !! the outer one alone. `merged` keeps the inner primitive in the second
      !! with a zero coefficient, as a general contraction is written, so the
      !! molecule built from it holds one shell of two contractions. Without it
      !! the exponents differ and each shell stays its own. The functions are
      !! the same either way.
      type(efp_fragment_t), intent(out) :: frag
      logical, intent(in) :: merged

      real(dp), parameter :: INNER = 2.5_dp, OUTER = 0.7_dp
      integer :: l, sh, i, j

      frag%n_atoms = 1
      frag%n_points = 1
      frag%points = reshape([0.0_dp, 0.0_dp, 0.0_dp], [3, 1])
      frag%charge = [8.0_dp]
      frag%n_shells = 6
      allocate (frag%shell_atom(6), frag%shell_l(6), frag%shell_first(6), frag%shell_nprim(6))
      allocate (frag%prim_expo(12), frag%prim_coef(12))
      frag%shell_atom = 1
      frag%shell_nprim = 2
      do l = 1, 3
         sh = 2*l - 1
         frag%shell_l(sh:sh + 1) = l
         frag%shell_first(sh:sh + 1) = [4*l - 3, 4*l - 1]
         frag%prim_expo(4*l - 3:4*l) = [INNER, OUTER, INNER, OUTER]
         frag%prim_coef(4*l - 3:4*l) = [0.4_dp, 0.8_dp, 0.0_dp, 1.0_dp]
         if (.not. merged) then
            frag%shell_first(sh + 1) = 4*l
            frag%shell_nprim(sh + 1) = 1
         end if
      end do
      frag%has_basis = .true.

      frag%nao_proj = N_ONE_ATOM
      frag%n_lmo_proj = N_ONE_ATOM
      frag%lmo_gamess = reshape([((sin(real(7*i + 3*j*j, dp)), i=1, N_ONE_ATOM), &
                                  j=1, N_ONE_ATOM)], [N_ONE_ATOM, N_ONE_ATOM])
      frag%has_lmo = .true.
      frag%n_mo_ct = N_ONE_ATOM
      frag%ctvec_gamess = -frag%lmo_gamess
      frag%has_ctvec = .true.
   end subroutine one_atom

   subroutine test_merged_shells(error)
      !! A shell of two contractions rotates as the two shells it stands for
      !!
      !! p, d and f, since each takes its own branch through the ordering maps.
      !! The overlap between the orbitals has to survive as well: agreement
      !! between the two alone would pass if neither had turned.
      type(error_type), allocatable, intent(out) :: error

      type(efp_fragment_t) :: together, apart, before
      type(czt_molecule_t) :: mol
      type(error_t) :: err
      real(dp), allocatable :: s(:, :), c(:, :), gram(:, :), turned(:, :)
      real(dp) :: rot(3, 3)
      integer :: l
      ! Where the p, d and f functions start
      integer, parameter :: FIRST_OF(3) = [1, 7, 19]

      call one_atom(together, merged=.true.)
      call one_atom(apart, merged=.false.)
      before = together

      call fragment_molecule(apart, [0.0_dp, 0.0_dp, 0.0_dp], mol, err)
      call check(error, mol%nbas == 6, "the split basis was merged")
      if (allocated(error)) return
      call mol%destroy()
      call fragment_molecule(together, [0.0_dp, 0.0_dp, 0.0_dp], mol, err)
      call check(error, mol%nbas == 3 .and. all(mol%bas(LIBCINT_NCTR_OF, :) == 2), &
                 "the shells were not merged, so this tests nothing")
      if (allocated(error)) return

      rot = sample_rotation(0.51_dp, -0.83_dp, 1.27_dp)
      call rotate_fragment(together, rot, err)
      call check(error,.not. err%has_error(), "rotating merged shells failed: "//err%get_full_trace())
      if (allocated(error)) return
      call rotate_fragment(apart, rot, err)
      call check(error,.not. err%has_error(), "rotating split shells failed: "//err%get_full_trace())
      if (allocated(error)) return

      call check(error, maxval(abs(together%lmo_gamess - apart%lmo_gamess)) < 1.0e-13_dp, &
                 "merged shells rotated the localized orbitals differently")
      if (allocated(error)) return
      call check(error, maxval(abs(together%ctvec_gamess - apart%ctvec_gamess)) < 1.0e-13_dp, &
                 "merged shells rotated the charge-transfer orbitals differently")
      if (allocated(error)) return
      do l = 1, 3
         associate (first => FIRST_OF(l))
            call check(error, maxval(abs(together%lmo_gamess(first:first + 2, :) &
                                         - before%lmo_gamess(first:first + 2, :))) > 1.0e-2_dp, &
                       "a shell was left unrotated")
         end associate
         if (allocated(error)) return
      end do

      call mol%overlap(s)
      call from_gamess_ao_order(mol, before%lmo_gamess, c, err)
      gram = matmul(transpose(c), matmul(s, c))
      call from_gamess_ao_order(mol, together%lmo_gamess, c, err)
      call check(error,.not. err%has_error(), "converting the orbitals failed: "//err%get_full_trace())
      if (allocated(error)) return
      turned = matmul(transpose(c), matmul(s, c))
      call check(error, maxval(abs(turned - gram)) < 1.0e-11_dp*maxval(abs(gram)), &
                 "the rotation changed the overlap between the orbitals")

      call mol%destroy()
      call together%destroy()
      call apart%destroy()
      call before%destroy()
   end subroutine test_merged_shells

   subroutine test_spherical(error)
      !! A spherical basis is refused, and called spherical
      !!
      !! Both ways one can arrive: orbitals with too few coefficients for the
      !! Cartesian basis a potential is read into, and a molecule built spherical.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: N_SPHERICAL = 2*(3 + 5 + 7)
      type(efp_fragment_t) :: frag
      type(czt_molecule_t) :: mol
      type(error_t) :: err, map_err
      real(dp), allocatable :: ones(:, :), c(:, :)
      real(dp) :: rot(3, 3)
      character(len=2) :: symbols(1)

      call one_atom(frag, merged=.true.)
      frag%nao_proj = N_SPHERICAL
      frag%lmo_gamess = frag%lmo_gamess(1:N_SPHERICAL, :)
      frag%ctvec_gamess = frag%ctvec_gamess(1:N_SPHERICAL, :)
      rot = sample_rotation(0.51_dp, -0.83_dp, 1.27_dp)
      call rotate_fragment(frag, rot, err)
      call check(error, err%has_error(), "a potential with spherical orbitals was rotated")
      if (allocated(error)) return
      call check(error, index(err%get_message(), "spherical") > 0, &
                 "the refusal does not say spherical: "//err%get_message())
      if (allocated(error)) return

      symbols = ["O "]
      call build_czt_molecule([8], symbols, reshape([0.0_dp, 0.0_dp, 0.0_dp], [3, 1]), &
                              "cc-pvdz", mol, map_err)
      call check(error,.not. map_err%has_error() .and. .not. mol%cartesian, &
                 "the spherical molecule was not built")
      if (allocated(error)) return
      allocate (ones(mol%nao, 1))
      ones = 1.0_dp
      call from_gamess_ao_order(mol, ones, c, map_err)
      call check(error, map_err%has_error(), "a spherical molecule was mapped")
      if (allocated(error)) return
      call check(error, index(map_err%get_message(), "spherical") > 0, &
                 "the refusal does not say spherical: "//map_err%get_message())
      call mol%destroy()
      call frag%destroy()
   end subroutine test_spherical

end module test_mqc_czt_efp_rotate

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_czt_efp_rotate, only: collect_mqc_czt_efp_rotate_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_czt_efp_rotate", collect_mqc_czt_efp_rotate_tests)]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if
end program tester
