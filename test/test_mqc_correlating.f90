!! Quasi-atomic correlating orbitals: what is outside the minimal-basis span
module test_mqc_correlating
   !! `quasi_atomic_correlating_orbitals` takes the part of a correlated
   !! density that the quasi-atomic orbitals do not span and assigns it to
   !! atoms, by projecting the external orbital space on each atom's
   !! correlating shells. These tests hold it to what must be true whatever
   !! those shells are, so they do not wait on a correlated basis set existing:
   !! water in cc-pVDZ, the five occupied and two lowest virtual orbitals
   !! standing in for the core and valence-internal space, and the seven
   !! functions of STO-3G standing in for correlating shells.
   !!
   !! That stand-in is deliberately a poor one. STO-3G lies almost entirely
   !! inside the internal space, so what is left of it outside is small and
   !! oddly shaped -- and the construction has to return orthonormal orbitals
   !! on the right atoms, and an electron count that adds up, regardless.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use pic_lapack_interfaces, only: pic_syev
   use mqc_error, only: error_t
   use mqc_czt_integrals, only: czt_molecule_t, build_czt_molecule
   use mqc_czt_rhf, only: rhf_result_t, run_czt_rhf
   use mqc_czt_correlating, only: correlating_result_t, &
                                  quasi_atomic_correlating_orbitals
   use mqc_czt_quao, only: build_correlating_molecule
   use mqc_czt_bonding, only: run_quao_analysis
   use mqc_quao_correlating_types, only: quao_correlating_t
   implicit none
   private

   public :: collect_mqc_correlating_tests

   integer, parameter :: N_DIM = 3
   real(dp), parameter :: WATER(N_DIM, 3) = reshape( &
                          [0.0_dp, 0.0_dp, 0.0_dp, &
                           0.0_dp, -1.4308_dp, 1.1078_dp, &
                           0.0_dp, 1.4308_dp, 1.1078_dp], [N_DIM, 3])
   integer, parameter :: WATER_Z(3) = [8, 1, 1]
   character(len=2), parameter :: WATER_SYM(3) = ["O ", "H ", "H "]
   integer, parameter :: N_OCCUPIED = 5
   integer, parameter :: N_INTERNAL = 7
      !! The size of water's minimal basis: five occupied orbitals and two more
   real(dp), parameter :: TIGHT = 1.0e-10_dp

contains

   subroutine collect_mqc_correlating_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("orbitals_are_orthonormal_and_external", &
                               test_orthonormal), &
                  new_unittest("every_atom_gets_its_own_count", test_atoms), &
                  new_unittest("the_electrons_add_up", test_sum_rule), &
                  new_unittest("a_density_inside_the_span_leaves_no_remainder", &
                               test_exact_capture), &
                  new_unittest("too_few_external_orbitals_is_refused", test_refusal), &
                  new_unittest("the_core_holds_what_the_density_puts_there", &
                               test_core_occupations), &
                  new_unittest("an_atom_without_shells_claims_nothing", &
                               test_shipped_shells) &
                  ]
   end subroutine collect_mqc_correlating_tests

   subroutine water_case(mol, shells, overlap, orbitals, err, shells_basis)
      !! Water's converged orbitals, and a second basis to stand for shells
      type(czt_molecule_t), intent(out) :: mol, shells
      real(dp), allocatable, intent(out) :: overlap(:, :), orbitals(:, :)
      type(error_t), intent(inout) :: err
      character(len=*), intent(in), optional :: shells_basis

      type(rhf_result_t) :: scf

      call build_czt_molecule(WATER_Z, WATER_SYM, WATER, "cc-pvdz", mol, err)
      if (err%has_error()) return
      call run_czt_rhf(mol, 10, 200, 1.0e-12_dp, 1.0e-10_dp, .false., scf, err)
      if (err%has_error()) return
      if (present(shells_basis)) then
         call build_czt_molecule(WATER_Z, WATER_SYM, WATER, shells_basis, shells, err)
      else
         call build_czt_molecule(WATER_Z, WATER_SYM, WATER, "sto-3g", shells, err)
      end if
      if (err%has_error()) return
      call mol%overlap(overlap)
      orbitals = scf%orbitals
   end subroutine water_case

   pure function sample_occupations(n_mo) result(occupations)
      !! A density that is not a determinant: a little in every virtual
      integer, intent(in) :: n_mo
      real(dp) :: occupations(n_mo)

      integer :: i

      occupations = 0.0_dp
      occupations(1:N_OCCUPIED) = 1.98_dp
      do i = N_OCCUPIED + 1, n_mo
         occupations(i) = 0.1_dp/real(n_mo - N_OCCUPIED, dp) &
                          *(1.0_dp + 0.5_dp*real(mod(i, 3) - 1, dp))
      end do
   end function sample_occupations

   subroutine test_core_occupations(error)
      !! The atoms table counts the core's own occupation, not two per orbital
      !!
      !! A relaxed density's occupations are not bounded by two: sodium
      !! fluoride at RI-MP2/cc-pVTZ has one of 2.0565. The atoms table added
      !! two electrons for every core orbital whatever the density held in
      !! it, so its total was 19.8379 where the correlating table of the same
      !! run, counting the same orbitals from the density, had 19.8944.
      !!
      !! Water's Hartree-Fock orbitals with occupations of the same kind: the
      !! core orbital holds 2.04. The populations then sum to the electrons
      !! the correlating table finds in the quasi-atomic orbitals, and moving
      !! the core's excess to the valence moves no total.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol, shells
      type(quao_correlating_t) :: summary
      type(error_t) :: err
      real(dp), allocatable :: overlap(:, :), orbitals(:, :), occupations(:)
      real(dp), allocatable :: populations(:), closed_core(:)
      integer :: n_mo

      call water_case(mol, shells, overlap, orbitals, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      n_mo = size(orbitals, 2)
      allocate (occupations(n_mo))
      occupations = 0.08_dp/real(n_mo - N_OCCUPIED, dp)
      occupations(1) = 2.04_dp
      occupations(2:N_OCCUPIED) = 1.97_dp

      call run_quao_analysis(mol, WATER_Z, WATER_SYM, WATER, orbitals, 2*N_OCCUPIED, err, &
                             verbose=.false., occupations=occupations, &
                             minimal_basis="caambs", correlating_summary=summary, &
                             atom_populations=populations)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, summary%available, "the correlating orbitals were not built")
      if (allocated(error)) return
      call check(error, sum(populations), summary%quasi_atomic_electrons, &
                 thr=1.0e-10_dp, more="the atoms table and the correlating table "// &
                 "count different electrons in the same orbitals")
      if (allocated(error)) return

      ! The same density with the core closed at two: 0.04 electrons fewer on
      ! the oxygen, and nothing else moved.
      occupations(1) = 2.0_dp
      call run_quao_analysis(mol, WATER_Z, WATER_SYM, WATER, orbitals, 2*N_OCCUPIED, err, &
                             verbose=.false., occupations=occupations, &
                             minimal_basis="caambs", atom_populations=closed_core)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, populations(1) - closed_core(1), 0.04_dp, thr=1.0e-10_dp, &
                 more="the oxygen does not hold what the density puts in its core")
      if (allocated(error)) return
      call check(error, maxval(abs(populations(2:) - closed_core(2:))), 0.0_dp, &
                 thr=1.0e-10_dp, more="a hydrogen moved with the oxygen's core")
      call mol%destroy()
      call shells%destroy()
   end subroutine test_core_occupations

   subroutine test_orthonormal(error)
      !! Orthonormal among themselves, and orthogonal to the internal space
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol, shells
      type(correlating_result_t) :: found
      type(error_t) :: err
      real(dp), allocatable :: overlap(:, :), orbitals(:, :), gram(:, :), cross(:, :)
      integer :: i

      call water_case(mol, shells, overlap, orbitals, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call quasi_atomic_correlating_orbitals(mol, shells, overlap, orbitals, &
                                             sample_occupations(size(orbitals, 2)), &
                                             orbitals(:, 1:N_INTERNAL), found, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return

      call check(error, found%n_orbitals, shells%nao, &
                 "one correlating orbital per function of the shells")
      if (allocated(error)) return
      call check(error, found%n_external, size(orbitals, 2) - N_INTERNAL, &
                 "the external space is everything the internal orbitals leave")
      if (allocated(error)) return

      gram = matmul(transpose(found%orbitals), matmul(overlap, found%orbitals))
      do i = 1, found%n_orbitals
         gram(i, i) = gram(i, i) - 1.0_dp
      end do
      call check(error, maxval(abs(gram)) < TIGHT, &
                 "the correlating orbitals should be orthonormal")
      if (allocated(error)) return

      cross = matmul(transpose(orbitals(:, 1:N_INTERNAL)), &
                     matmul(overlap, found%orbitals))
      call check(error, maxval(abs(cross)) < TIGHT, &
                 "the correlating orbitals should have nothing of the internal "// &
                 "space in them")
   end subroutine test_orthonormal

   subroutine test_atoms(error)
      !! Each atom claims as many orbitals as it has correlating functions
      !!
      !! Five on oxygen and one on each hydrogen with the stand-in shells. The
      !! singular values the claims were made with are norms of projections,
      !! so none can exceed one.
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol, shells
      type(correlating_result_t) :: found
      type(error_t) :: err
      real(dp), allocatable :: overlap(:, :), orbitals(:, :)

      call water_case(mol, shells, overlap, orbitals, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call quasi_atomic_correlating_orbitals(mol, shells, overlap, orbitals, &
                                             sample_occupations(size(orbitals, 2)), &
                                             orbitals(:, 1:N_INTERNAL), found, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return

      call check(error, count(found%atom_of == 1), 5, "oxygen's share")
      if (allocated(error)) return
      call check(error, count(found%atom_of == 2), 1, "the first hydrogen's share")
      if (allocated(error)) return
      call check(error, count(found%atom_of == 3), 1, "the second hydrogen's share")
      if (allocated(error)) return
      call check(error, maxval(found%overlap) <= 1.0_dp + TIGHT .and. &
                 minval(found%overlap) >= 0.0_dp, &
                 "a singular value is the norm of a projection")
      if (allocated(error)) return
      ! The two hydrogens are equivalent, and so is what they hold.
      call check(error, found%atom_population(2), found%atom_population(3), &
                 thr=1.0e-8_dp, message="equivalent atoms should hold the same")
   end subroutine test_atoms

   subroutine test_sum_rule(error)
      !! Electrons inside, in the correlating orbitals and in neither sum to N
      !!
      !! And each of the three is what it says: the internal count is the
      !! occupation of the internal orbitals, here the first seven natural
      !! orbitals themselves; no orbital holds a negative number; and the
      !! correlating orbitals cannot hold more than the external space does.
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol, shells
      type(correlating_result_t) :: found
      type(error_t) :: err
      real(dp), allocatable :: overlap(:, :), orbitals(:, :), occupations(:)
      real(dp) :: external

      call water_case(mol, shells, overlap, orbitals, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      occupations = sample_occupations(size(orbitals, 2))
      call quasi_atomic_correlating_orbitals(mol, shells, overlap, orbitals, &
                                             occupations, orbitals(:, 1:N_INTERNAL), &
                                             found, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return

      call check(error, found%n_electrons, sum(occupations), thr=TIGHT, &
                 message="the density analysed holds the sum of its occupations")
      if (allocated(error)) return
      call check(error, found%internal_electrons, sum(occupations(1:N_INTERNAL)), &
                 thr=TIGHT, message="the internal orbitals are natural orbitals here, "// &
                 "so they hold exactly their occupations")
      if (allocated(error)) return
      call check(error, found%internal_electrons + found%correlating_electrons + &
                 found%remainder, found%n_electrons, thr=TIGHT, &
                 message="the three parts should add up to the electron count")
      if (allocated(error)) return
      call check(error, minval(found%population) >= 0.0_dp, &
                 "no orbital holds a negative number of these electrons")
      if (allocated(error)) return
      external = sum(occupations(N_INTERNAL + 1:))
      call check(error, found%correlating_electrons <= external + TIGHT .and. &
                 found%remainder >= -TIGHT, &
                 "the correlating orbitals are part of the external space and "// &
                 "cannot hold more than it does")
      if (allocated(error)) return
      call check(error, sum(found%atom_population), found%correlating_electrons, &
                 thr=TIGHT, message="the atoms' shares are the whole of it")
   end subroutine test_sum_rule

   subroutine test_exact_capture(error)
      !! A density that lives in the correlating orbitals is found there, all of it
      !!
      !! Build the correlating orbitals once, then make them natural orbitals:
      !! a density with 0.01 electrons in each and nothing in the rest of the
      !! external space. Analysing that density has to give the same space
      !! back, 0.01 electrons in every orbital, and no remainder. It is the one
      !! case where the answer is known without a reference calculation.
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol, shells
      type(correlating_result_t) :: first, second
      type(error_t) :: err
      real(dp), allocatable :: overlap(:, :), orbitals(:, :), natural(:, :)
      real(dp), allocatable :: occupations(:), in_mo(:, :), projector(:, :), values(:)
      real(dp), allocatable :: across(:, :)
      integer :: n_mo, n_corr, n_rest, i, info
      real(dp), parameter :: EACH = 0.01_dp

      call water_case(mol, shells, overlap, orbitals, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      n_mo = size(orbitals, 2)
      call quasi_atomic_correlating_orbitals(mol, shells, overlap, orbitals, &
                                             sample_occupations(n_mo), &
                                             orbitals(:, 1:N_INTERNAL), first, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      n_corr = first%n_orbitals
      n_rest = n_mo - N_INTERNAL - n_corr

      ! Natural orbitals: the internal ones, the correlating ones, and whatever
      ! completes the space -- the unit eigenvectors of the projector that
      ! removes the first two, in the basis of the molecular orbitals.
      allocate (in_mo(n_mo, N_INTERNAL + n_corr))
      in_mo(:, 1:N_INTERNAL) = 0.0_dp
      do i = 1, N_INTERNAL
         in_mo(i, i) = 1.0_dp
      end do
      in_mo(:, N_INTERNAL + 1:) = matmul(transpose(orbitals), &
                                         matmul(overlap, first%orbitals))
      projector = -matmul(in_mo, transpose(in_mo))
      do i = 1, n_mo
         projector(i, i) = projector(i, i) + 1.0_dp
      end do
      allocate (values(n_mo))
      call pic_syev(projector, values, jobz="V", uplo="U", info=info)
      call check(error, info, 0, "the completing projector should diagonalise")
      if (allocated(error)) return

      allocate (natural(size(orbitals, 1), n_mo), occupations(n_mo))
      natural(:, 1:N_INTERNAL) = orbitals(:, 1:N_INTERNAL)
      natural(:, N_INTERNAL + 1:N_INTERNAL + n_corr) = first%orbitals
      natural(:, N_INTERNAL + n_corr + 1:) = &
         matmul(orbitals, projector(:, n_mo - n_rest + 1:n_mo))
      occupations = 0.0_dp
      occupations(1:N_OCCUPIED) = 1.98_dp
      occupations(N_OCCUPIED + 1:N_INTERNAL) = 0.015_dp
      occupations(N_INTERNAL + 1:N_INTERNAL + n_corr) = EACH

      call quasi_atomic_correlating_orbitals(mol, shells, overlap, natural, &
                                             occupations, natural(:, 1:N_INTERNAL), &
                                             second, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return

      call check(error, abs(second%remainder) < TIGHT, &
                 "a density inside the correlating span should leave no remainder")
      if (allocated(error)) return
      call check(error, second%correlating_electrons, EACH*real(n_corr, dp), &
                 thr=TIGHT, message="all of the external electrons should be found")
      if (allocated(error)) return
      call check(error, maxval(abs(second%population - EACH)) < TIGHT, &
                 "every correlating orbital should hold what was put in the space")
      if (allocated(error)) return

      ! The same space: the second set has no component outside the first.
      across = matmul(transpose(first%orbitals), matmul(overlap, second%orbitals))
      across = matmul(transpose(across), across)
      do i = 1, n_corr
         across(i, i) = across(i, i) - 1.0_dp
      end do
      call check(error, maxval(abs(across)) < 1.0e-8_dp, &
                 "the construction should not depend on the natural orbitals it "// &
                 "is given the external space in")
   end subroutine test_exact_capture

   subroutine test_refusal(error)
      !! More correlating functions than the basis has room for outside
      !!
      !! Water in cc-pVDZ has seventeen orbitals outside the seven internal
      !! ones. Shells with twenty-four functions cannot each be given an
      !! orbital there, and the routine says so rather than returning fewer.
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol, shells
      type(correlating_result_t) :: found
      type(error_t) :: err
      real(dp), allocatable :: overlap(:, :), orbitals(:, :)

      call water_case(mol, shells, overlap, orbitals, err, shells_basis="cc-pvdz")
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call quasi_atomic_correlating_orbitals(mol, shells, overlap, orbitals, &
                                             sample_occupations(size(orbitals, 2)), &
                                             orbitals(:, 1:N_INTERNAL), found, err)
      call check(error, err%has_error(), &
                 "more correlating functions than external orbitals should be refused")
      if (allocated(error)) return
      call check(error, index(err%get_message(), "outside the minimal") > 0, &
                 "the refusal should say the basis is too small: "//err%get_message())
   end subroutine test_refusal

   subroutine test_shipped_shells(error)
      !! The shipped correlating basis on water: nine orbitals, all on oxygen
      !!
      !! `caambs-scf-correlating` holds a 3s, a 3p and a 3d shell for oxygen and
      !! nothing for hydrogen, whose free atom has no valence correlation. The
      !! hydrogens stay in the molecule as centres with no functions, so the
      !! atom numbering is the molecule's, and every correlating orbital
      !! belongs to oxygen. The basis is cc-pVTZ here, so that the external
      !! space has more than one d shell to find oxygen's 3d in.
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol, shells
      type(rhf_result_t) :: scf
      type(correlating_result_t) :: found
      type(error_t) :: err
      real(dp), allocatable :: overlap(:, :), gram(:, :)
      logical, allocatable :: has_shells(:)
      integer :: i

      call build_czt_molecule(WATER_Z, WATER_SYM, WATER, "cc-pvtz", mol, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call run_czt_rhf(mol, 10, 200, 1.0e-12_dp, 1.0e-10_dp, .false., scf, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call build_correlating_molecule(WATER_Z, WATER_SYM, WATER, shells, has_shells, &
                                      err, "caambs-scf-correlating")
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, has_shells(1) .and. .not. has_shells(2) .and. .not. has_shells(3), &
                 "oxygen has correlating shells and the hydrogens do not")
      if (allocated(error)) return
      call check(error, shells%nao, 9, "3s, 3p and 3d on oxygen are nine functions")
      if (allocated(error)) return

      call mol%overlap(overlap)
      call quasi_atomic_correlating_orbitals(mol, shells, overlap, scf%orbitals, &
                                             sample_occupations(size(scf%orbitals, 2)), &
                                             scf%orbitals(:, 1:N_INTERNAL), found, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, found%n_orbitals, 9, "nine correlating orbitals")
      if (allocated(error)) return
      call check(error, all(found%atom_of == 1), "all of them on oxygen")
      if (allocated(error)) return
      call check(error, abs(found%atom_population(2)) < TIGHT .and. &
                 abs(found%atom_population(3)) < TIGHT, &
                 "an atom with no shells holds no correlating electrons")
      if (allocated(error)) return
      gram = matmul(transpose(found%orbitals), matmul(overlap, found%orbitals))
      do i = 1, found%n_orbitals
         gram(i, i) = gram(i, i) - 1.0_dp
      end do
      call check(error, maxval(abs(gram)) < TIGHT, &
                 "the correlating orbitals should be orthonormal")
   end subroutine test_shipped_shells

end module test_mqc_correlating

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_correlating, only: collect_mqc_correlating_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = "('#', *(1x, a))"

   stat = 0
   testsuites = [new_testsuite("mqc_correlating", collect_mqc_correlating_tests)]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if
end program tester
