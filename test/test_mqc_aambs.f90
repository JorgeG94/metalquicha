!! The accurate atomic minimal basis and the dimensions it fixes
module test_mqc_aambs
   !! Everything here is checkable without an integral, a basis set of the
   !! working kind, or an SCF -- which is the point. The quasi-atomic
   !! construction defines each of its orbital spaces by an exact dimension
   !! rather than by a threshold, so the counting is load-bearing: get
   !! `N_VVO = N_mbs - N_occ` wrong and the SVD selects a different number of
   !! vectors and the whole analysis is of a different space, silently.
   !!
   !! Paper I (West, Schmidt, Gordon, Ruedenberg, J. Chem. Phys. 139, 234107
   !! (2013)) tabulates these counts for eight molecules in its Table I, which
   !! makes them a published reference for a stage that has no other one.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use mqc_error, only: error_t
   use mqc_aambs, only: aambs_element_counts, aambs_dimensions, aambs_dimensions_t, &
                        aambs_file, aambs_set_name, aambs_set_hamiltonian, &
                        aambs_correlating_set, aambs_holds_element, aambs_free_atom, &
                        aambs_free_atom_t, AAMBS_DEFAULT_SET, &
                        AAMBS_HAMILTONIAN_NONRELATIVISTIC
   implicit none
   private

   public :: collect_mqc_aambs_tests

contains

   subroutine collect_mqc_aambs_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("element_counts_match_gamess", test_element_counts), &
                  new_unittest("paper_one_table_one", test_paper_one_table_one), &
                  new_unittest("core_is_semicore_aware", test_semicore), &
                  new_unittest("refusals", test_refusals), &
                  new_unittest("the_default_set_is_the_transcribed_table", &
                               test_default_set), &
                  new_unittest("an_unknown_set_is_refused_by_name", test_unknown_set), &
                  new_unittest("the_correlated_sets_keep_the_minimal_counts", &
                               test_correlated_sets), &
                  new_unittest("a_generated_set_records_its_free_atoms", test_free_atom) &
                  ]
   end subroutine collect_mqc_aambs_tests

   subroutine test_element_counts(error)
      !! Spot values against GAMESS's own tables
      !!
      !! `NVVOS_NUMCOR` (vvos.src) for the core and `LOCAL_NUMVAL` (locsvd.src)
      !! for the valence. Hydrogen has no core at all; carbon is the textbook
      !! 1s core with four valence; potassium is the case where the 3d shell
      !! exists in the basis but the valence is a single 4s.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      integer :: core, valence

      call aambs_element_counts(1, core, valence, err)
      call check(error,.not. err%has_error(), "hydrogen should be in the table")
      if (allocated(error)) return
      call check(error, core, 0, "hydrogen has no chemical core")
      if (allocated(error)) return
      call check(error, valence, 1, "hydrogen has one valence orbital")
      if (allocated(error)) return

      call aambs_element_counts(6, core, valence, err)
      call check(error, core, 1, "carbon has a 1s core")
      if (allocated(error)) return
      call check(error, valence, 4, "carbon has 2s2p valence")
      if (allocated(error)) return

      call aambs_element_counts(19, core, valence, err)
      call check(error, core, 9, "potassium has a nine-orbital core")
      if (allocated(error)) return
      call check(error, valence, 1, "potassium has a single 4s valence orbital")
      if (allocated(error)) return

      call aambs_element_counts(54, core, valence, err)
      call check(error,.not. err%has_error(), "xenon is the last element in the table")
      if (allocated(error)) return
      call check(error, core, 23, "xenon has a 23-orbital core")
      if (allocated(error)) return
      call check(error, valence, 4, "xenon has 5s5p valence")
   end subroutine test_element_counts

   subroutine test_semicore(error)
      !! The core is the *chemical* core, which is not the frozen core
      !!
      !! Scandium through zinc keep 3d in the valence, so the core stops at the
      !! argon shell: nine orbitals. Gallium through krypton have a filled and
      !! chemically inert 3d, which is counted as core: fourteen. A frozen-core
      !! count would say ten for both. This distinction is why the two counts
      !! are shipped as data rather than derived from the electron
      !! configuration, and getting it wrong moves four orbitals between the
      !! core and valence spaces for every fourth-row element.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      integer :: core, valence

      call aambs_element_counts(30, core, valence, err)   ! zinc
      call check(error, core, 9, "zinc keeps 3d in the valence")
      if (allocated(error)) return
      call check(error, valence, 6, "zinc has 3d and 4s in the valence")
      if (allocated(error)) return

      call aambs_element_counts(31, core, valence, err)   ! gallium
      call check(error, core, 14, "gallium counts its filled 3d as core")
      if (allocated(error)) return
      call check(error, valence, 4, "gallium has 4s4p valence")
   end subroutine test_semicore

   subroutine test_paper_one_table_one(error)
      !! Table I of Paper I, all eight molecules
      !!
      !! Columns are the inner-shell count, the filled valence count, the number
      !! of valence-virtual orbitals to be recovered, and the total minimal-basis
      !! dimension. The electron count is supplied rather than derived so the
      !! test states its own premises; the point of the check is the partition,
      !! not the arithmetic that produced the electron count.
      type(error_type), allocatable, intent(out) :: error

      ! HNO
      call one_row(error, [1, 7, 8], 16, 2, 6, 3, 11, "HNO, nitroxyl")
      if (allocated(error)) return
      ! NaCl
      call one_row(error, [11, 17], 28, 10, 4, 1, 15, "NaCl, table salt")
      if (allocated(error)) return
      ! HNCO
      call one_row(error, [1, 7, 6, 8], 22, 3, 8, 5, 16, "HNCO, isocyanic acid")
      if (allocated(error)) return
      ! HOCH=O, formic acid
      call one_row(error, [1, 8, 6, 1, 8], 24, 3, 9, 5, 17, "HCOOH, formic acid")
      if (allocated(error)) return
      ! H2Si=CH2, silene
      call one_row(error, [1, 1, 14, 6, 1, 1], 24, 6, 6, 6, 18, "H2SiCH2, silene")
      if (allocated(error)) return
      ! SO2
      call one_row(error, [16, 8, 8], 32, 7, 9, 3, 19, "SO2, sulfur dioxide")
      if (allocated(error)) return
      ! MnO4-, permanganate. One extra electron, hence 57 rather than 56.
      call one_row(error, [25, 8, 8, 8, 8], 58, 13, 16, 6, 35, "MnO4-, permanganate")
      if (allocated(error)) return
      ! As4S4, realgar
      call one_row(error, [33, 33, 33, 33, 16, 16, 16, 16], 196, 76, 22, 10, 108, &
                   "As4S4, realgar")
   end subroutine test_paper_one_table_one

   subroutine one_row(error, atomic_numbers, n_electrons, n_core, n_valocc, &
                      n_vvo, n_mbs, label)
      !! One row of Paper I Table I
      type(error_type), allocatable, intent(inout) :: error
      integer, intent(in) :: atomic_numbers(:)
      integer, intent(in) :: n_electrons
      integer, intent(in) :: n_core, n_valocc, n_vvo, n_mbs
      character(len=*), intent(in) :: label

      type(aambs_dimensions_t) :: dims
      type(error_t) :: err

      call aambs_dimensions(atomic_numbers, n_electrons, dims, err)
      call check(error,.not. err%has_error(), label//": dimensions should be available")
      if (allocated(error)) return

      call check(error, dims%n_core, n_core, label//": inner-shell count")
      if (allocated(error)) return
      call check(error, dims%n_valocc, n_valocc, label//": filled valence count")
      if (allocated(error)) return
      call check(error, dims%n_vvo, n_vvo, label//": valence-virtual count")
      if (allocated(error)) return
      call check(error, dims%n_mbs, n_mbs, label//": minimal-basis dimension")
      if (allocated(error)) return

      ! The identity the whole partition rests on. Stated separately because it
      ! is what a wrong core or valence table breaks first, and because Table I
      ! is internally consistent only if it holds.
      call check(error, dims%n_core + dims%n_valocc + dims%n_vvo, dims%n_mbs, &
                 label//": core + filled valence + valence-virtual must be the "// &
                 "whole minimal basis")
   end subroutine one_row

   subroutine test_refusals(error)
      !! The three ways the counting can be asked something it cannot answer
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      type(aambs_dimensions_t) :: dims
      integer :: core, valence

      ! Beyond xenon there is no non-relativistic table.
      call aambs_element_counts(55, core, valence, err)
      call check(error, err%has_error(), "caesium is past the end of the table and "// &
                 "should be refused rather than silently given zero orbitals")
      if (allocated(error)) return
      call err%clear()

      ! An odd electron count is not a closed shell.
      call aambs_dimensions([8, 1], 9, dims, err)
      call check(error, err%has_error(), "an odd electron count should be refused")
      if (allocated(error)) return
      call err%clear()

      ! More occupied orbitals than the minimal basis can hold. Two hydrogens
      ! have two minimal-basis orbitals between them, so six electrons cannot
      ! fit -- n_vvo would come out negative.
      call aambs_dimensions([1, 1], 6, dims, err)
      call check(error, err%has_error(), "an occupied space larger than the minimal "// &
                 "basis should be refused rather than produce a negative dimension")
   end subroutine test_refusals

   subroutine test_default_set(error)
      !! Naming no set, or naming `aambs`, is the table transcribed from GAMESS
      !!
      !! The generated sets sit beside it as files of their own and are reached
      !! only by name, so that a deck written before they existed analyses
      !! against exactly what it did then.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      character(len=:), allocatable :: unnamed, named, hamiltonian, companion
      integer :: core, valence, core_named, valence_named

      call check(error, aambs_set_name(), AAMBS_DEFAULT_SET, &
                 "no set named should mean the default")
      if (allocated(error)) return
      call check(error, aambs_set_name("  AAMBS-X2C "), "aambs-x2c", &
                 "a set name is a file stem, trimmed and lower-cased")
      if (allocated(error)) return

      call aambs_file(unnamed, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call aambs_file(named, err, "aambs")
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, unnamed, named, "naming the default set should find the same file")
      if (allocated(error)) return

      call aambs_element_counts(26, core, valence, err)
      call aambs_element_counts(26, core_named, valence_named, err, "aambs")
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, core == core_named .and. valence == valence_named, &
                 "iron's counts should not depend on whether the default is named")
      if (allocated(error)) return

      ! The transcribed table is non-relativistic and carries no correlating
      ! shells; both are read from the file, and both are absent from it.
      call aambs_set_hamiltonian(hamiltonian, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, hamiltonian, AAMBS_HAMILTONIAN_NONRELATIVISTIC, &
                 "the transcribed table is non-relativistic")
      if (allocated(error)) return
      call aambs_correlating_set(companion, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, len(companion), 0, &
                 "the transcribed table names no correlating basis")
   end subroutine test_default_set

   subroutine test_unknown_set(error)
      !! A set that is not there, and a name that could not be one
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      type(aambs_dimensions_t) :: dims
      character(len=:), allocatable :: path
      integer :: core, valence

      call aambs_element_counts(6, core, valence, err, "no-such-set")
      call check(error, err%has_error(), "a set with no file should be refused")
      if (allocated(error)) return
      call check(error, index(err%get_message(), "no-such-set") > 0, &
                 "the refusal should name the set asked for: "//err%get_message())
      if (allocated(error)) return
      call err%clear()

      call aambs_dimensions([8, 1, 1], 10, dims, err, "no-such-set")
      call check(error, err%has_error(), &
                 "the dimensions of a molecule in a set with no file should be refused")
      if (allocated(error)) return
      call err%clear()

      ! A set is a file stem under basis_sets/aambs/ and nothing else, so a
      ! name with a path in it is refused before any file is looked for.
      call aambs_file(path, err, "../sto-3g")
      call check(error, err%has_error(), "a path is not a set name")
      if (allocated(error)) return
      call check(error, index(err%get_message(), "cannot name") > 0, &
                 "the refusal should say the name is the problem: "//err%get_message())
   end subroutine test_unknown_set

   subroutine test_correlated_sets(error)
      !! `caambs-scf` and `caambs`: the same minimal counts, and a companion
      !!
      !! A correlated set changes what its valence shells are, or leaves them
      !! alone, but never how many there are: the core and valence counts of
      !! every element it holds are the transcribed table's, which is what lets
      !! the energy resolution read a core count without asking which set is
      !! in use. It covers hydrogen to argon and names a second file for its
      !! correlating shells, which holds carbon and not hydrogen -- one valence
      !! electron has no valence correlation to make a correlating shell from.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      character(len=:), allocatable :: companion, hamiltonian
      character(len=14), parameter :: SETS(2) = [character(len=14) :: "caambs-scf", &
                                                                                                                 "caambs"]
      integer :: iset, z, core, valence, core_ref, valence_ref
      logical :: holds

      do iset = 1, size(SETS)
         do z = 1, 18
            call aambs_element_counts(z, core_ref, valence_ref, err)
            call aambs_element_counts(z, core, valence, err, trim(SETS(iset)))
            call check(error,.not. err%has_error(), err%get_message())
            if (allocated(error)) return
            call check(error, core == core_ref .and. valence == valence_ref, &
                       trim(SETS(iset))//": the minimal counts of every element "// &
                       "should be the transcribed table's")
            if (allocated(error)) return
         end do

         ! Potassium is past what the correlated sets were generated for.
         call aambs_element_counts(19, core, valence, err, trim(SETS(iset)))
         call check(error, err%has_error(), trim(SETS(iset))//" should not hold potassium")
         if (allocated(error)) return
         call check(error, index(err%get_message(), trim(SETS(iset))) > 0, &
                    "the refusal should name the set: "//err%get_message())
         if (allocated(error)) return
         call err%clear()

         call aambs_set_hamiltonian(hamiltonian, err, trim(SETS(iset)))
         call check(error, hamiltonian, AAMBS_HAMILTONIAN_NONRELATIVISTIC, &
                    trim(SETS(iset))//" is non-relativistic")
         if (allocated(error)) return

         call aambs_correlating_set(companion, err, trim(SETS(iset)))
         call check(error,.not. err%has_error(), err%get_message())
         if (allocated(error)) return
         call check(error, companion, trim(SETS(iset))//"-correlating", &
                    "the correlated set should name its correlating basis")
         if (allocated(error)) return

         call aambs_holds_element(6, holds, err, companion)
         call check(error, holds, "carbon should have correlating shells")
         if (allocated(error)) return
         call aambs_holds_element(1, holds, err, companion)
         call check(error,.not. holds, "hydrogen has one valence electron and so "// &
                    "no correlating shell of its own")
         if (allocated(error)) return
         call aambs_holds_element(11, holds, err, companion)
         call check(error,.not. holds, "sodium likewise")
         if (allocated(error)) return
      end do
   end subroutine test_correlated_sets

   subroutine test_free_atom(error)
      !! The free atom a generated set was made from travels with the set
      !!
      !! Carbon in `caambs-scf` is the 3P ground term at frozen-core UCCSD in the
      !! augmented primitives, -37.7838845033 hartree: the term-averaged SCF
      !! energy of the tabulated shells, -37.6883034560, plus a correlation
      !! energy of -0.0955810473. The number is the generator's
      !! (`tools/aambs/generate_caambs.py`, PySCF 2.15.1) and is held here to
      !! the digits the file carries. The transcribed table records no atoms.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      type(aambs_free_atom_t) :: atom

      call aambs_free_atom(6, atom, err, "caambs-scf")
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, atom%available, "caambs-scf should record carbon's free atom")
      if (allocated(error)) return
      call check(error, atom%term, "3P", "carbon's ground term")
      if (allocated(error)) return
      call check(error, atom%energy, -37.7838845033_dp, thr=1.0e-9_dp, &
                 message="carbon's frozen-core UCCSD energy in the set's primitives")
      if (allocated(error)) return
      call check(error,.not. atom%has_kinetic, &
                 "no kinetic and potential split is recorded for a correlated atom")
      if (allocated(error)) return

      call aambs_free_atom(6, atom, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error,.not. atom%available, &
                 "the transcribed table records no free atoms")
   end subroutine test_free_atom

end module test_mqc_aambs

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_aambs, only: collect_mqc_aambs_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_aambs", collect_mqc_aambs_tests)]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if
end program tester
