!! The generated atomic minimal basis sets, atom by atom, as the program builds them
module test_mqc_aambs_sets
   !! `test_mqc_aambs` reads counts and labels out of the set files. This builds
   !! each atom of each set as a molecule of one centre and looks at the shells
   !! themselves, through the same reader and the same integrals the bonding
   !! analysis uses -- so a set that the generator's own checks pass but the
   !! program reads differently would show here.
   !!
   !! What every set has to satisfy is what the construction assumes: the
   !! shells of one atom are orthonormal (the alignment theorem behind the
   !! singular value decompositions needs both bases orthonormal), and a
   !! correlating shell is orthogonal to every minimal shell of its atom.
   !!
   !! The transcribed table is held to the same test where it is known to
   !! fail, which is why two of the generated sets exist.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use pic_io, only: to_char
   use mqc_error, only: error_t
   use mqc_elements, only: element_number_to_symbol
   use mqc_aambs, only: aambs_element_counts, aambs_set_hamiltonian, aambs_free_atom, &
                        aambs_free_atom_t, aambs_holds_element, &
                        AAMBS_HAMILTONIAN_SFX2C1E, AAMBS_HAMILTONIAN_NONRELATIVISTIC
   use mqc_czt_integrals, only: czt_molecule_t, mixed_basis_overlap
   use mqc_czt_quao, only: build_aambs_molecule
   implicit none
   private

   public :: collect_mqc_aambs_sets_tests

   real(dp), parameter :: ORTHONORMAL = 1.0e-7_dp
      !! What ten printed digits and the tabulated core shells' own
      !! normalisation allow. The regenerated sets are at 1e-10.
   integer, parameter :: LAST_Z = 54
   integer, parameter :: LAST_CORRELATED_Z = 18

contains

   subroutine collect_mqc_aambs_sets_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("every_generated_atom_is_orthonormal", test_orthonormal), &
                  new_unittest("the_transcribed_zinc_and_xenon_are_not", &
                               test_transcribed_defects), &
                  new_unittest("correlating_shells_are_orthogonal_to_minimal_ones", &
                               test_correlating_orthogonal), &
                  new_unittest("the_regenerated_set_keeps_every_count", test_nr_counts), &
                  new_unittest("the_relativistic_set_is_full_valence", test_x2c_counts), &
                  new_unittest("free_atoms_of_the_term_averaged_sets", test_free_atoms) &
                  ]
   end subroutine collect_mqc_aambs_sets_tests

   subroutine atom_overlap_defect(z, set, defect, err)
      !! Largest element of `S - 1` over one atom's minimal shells
      integer, intent(in) :: z
      character(len=*), intent(in) :: set
      real(dp), intent(out) :: defect
      type(error_t), intent(inout) :: err

      type(czt_molecule_t) :: atom
      real(dp), allocatable :: s(:, :)
      real(dp) :: origin(3, 1)
      character(len=2) :: symbol(1)
      integer :: i

      defect = 0.0_dp
      origin = 0.0_dp
      symbol(1) = element_number_to_symbol(z)
      call build_aambs_molecule([z], symbol, origin, atom, err, set)
      if (err%has_error()) return
      call atom%overlap(s)
      do i = 1, size(s, 1)
         s(i, i) = s(i, i) - 1.0_dp
      end do
      defect = maxval(abs(s))
      call atom%destroy()
   end subroutine atom_overlap_defect

   subroutine test_orthonormal(error)
      !! All shells of every atom of every generated set
      !!
      !! Hydrogen to xenon in `aambs-nr` and `aambs-x2c`, hydrogen to argon in
      !! the two correlated sets.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      character(len=14), parameter :: SETS(4) = [character(len=14) :: "aambs-nr", &
                                                                                      "aambs-x2c", "caambs-scf", "caambs"]
      integer :: iset, z, last
      real(dp) :: defect

      do iset = 1, size(SETS)
         last = LAST_Z
         if (iset > 2) last = LAST_CORRELATED_Z
         do z = 1, last
            call atom_overlap_defect(z, trim(SETS(iset)), defect, err)
            call check(error,.not. err%has_error(), err%get_message())
            if (allocated(error)) return
            call check(error, defect < ORTHONORMAL, trim(SETS(iset))//", Z = "// &
                       to_char(z)//": the shells of one atom should be orthonormal")
            if (allocated(error)) return
         end do
      end do
   end subroutine test_orthonormal

   subroutine test_transcribed_defects(error)
      !! Zinc and xenon in the transcribed table, and in the regenerated one
      !!
      !! The table's Zn 4s overlaps its 1s by 0.638 and its Xe 5p overlaps its
      !! 2p by 0.627: each is a mixture of the canonical occupied shells of
      !! its angular momentum, what an MCSCF leaves when a shell that is full
      !! in every state is put in the active space. They are transcribed as
      !! found. `aambs-nr` is plain RHF with every shell canonical, and both
      !! atoms are orthonormal there.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      real(dp) :: defect

      call atom_overlap_defect(30, "aambs", defect, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, defect, 0.638_dp, thr=1.0e-3_dp, &
                 message="the transcribed Zn 4s overlaps 1s by 0.638")
      if (allocated(error)) return
      call atom_overlap_defect(54, "aambs", defect, err)
      call check(error, defect, 0.627_dp, thr=1.0e-3_dp, &
                 message="the transcribed Xe 5p overlaps 2p by 0.627")
      if (allocated(error)) return

      call atom_overlap_defect(30, "aambs-nr", defect, err)
      call check(error, defect < ORTHONORMAL, "the regenerated zinc should be orthonormal")
      if (allocated(error)) return
      call atom_overlap_defect(54, "aambs-nr", defect, err)
      call check(error, defect < ORTHONORMAL, "the regenerated xenon should be orthonormal")
   end subroutine test_transcribed_defects

   subroutine test_correlating_orthogonal(error)
      !! A correlating shell has nothing of its atom's minimal shells in it
      !!
      !! For every element the two companions hold. In `caambs-scf` the minimal
      !! shells are the tabulated ones and the correlating shells were
      !! projected off them; in `caambs` both are natural shells of
      !! one density. Either way the overlap between the two files is zero.
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: minimal, correlating
      type(error_t) :: err
      real(dp), allocatable :: mixed(:, :)
      real(dp) :: origin(3, 1)
      character(len=14), parameter :: SETS(2) = [character(len=14) :: "caambs-scf", &
                                                                                                                 "caambs"]
      character(len=2) :: symbol(1)
      integer :: iset, z, n_held
      logical :: holds

      origin = 0.0_dp
      do iset = 1, size(SETS)
         n_held = 0
         do z = 1, LAST_CORRELATED_Z
            call aambs_holds_element(z, holds, err, trim(SETS(iset))//"-correlating")
            call check(error,.not. err%has_error(), err%get_message())
            if (allocated(error)) return
            if (.not. holds) cycle
            n_held = n_held + 1
            symbol(1) = element_number_to_symbol(z)
            call build_aambs_molecule([z], symbol, origin, minimal, err, trim(SETS(iset)))
            call build_aambs_molecule([z], symbol, origin, correlating, err, &
                                      trim(SETS(iset))//"-correlating")
            call check(error,.not. err%has_error(), err%get_message())
            if (allocated(error)) return
            call mixed_basis_overlap(minimal, correlating, mixed, err)
            call check(error,.not. err%has_error(), err%get_message())
            if (allocated(error)) return
            call check(error, maxval(abs(mixed)) < ORTHONORMAL, trim(SETS(iset))// &
                       ", Z = "//to_char(z)//": a correlating shell overlaps a minimal one")
            if (allocated(error)) return
            call minimal%destroy()
            call correlating%destroy()
         end do
         ! Fifteen: hydrogen to argon less H, Li and Na.
         call check(error, n_held, 15, trim(SETS(iset))//": elements with correlating shells")
         if (allocated(error)) return
      end do
   end subroutine test_correlating_orthogonal

   subroutine test_nr_counts(error)
      !! `aambs-nr` has the transcribed table's counts for every element
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      character(len=:), allocatable :: hamiltonian
      integer :: z, core, valence, core_ref, valence_ref

      do z = 1, LAST_Z
         call aambs_element_counts(z, core_ref, valence_ref, err)
         call aambs_element_counts(z, core, valence, err, "aambs-nr")
         call check(error,.not. err%has_error(), err%get_message())
         if (allocated(error)) return
         call check(error, core == core_ref .and. valence == valence_ref, &
                    "Z = "//to_char(z)//": aambs-nr should keep the table's counts")
         if (allocated(error)) return
      end do
      call aambs_set_hamiltonian(hamiltonian, err, "aambs-nr")
      call check(error, hamiltonian, AAMBS_HAMILTONIAN_NONRELATIVISTIC, &
                 "aambs-nr is non-relativistic")
   end subroutine test_nr_counts

   subroutine test_x2c_counts(error)
      !! `aambs-x2c`: the same core everywhere, and a full valence shell
      !!
      !! One valence orbital for H and He; four (`ns np`) for Li-Ne, Na-Ar,
      !! Ga-Kr and In-Xe; nine (`ns (n-1)d np`) for K-Zn and Rb-Cd -- Table
      !! 1-3 of Schoendorff et al., J. Phys. Chem. A 121, 3588 (2017). The
      !! core is never moved: the energy resolution reads core counts without
      !! asking which set is in use.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      character(len=:), allocatable :: hamiltonian
      integer :: z, core, valence, core_ref, valence_ref, expected

      do z = 1, LAST_Z
         call aambs_element_counts(z, core_ref, valence_ref, err)
         call aambs_element_counts(z, core, valence, err, "aambs-x2c")
         call check(error,.not. err%has_error(), err%get_message())
         if (allocated(error)) return
         call check(error, core, core_ref, "Z = "//to_char(z)// &
                    ": a full-valence set must not move the chemical core")
         if (allocated(error)) return
         if (z <= 2) then
            expected = 1
         else if ((z >= 19 .and. z <= 30) .or. (z >= 37 .and. z <= 48)) then
            expected = 9
         else
            expected = 4
         end if
         call check(error, valence, expected, "Z = "//to_char(z)// &
                    ": valence orbitals of the full-valence set")
         if (allocated(error)) return
      end do
      call aambs_set_hamiltonian(hamiltonian, err, "aambs-x2c")
      call check(error, hamiltonian, AAMBS_HAMILTONIAN_SFX2C1E, &
                 "aambs-x2c was made with sf-X2C-1e and says so")
   end subroutine test_x2c_counts

   subroutine test_free_atoms(error)
      !! The free atoms the two term-averaged sets record
      !!
      !! Carbon's 3P is -37.6883034560 hartree in the tabulated primitives,
      !! the number PySCF's own state-averaged CASSCF gives for it without any
      !! of the generator's symmetry machinery, and its kinetic energy
      !! satisfies the virial theorem to 2e-6: the orbitals are the term's
      !! own. Nickel's 3F does not, by 2.6e-3, because nickel's shells are
      !! optimised for an average of three terms and not for the lowest one.
      !! The relativistic set records the energy, 15.2 mhartree lower for
      !! carbon, and no kinetic energy: the shells do not determine the
      !! kinetic part of the X2C Hamiltonian.
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: err
      type(aambs_free_atom_t) :: atom

      call aambs_free_atom(6, atom, err, "aambs-nr")
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, atom%available .and. atom%has_kinetic, &
                 "aambs-nr should record carbon's free atom with its kinetic energy")
      if (allocated(error)) return
      call check(error, atom%term, "3P", "carbon's ground term")
      if (allocated(error)) return
      call check(error, atom%energy, -37.6883034560_dp, thr=1.0e-9_dp, &
                 message="carbon 3P, term-averaged SCF in the tabulated primitives")
      if (allocated(error)) return
      call check(error, atom%kinetic + atom%potential, atom%energy, thr=1.0e-10_dp, &
                 message="kinetic and potential should add up to the energy")
      if (allocated(error)) return
      call check(error, -atom%potential/atom%kinetic, 2.0_dp, thr=1.0e-5_dp, &
                 message="carbon's own orbitals satisfy the virial theorem")
      if (allocated(error)) return

      call aambs_free_atom(28, atom, err, "aambs-nr")
      call check(error, atom%term, "3F", "nickel's ground term")
      if (allocated(error)) return
      call check(error, -atom%potential/atom%kinetic, 2.0026_dp, thr=1.0e-4_dp, &
                 message="nickel's 3F in orbitals averaged over three terms is "// &
                 "off the virial ratio, and by this much")
      if (allocated(error)) return

      call aambs_free_atom(6, atom, err, "aambs-x2c")
      call check(error, atom%available .and. .not. atom%has_kinetic, &
                 "aambs-x2c records the energy and no kinetic part")
      if (allocated(error)) return
      call check(error, atom%energy, -37.7034637185_dp, thr=1.0e-9_dp, &
                 message="carbon 3P under sf-X2C-1e")
   end subroutine test_free_atoms

end module test_mqc_aambs_sets

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_aambs_sets, only: collect_mqc_aambs_sets_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = "('#', *(1x, a))"

   stat = 0
   testsuites = [new_testsuite("mqc_aambs_sets", collect_mqc_aambs_sets_tests)]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if
end program tester
