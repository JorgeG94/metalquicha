!! A deck's multiplicity names the spin of the CASCI or CASSCF state it gets
module test_mqc_cas_spin
   !! The component `M_S = S` of an active space holds every state of spin `S`
   !! and above, and nothing in the sigma product tells them apart, so a solve
   !! for the lowest root returns a quartet for a doublet deck wherever the
   !! quartet lies below. These are the cases that did, with the two that
   !! AVAS split into the wrong electron counts.
   !!
   !! References are PySCF 2.15 on this repository's basis JSON, with
   !! `fix_spin_(ss=S(S+1))` on the CI solver, and each state below them was
   !! computed the same way so that the tests can say it is there.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use mqc_error, only: error_t
   use mqc_czt_bridge, only: run_czt_mcscf
   use mqc_cuest_iface, only: cuest_scf_settings_t
   use mqc_physical_fragment, only: physical_fragment_t, to_bohr
   use mqc_result_types, only: calculation_result_t
   use mqc_czt_integrals, only: czt_molecule_t, build_czt_molecule
   use mqc_czt_rhf, only: rhf_result_t, run_czt_uhf
   use mqc_czt_restricted_open, only: restricted_open_orbitals
   use mqc_czt_casci, only: run_czt_casci, run_czt_ormas_ci, casci_result_t
   implicit none
   private

   public :: collect_mqc_cas_spin_tests

   real(dp), parameter :: TOL_ENERGY = 1.0e-8_dp
   real(dp), parameter :: TOL_SPIN = 1.0e-7_dp

contains

   subroutine collect_mqc_cas_spin_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("doublet_with_a_quartet_below", doublet_casscf), &
                  new_unittest("doublet_ci_with_a_quartet_below", doublet_casci), &
                  new_unittest("singlet_with_a_quintet_below", singlet_casscf), &
                  new_unittest("triplet_with_a_quintet_below", triplet_casscf), &
                  new_unittest("near_diagonal_hamiltonian", quartet_casci), &
                  new_unittest("restricted_space_with_a_quartet_below", ormas_doublet), &
                  new_unittest("avas_on_a_triplet", avas_triplet), &
                  new_unittest("avas_on_a_doublet", avas_doublet), &
                  new_unittest("a_named_guess_is_where_it_starts", named_guess_closed), &
                  new_unittest("a_named_guess_for_an_open_shell", named_guess_open), &
                  new_unittest("a_guess_it_has_not_is_refused", named_guess_refused), &
                  new_unittest("a_checkpoint_for_a_term_is_refused", checkpoint_of_a_term) &
                  ]
   end subroutine collect_mqc_cas_spin_tests

   subroutine diatomic(z_first, z_second, distance, multiplicity, fragment)
      !! Two neutral atoms on the z axis, as the driver hands them to the bridge
      integer, intent(in) :: z_first, z_second, multiplicity
      real(dp), intent(in) :: distance      !! Bohr
      type(physical_fragment_t), intent(out) :: fragment

      fragment%n_atoms = 2
      fragment%charge = 0
      fragment%multiplicity = multiplicity
      fragment%nelec = z_first + z_second
      fragment%n_caps = 0
      fragment%element_numbers = [z_first, z_second]
      allocate (fragment%coordinates(3, 2))
      fragment%coordinates = 0.0_dp
      fragment%coordinates(3, 2) = distance
   end subroutine diatomic

   subroutine tight_settings(settings)
      !! 6-31G and an SCF tight enough for energies to 1e-8
      type(cuest_scf_settings_t), intent(out) :: settings

      settings%basis_set = "6-31g"
      settings%energy_tol = 1.0e-11_dp
      settings%max_iter = 300
      settings%mcscf%max_macro_iter = 300
   end subroutine tight_settings

   subroutine full_valence_casscf(fragment, expected, label, error)
      !! The CASSCF energy of a full valence deck
      type(physical_fragment_t), intent(in) :: fragment
      real(dp), intent(in) :: expected
      character(len=*), intent(in) :: label
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(calculation_result_t) :: result

      call tight_settings(settings)
      settings%mcscf%full_valence = .true.
      call run_czt_mcscf(settings, fragment, result)
      call check(error,.not. result%has_error, label//": "//result%error%get_message())
      if (allocated(error)) return
      call check(error, result%energy%scf, expected, thr=TOL_ENERGY, more=label)
   end subroutine full_valence_casscf

   subroutine doublet_casscf(error)
      !! N and He at 3 bohr, a 2D nitrogen where the ground state is 4S
      !!
      !! The quartet, -57.182245608617 hartree, was the answer to this deck.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: DOUBLET = -57.102354588798_dp
      type(physical_fragment_t) :: fragment

      call diatomic(7, 2, 3.0_dp, 2, fragment)
      call full_valence_casscf(fragment, DOUBLET, "the N-He doublet", error)
   end subroutine doublet_casscf

   subroutine singlet_casscf(error)
      !! B2, whose CAS(6,8) has a quintet 28 millihartree below its first singlet
      !!
      !! The quintet, -49.198804090 hartree, was the answer to this deck.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: SINGLET = -49.171127239984_dp
      type(physical_fragment_t) :: fragment

      call diatomic(5, 5, 3.0236_dp, 1, fragment)
      call full_valence_casscf(fragment, SINGLET, "the B2 singlet", error)
   end subroutine singlet_casscf

   subroutine triplet_casscf(error)
      !! B2 pushed together to 2.3 bohr, where a quintet lies below the triplet
      !!
      !! The quintet, -49.083249619 hartree, was the answer to this deck.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: TRIPLET = -49.056922172926_dp
      type(physical_fragment_t) :: fragment

      call diatomic(5, 5, 2.3_dp, 3, fragment)
      call full_valence_casscf(fragment, TRIPLET, "the B2 triplet", error)
   end subroutine triplet_casscf

   subroutine quartet_orbitals(mol, orbitals, energy, err)
      !! N and He at 5 bohr, on the restricted open-shell orbitals of the quartet
      type(czt_molecule_t), intent(out) :: mol
      real(dp), allocatable, intent(out) :: orbitals(:, :)
      real(dp), intent(out) :: energy
      type(error_t), intent(inout) :: err

      real(dp), parameter :: COORDINATES(3, 2) = reshape( &
                             [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 5.0_dp], [3, 2])
      type(rhf_result_t) :: scf
      real(dp), allocatable :: overlap(:, :)

      energy = 0.0_dp
      call build_czt_molecule([7, 2], ["N ", "He"], COORDINATES, "6-31g", mol, err)
      if (err%has_error()) return
      call run_czt_uhf(mol, 9, 4, 200, 1.0e-12_dp, 1.0e-10_dp, .false., scf, err, &
                       restricted_open=.true.)
      if (err%has_error()) return
      energy = scf%energy
      call mol%overlap(overlap)
      call restricted_open_orbitals(scf, overlap, orbitals, err)
   end subroutine quartet_orbitals

   subroutine doublet_casci(error)
      !! One CI, with the spin and the reason it took two solves
      !!
      !! Orbitals of the quartet, so that they do not depend on which of the
      !! doublet's several Hartree-Fock solutions an SCF finds.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: DOUBLET = -57.129541238446_dp
      type(czt_molecule_t) :: mol
      type(casci_result_t) :: ci, again
      type(error_t) :: err
      real(dp), allocatable :: orbitals(:, :), guess(:, :, :)
      real(dp) :: energy

      call quartet_orbitals(mol, orbitals, energy, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call run_czt_casci(mol, orbitals, 1, 5, 4, 3, ci, err, tolerance=1.0e-11_dp)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, ci%converged, "the CI should converge")
      if (allocated(error)) return
      call check(error, ci%spin_square, 0.75_dp, thr=TOL_SPIN, more="<S^2> of a doublet")
      if (allocated(error)) return
      call check(error, ci%energy, DOUBLET, thr=TOL_ENERGY, more="the doublet's CASCI")
      if (allocated(error)) return
      call check(error, ci%spin_penalised, "a quartet lies below, so the penalty was needed")
      if (allocated(error)) return

      ! What a CASSCF does with it: continue from the vector, penalised from
      ! the start or not told. Either way back to the same state.
      allocate (guess(size(ci%ci_vector, 1), size(ci%ci_vector, 2), 1))
      guess(:, :, 1) = ci%ci_vector
      call run_czt_casci(mol, orbitals, 1, 5, 4, 3, again, err, tolerance=1.0e-11_dp, &
                         guess=guess, spin_penalty=.true.)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, again%energy, ci%energy, thr=1.0e-11_dp, more="continued, penalised")
      if (allocated(error)) return
      call check(error, again%sigma_products < 10, "a converged vector should need little")
      if (allocated(error)) return
      call run_czt_casci(mol, orbitals, 1, 5, 4, 3, again, err, tolerance=1.0e-11_dp, &
                         guess=guess)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, again%energy, ci%energy, thr=1.0e-11_dp, more="continued, not told")
      call mol%destroy()
   end subroutine doublet_casci

   subroutine quartet_casci(error)
      !! Ten determinants of which one is the quartet's whole wave function
      !!
      !! The Hamiltonian is nearly its diagonal there, so the preconditioned
      !! residual is the Ritz vector itself. A solve started from a mixture
      !! had nothing to expand with and stopped 2.6 millihartree up.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(casci_result_t) :: ci
      type(error_t) :: err
      real(dp), allocatable :: orbitals(:, :)
      real(dp) :: energy

      call quartet_orbitals(mol, orbitals, energy, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call run_czt_casci(mol, orbitals, 1, 5, 5, 2, ci, err, tolerance=1.0e-11_dp)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, ci%converged, "the CI should converge")
      if (allocated(error)) return
      call check(error, ci%energy, energy, thr=1.0e-10_dp, &
                 more="the quartet is its restricted open-shell determinant")
      if (allocated(error)) return
      call check(error,.not. ci%spin_penalised, "nothing lies below it")
      call mol%destroy()
   end subroutine quartet_casci

   subroutine ormas_doublet(error)
      !! An occupation-restricted CI returns the spin asked for as well
      !!
      !! One subspace holding everything, so the space is `doublet_casci`'s,
      !! with the quartet below in it, and so is the reference.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: DOUBLET = -57.129541238446_dp
      type(czt_molecule_t) :: mol
      type(casci_result_t) :: ci
      type(error_t) :: err
      real(dp), allocatable :: orbitals(:, :)
      real(dp) :: energy

      call quartet_orbitals(mol, orbitals, energy, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call run_czt_ormas_ci(mol, orbitals, 1, 5, 4, 3, [1], [7], [7], ci, err, &
                            tolerance=1.0e-11_dp)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, ci%spin_square, 0.75_dp, "<S^2> of a doublet", thr=TOL_SPIN)
      if (allocated(error)) return
      call check(error, ci%energy, DOUBLET, "the restricted doublet", thr=TOL_ENERGY)
      if (allocated(error)) return
      call check(error, ci%spin_penalised, "the quartet below has to be penalised")
      call mol%destroy()
   end subroutine ormas_doublet

   subroutine avas_casscf(fragment, labels, restricted_open, expected, space, label, error)
      !! The CASSCF energy and the active space of an AVAS deck
      type(physical_fragment_t), intent(in) :: fragment
      character(len=*), intent(in) :: labels(:)
      logical, intent(in) :: restricted_open
      real(dp), intent(in) :: expected
      integer, intent(in) :: space(4)
         !! Inactive and active orbitals, alpha and beta active electrons
      character(len=*), intent(in) :: label
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(calculation_result_t) :: result

      call tight_settings(settings)
      settings%restricted_open = restricted_open
      settings%mcscf%avas_orbitals = labels
      settings%mcscf%keep_orbitals = .true.
      call run_czt_mcscf(settings, fragment, result)
      call check(error,.not. result%has_error, label//": "//result%error%get_message())
      if (allocated(error)) return
      call check(error, all(result%mcscf_orbital_space == space), &
                 label//": another active space than PySCF's")
      if (allocated(error)) return
      call check(error, result%energy%scf, expected, thr=TOL_ENERGY, more=label)
   end subroutine avas_casscf

   subroutine two_configurations(fragment, electrons, guess, energy, error)
      !! A CASCI of a few electrons in two orbitals, which is the reference SCF's
      !! determinant and little more; `guess` unallocated leaves it unnamed
      type(physical_fragment_t), intent(in) :: fragment
      integer, intent(in) :: electrons
      character(len=:), allocatable, intent(in) :: guess
      real(dp), intent(out) :: energy
      type(error_type), allocatable, intent(out) :: error

      type(cuest_scf_settings_t) :: settings
      type(calculation_result_t) :: result

      call tight_settings(settings)
      settings%mcscf%optimize_orbitals = .false.
      settings%mcscf%n_active_electrons = electrons
      settings%mcscf%n_active_orbitals = 2
      settings%restricted_open = fragment%multiplicity > 1
      if (allocated(guess)) then
         settings%guess = guess
         settings%guess_set = .true.
      end if
      call run_czt_mcscf(settings, fragment, result)
      call check(error,.not. result%has_error, result%error%get_message())
      energy = result%energy%scf
      call result%destroy()
   end subroutine two_configurations

   subroutine named_guess_closed(error)
      !! F2 at 2.35 Angstrom, where `gwh` leads Hartree-Fock to a determinant 73
      !! millihartree above the one `sad` finds, and two electrons in two orbitals
      !! make up all of it but five
      !!
      !! A deck that names none starts from `gwh`, as it always has; one that
      !! writes `auto` out has asked for the CPU's choice, `sad`.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: UNNAMED = -198.695530052490_dp
         !! From the program as it was before a guess was read here
      type(physical_fragment_t) :: fragment
      character(len=:), allocatable :: guess
      real(dp) :: none, energy

      call diatomic(9, 9, to_bohr(2.35_dp), 1, fragment)
      call two_configurations(fragment, 2, guess, none, error)
      if (allocated(error)) return
      call check(error, none, UNNAMED, thr=1.0e-9_dp, more="no guess named")
      if (allocated(error)) return
      guess = "gwh"
      call two_configurations(fragment, 2, guess, energy, error)
      if (allocated(error)) return
      call check(error, energy, none, thr=1.0e-10_dp, more="gwh is what no name means")
      if (allocated(error)) return
      guess = "sad"
      call two_configurations(fragment, 2, guess, energy, error)
      if (allocated(error)) return
      call check(error, energy < none - 0.004_dp, "sad did not lead to the lower determinant")
      if (allocated(error)) return
      none = energy
      guess = "auto"
      call two_configurations(fragment, 2, guess, energy, error)
      if (allocated(error)) return
      call check(error, energy, none, thr=1.0e-10_dp, more="auto written out is sad")
   end subroutine named_guess_closed

   subroutine named_guess_open(error)
      !! An atom's density reaches a restricted open-shell reference as two
      !! spins': NH's triplet is the same from every guess, and stretched N2's
      !! is not
      type(error_type), allocatable, intent(out) :: error

      type(physical_fragment_t) :: fragment
      character(len=:), allocatable :: guess
      real(dp) :: none, energy
      real(dp) :: apart   !! The furthest a named guess ended from where no name does
      character(len=5), parameter :: NAMES(5) = ["core ", "sac  ", "sad  ", "sap  ", "minao"]
      integer :: k

      call diatomic(7, 1, 1.96_dp, 3, fragment)
      call two_configurations(fragment, 2, guess, none, error)
      if (allocated(error)) return
      do k = 1, size(NAMES)
         guess = trim(NAMES(k))
         call two_configurations(fragment, 2, guess, energy, error)
         if (allocated(error)) return
         call check(error, energy, none, thr=1.0e-8_dp, more="NH from "//guess)
         if (allocated(error)) return
      end do

      ! N2's at 1.6 Angstrom is not, so there it shows that the guess arrives.
      ! Its SCF has several solutions, and which of them a guess ends in changes
      ! with the integral library: `sad` ended 43 millihartree below `gwh` with
      ! one libfint and where `gwh` does with the next, when `sap` took its
      ! place. So no name is asked for its own solution, only that the names do
      ! not all end where no name does. With that libfint `gwh`, `sad` and
      ! `minao` end on -108.5553937160, `sap` on -108.5982279132, `core` on
      ! -108.5012168128 and `sac` on -108.3846708540.
      deallocate (guess)
      call diatomic(7, 7, to_bohr(1.6_dp), 3, fragment)
      call two_configurations(fragment, 2, guess, none, error)
      if (allocated(error)) return
      guess = "gwh"
      call two_configurations(fragment, 2, guess, energy, error)
      if (allocated(error)) return
      call check(error, energy, none, thr=1.0e-8_dp, more="gwh is what no name means")
      if (allocated(error)) return
      apart = 0.0_dp
      do k = 1, size(NAMES)
         guess = trim(NAMES(k))
         call two_configurations(fragment, 2, guess, energy, error)
         if (allocated(error)) return
         apart = max(apart, abs(energy - none))
      end do
      call check(error, apart > 0.01_dp, "every named guess ended where no name does")
   end subroutine named_guess_open

   subroutine named_guess_refused(error)
      !! One that is not implemented here, and one that is nowhere, by name
      type(error_type), allocatable, intent(out) :: error

      type(physical_fragment_t) :: fragment
      type(cuest_scf_settings_t) :: settings
      type(calculation_result_t) :: result
      character(len=20), parameter :: NAMES(2) = ["basis_set_projection", "hueckel             "]
      integer :: k

      call diatomic(7, 7, 2.1_dp, 1, fragment)
      do k = 1, size(NAMES)
         call tight_settings(settings)
         settings%mcscf%full_valence = .true.
         settings%guess = NAMES(k)
         settings%guess_set = .true.
         call run_czt_mcscf(settings, fragment, result)
         call check(error, result%has_error, "a guess it has not was let pass")
         if (allocated(error)) return
         call check(error, index(result%error%get_message(), trim(NAMES(k))) > 0 .and. &
                    index(result%error%get_message(), "keywords.scf.guess") > 0, &
                    result%error%get_message())
         if (allocated(error)) return
         call result%destroy()
      end do
   end subroutine named_guess_refused

   subroutine checkpoint_of_a_term(error)
      !! A term of a fragment expansion asks for the orbital file every other
      !! term would write too, and is refused by the key's name
      !!
      !! The deck's reader refuses it where the deck has the fragments. A
      !! session started from Python or C names them later, so the bridge is the
      !! one place every term passes. A fragment is a term when it maps its atoms
      !! back to a system's.
      type(error_type), allocatable, intent(out) :: error

      type(physical_fragment_t) :: fragment
      type(cuest_scf_settings_t) :: settings
      type(calculation_result_t) :: result

      call diatomic(7, 7, 2.1_dp, 1, fragment)
      fragment%local_to_global = [1, 2]
      call tight_settings(settings)
      settings%mcscf%full_valence = .true.
      settings%mcscf%checkpoint = "test_mqc_cas_spin_term.orb"
      call run_czt_mcscf(settings, fragment, result)
      call check(error, result%has_error, "a term's orbital file was let pass")
      if (allocated(error)) return
      call check(error, index(result%error%get_message(), "keywords.mcscf.checkpoint") > 0, &
                 result%error%get_message())
      call result%destroy()
   end subroutine checkpoint_of_a_term

   subroutine avas_triplet(error)
      !! O2 and NH, whose singly occupied orbitals AVAS has to count once
      !!
      !! O2 came out as the singlet, -149.604958703 hartree, or under
      !! `model.restricted_open` with eighteen electrons, -149.071601775.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: O2_TRIPLET = -149.640584018304_dp
      real(dp), parameter :: NH_TRIPLET = -54.965312557315_dp
      type(physical_fragment_t) :: fragment

      call diatomic(8, 8, 2.282_dp, 3, fragment)
      call avas_casscf(fragment, ["O 2p"], .false., O2_TRIPLET, [3, 7, 6, 4], "O2", error)
      if (allocated(error)) return
      call avas_casscf(fragment, ["O 2p"], .true., O2_TRIPLET, [3, 7, 6, 4], &
                       "O2 with restricted_open", error)
      if (allocated(error)) return
      call diatomic(7, 1, 1.96_dp, 3, fragment)
      call avas_casscf(fragment, ["N 2p", "H 1s"], .false., NH_TRIPLET, [1, 5, 4, 2], "NH", error)
   end subroutine avas_triplet

   subroutine avas_doublet(error)
      !! NO, an odd electron count
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: NO_DOUBLET = -129.296642198218_dp
      type(physical_fragment_t) :: fragment

      call diatomic(7, 8, 2.175_dp, 2, fragment)
      call avas_casscf(fragment, ["N 2p", "O 2p"], .false., NO_DOUBLET, [3, 7, 5, 4], "NO", error)
   end subroutine avas_doublet

end module test_mqc_cas_spin

program tester_cas_spin
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_cas_spin, only: collect_mqc_cas_spin_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_cas_spin", collect_mqc_cas_spin_tests)]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, '(i0, 1x, a)') stat, "test(s) failed!"
      error stop
   end if
end program tester_cas_spin
