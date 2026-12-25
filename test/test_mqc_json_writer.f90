!! The output document, written and read back
module test_mqc_json_writer
   !! `write_json_output` is the only place this program writes JSON, and what
   !! it writes is the contract every consumer reads: the validation harness
   !! scrapes `total_energy` from it, the Python interface reads the gradient
   !! norm, the SAPT and bonding sections out of it, and a restart compares its
   !! fingerprint. Nothing checked that contract -- the writer was reached only
   !! by running whole calculations, which assert on energies rather than on
   !! the shape of the file, so a renamed key or a section written under the
   !! wrong mode broke a consumer and no test.
   !!
   !! Each case here fills a `json_output_data_t` by hand, writes it, and reads
   !! the file back with json-fortran. That is the round trip a consumer makes,
   !! and it is deliberately done through `write_json_output` rather than the
   !! mode-specific routines: which writer a mode dispatches to is part of what
   !! is being tested.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp, int64
   use mqc_json_output_types, only: json_output_data_t, OUTPUT_MODE_UNFRAGMENTED, &
                                    OUTPUT_MODE_MBE, OUTPUT_MODE_GMBE_PIE
   use mqc_json_writer, only: write_json_output
   use mqc_io_helpers, only: set_output_json_filename, get_output_json_filename, get_basename
   use json_module, only: json_file
   use mqc_program_limits, only: N_EFMO_TERMS
   use mqc_calculation_defaults, only: N_COUPLING_TERMS, COUPLING_FC, COUPLING_PSO
   use mqc_nmr_isotopes, only: reduced_to_hertz
   use mqc_result_types, only: STATE_SPIN_SINGLET, STATE_SPIN_TRIPLET, &
                               STATE_SPIN_UNRESTRICTED, STATE_SPIN_UNKNOWN, &
                               STATE_SPIN_SPIN_FLIP, energy_t, N_CORRELATION_PARTS
   implicit none
   private

   public :: collect_mqc_json_writer_tests

contains

   subroutine collect_mqc_json_writer_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("one_letter_deck_names_are_kept", test_basename), &
                  new_unittest("unfragmented_document_has_its_keys", test_unfragmented), &
                  new_unittest("gradient_and_hessian_norms_are_written", test_derivatives), &
                  new_unittest("dipole_is_written_with_its_magnitude", test_dipole), &
                  new_unittest("mbe_document_carries_its_levels", test_mbe), &
                  new_unittest("connected_pairs_are_flagged_noted_and_sorted_last", &
                               test_connected_pairs), &
                  new_unittest("mbe_correlation_split_is_written", test_correlation_split), &
                  new_unittest("unfragmented_correlation_split_is_written", &
                               test_unfragmented_correlation), &
                  new_unittest("pie_document_counts_nonzero_terms", test_pie), &
                  new_unittest("pie_atom_set_with_no_sentinel_stays_in_bounds", test_pie_full_set), &
                  new_unittest("a_fingerprint_is_written_when_there_is_one", test_fingerprint), &
                  new_unittest("excited_states_round_trip", test_excited_states), &
                  new_unittest("efmo_pair_map_round_trips_strongest_first", &
                               test_efmo_pairs), &
                  new_unittest("unrestricted_roots_carry_their_own_spin_word", &
                               test_unrestricted_spin), &
                  new_unittest("couplings_are_written_with_a_single_gradient_root", &
                               test_nac_with_one_root), &
                  new_unittest("spin_flip_states_carry_their_spin_square", &
                               test_spin_flip_states), &
                  new_unittest("polarizability_section_holds_the_tensor_and_its_invariants", &
                               test_polarizability_section), &
                  new_unittest("couplings_name_their_terms_and_add_up", test_coupling_terms), &
                  new_unittest("probe_shieldings_are_written_with_their_nics", &
                               test_probe_shieldings), &
                  new_unittest("field_gradients_carry_their_coupling_constants", &
                               test_field_gradient_section), &
                  new_unittest("efp_terms_and_fragment_gradients_are_written", &
                               test_efp_section), &
                  new_unittest("bond_matrices_say_whether_they_were_assembled", &
                               test_bond_matrices), &
                  new_unittest("correlating_orbitals_are_written_atom_by_atom", &
                               test_correlating_section) &
                  ]
   end subroutine collect_mqc_json_writer_tests

   subroutine test_basename(error)
      !! The stem other files are named after, down to a single letter
      type(error_type), allocatable, intent(out) :: error

      call set_output_json_filename("w.json")
      call check(error, trim(get_basename()), "w")
      if (allocated(error)) return
      call set_output_json_filename("some/where/wa.json")
      call check(error, trim(get_basename()), "wa")
   end subroutine test_basename

   subroutine test_nac_with_one_root(error)
      !! A coupling between roots `gradient_roots` did not all name is still written
      !!
      !! `gradient_differences` needs two differentiated roots; the couplings do
      !! not. With `gradient_roots: [1]` and `nac_pairs: [[1, 2]]` the section
      !! once returned before reaching them, so the coupling was computed and
      !! then left out of the file.
      type(error_type), allocatable, intent(out) :: error

      type(json_output_data_t) :: data
      type(json_file) :: json
      real(dp) :: value
      logical :: found

      data%output_mode = OUTPUT_MODE_UNFRAGMENTED
      data%total_energy = -77.86_dp
      data%has_energy = .true.
      data%mcscf_state_energies = [-77.92_dp, -77.81_dp, -77.70_dp]
      data%mcscf_state_spins = [0.0_dp, 0.0_dp, 0.0_dp]
      data%mcscf_state_weights = [1.0_dp/3.0_dp, 1.0_dp/3.0_dp, 1.0_dp/3.0_dp]
      data%mcscf_gradient_roots = [1]
      allocate (data%mcscf_state_gradients(3, 2, 1))
      data%mcscf_state_gradients = 0.01_dp
      data%mcscf_nac_pairs = reshape([1, 2], [2, 1])
      allocate (data%mcscf_nac_couplings(3, 2, 1), data%mcscf_nac_interstate(3, 2, 1))
      allocate (data%mcscf_nac_csf(3, 2, 1))
      data%mcscf_nac_couplings = 0.2_dp
      data%mcscf_nac_interstate = 0.022_dp
      data%mcscf_nac_csf = 0.001_dp
      data%mcscf_nac_energy_diff = [0.11_dp]
      data%has_mcscf_states = .true.

      call written_document(data, json, "jw_nac_one_root.json")

      call json%get("jw_nac_one_root.mcscf_states.nonadiabatic_couplings(1)."// &
                    "energy_difference_hartree", value, found)
      call check(error, found, "the coupling was computed but not written: "// &
                 "nonadiabatic_couplings is missing with one gradient root")
      if (allocated(error)) return
      call check(error, abs(value - 0.11_dp) < 1.0e-12_dp, &
                 "the energy difference came back changed")
      if (allocated(error)) return

      call json%get("jw_nac_one_root.mcscf_states.nonadiabatic_couplings(1).coupling(2)(3)", &
                    value, found)
      call check(error, found, "the coupling vector is missing")
      if (allocated(error)) return
      call check(error, abs(value - 0.2_dp) < 1.0e-12_dp, "the coupling came back changed")
      if (allocated(error)) return

      ! One differentiated root: there is no pair to difference.
      call json%info("jw_nac_one_root.mcscf_states.gradient_differences", found=found)
      call check(error,.not. found, "gradient_differences needs two roots and was written for one")
      if (allocated(error)) return

      call json%get("jw_nac_one_root.mcscf_states.states(1).gradient_norm", value, found)
      call check(error, found, "the requested root's own gradient is missing")
      if (allocated(error)) return
      call json%info("jw_nac_one_root.mcscf_states.states(2).gradient_norm", found=found)
      call check(error,.not. found, "a root gradient_roots did not name carries a gradient")
   end subroutine test_nac_with_one_root

   subroutine test_spin_flip_states(error)
      !! A spin-flip state is labelled by how it was made and carries `<S^2>`
      !!
      !! Its multiplicity is not known from its construction, so the label is
      !! "spin-flip" and the number that says what the state is travels beside
      !! it. A spectrum without the array -- every other route's -- must not
      !! gain the key.
      type(error_type), allocatable, intent(out) :: error

      type(json_output_data_t) :: data
      type(json_file) :: json
      character(len=:), allocatable :: label
      real(dp) :: value
      logical :: found

      data%output_mode = OUTPUT_MODE_UNFRAGMENTED
      data%total_energy = -38.4_dp
      data%has_energy = .true.
      data%excitation_energies = [0.006_dp, 0.084_dp]
      data%state_spin = [STATE_SPIN_SPIN_FLIP, STATE_SPIN_SPIN_FLIP]
      data%excited_method = "sf-tda"
      data%excited_spin = "spin-flip"
      data%has_excited_states = .true.

      call written_document(data, json, "jw_sf_no_s2.json")
      call json%info("jw_sf_no_s2.excited_states.states(1).spin_square", found=found)
      call check(error,.not. found, "spin_square was written with no <S^2> computed")
      if (allocated(error)) return
      call json%destroy()

      data%excited_spin_square = [2.048_dp, 0.0195_dp]
      call written_document(data, json, "jw_sf.json")
      call json%get("jw_sf.excited_states.states(2).spin_square", value, found)
      call check(error, found, "<S^2> of a spin-flip state was not written")
      if (allocated(error)) return
      call check(error, abs(value - 0.0195_dp) < 1.0e-12_dp, &
                 "<S^2> came back changed, or against the wrong state")
      if (allocated(error)) return
      call json%get("jw_sf.excited_states.states(1).spin", label, found)
      call check(error, found, "a spin-flip state has no spin label")
      if (allocated(error)) return
      call check(error, label == "spin-flip", &
                 "a spin-flip state is labelled '"//label//"'")
   end subroutine test_spin_flip_states

   subroutine test_polarizability_section(error)
      !! The `polarizability` section is the tensor as stored, with the two
      !! invariants computed from it, and is absent when nothing was computed
      !!
      !! The tensor is given a different number in every element so a
      !! transposed row or a swapped index shows, and an off-diagonal pair
      !! that is not symmetric so the anisotropy is seen to take their mean.
      !! The expected invariants are worked by hand from those nine numbers:
      !! trace 12, so isotropic 4; diagonal differences -2, -2, 4, so
      !! (4 + 4 + 16)/2 = 12; mean off-diagonals 0.5, 0.2, 0.1, whose squares
      !! sum to 0.30, times 3 is 0.90; anisotropy sqrt(12.90).
      type(error_type), allocatable, intent(out) :: error

      type(json_output_data_t) :: data
      type(json_file) :: json
      real(dp) :: value
      logical :: found

      data%output_mode = OUTPUT_MODE_UNFRAGMENTED
      data%total_energy = -76.0_dp
      data%has_energy = .true.

      call written_document(data, json, "jw_no_polarizability.json")
      call json%info("jw_no_polarizability.polarizability", found=found)
      call check(error,.not. found, "a polarizability section was written with no tensor")
      if (allocated(error)) return
      call json%destroy()

      data%polarizability = reshape([2.0_dp, 0.4_dp, 0.15_dp, &
                                     0.6_dp, 4.0_dp, 0.25_dp, &
                                     0.05_dp, 0.15_dp, 6.0_dp], [3, 3])
      data%has_polarizability = .true.
      call written_document(data, json, "jw_polarizability.json")

      ! Row 1, column 2 of the tensor is element (1, 2) as stored: 0.6.
      call json%get("jw_polarizability.polarizability.tensor_bohr3(1)(2)", value, found)
      call check(error, found, "the tensor is missing from the polarizability section")
      if (allocated(error)) return
      call check(error, abs(value - 0.6_dp) < 1.0e-12_dp, &
                 "the tensor was written transposed or re-indexed")
      if (allocated(error)) return
      call json%get("jw_polarizability.polarizability.tensor_bohr3(3)(2)", value, found)
      call check(error, found .and. abs(value - 0.25_dp) < 1.0e-12_dp, &
                 "element (3, 2) of the tensor came back changed")
      if (allocated(error)) return

      call json%get("jw_polarizability.polarizability.isotropic_bohr3", value, found)
      call check(error, found .and. abs(value - 4.0_dp) < 1.0e-12_dp, &
                 "the isotropic polarizability is not a third of the trace")
      if (allocated(error)) return
      call json%get("jw_polarizability.polarizability.anisotropy_bohr3", value, found)
      call check(error, found .and. abs(value - sqrt(12.9_dp)) < 1.0e-12_dp, &
                 "the anisotropy is not the one the tensor's elements give")
   end subroutine test_polarizability_section

   subroutine test_efp_section(error)
      !! The `efp` section: five terms and a total by name, and a gradient per
      !! fragment when there is one
      !!
      !! Every number is different, so a mislabelled term, two vectors exchanged
      !! or a transposed array shows.
      type(error_type), allocatable, intent(out) :: error

      type(json_output_data_t) :: data
      type(json_file) :: json
      character(len=*), parameter :: TERMS(6) = [character(len=18) :: "electrostatics", &
                                                                                   "polarization", "exchange_repulsion", &
                                                                                 "dispersion", "charge_transfer", "total"]
      character(len=*), parameter :: VECTORS(3) = [character(len=22) :: "translational_gradient", &
                                                                                 "rotational_gradient", "reference_point"]
      character(len=80) :: path
      real(dp) :: value
      integer :: i, k, v, x
      logical :: found

      data%output_mode = OUTPUT_MODE_UNFRAGMENTED
      data%total_energy = -0.6_dp
      data%has_energy = .true.
      data%efp_terms = [(-0.1_dp*i, i=1, 6)]
      call written_document(data, json, "jw_efp_energy.json")
      do i = 1, size(TERMS)
         call json%get("jw_efp_energy.efp."//trim(TERMS(i)), value, found)
         call check(error, found .and. abs(value + 0.1_dp*i) < 1.0e-12_dp, &
                    "an EFP term is missing or under another's name: "//trim(TERMS(i)))
         if (allocated(error)) return
      end do
      call json%info("jw_efp_energy.efp.fragments", found=found)
      call check(error,.not. found, "fragment gradients were written with none computed")
      if (allocated(error)) return
      call json%destroy()

      ! 100 for the vector, 10 for the fragment, 1 for the axis.
      allocate (data%efp_gradient%translational(3, 2), data%efp_gradient%rotational(3, 2), &
                data%efp_gradient%reference(3, 2))
      do k = 1, 2
         do x = 1, 3
            data%efp_gradient%translational(x, k) = 100.0_dp + 10.0_dp*k + x
            data%efp_gradient%rotational(x, k) = 200.0_dp + 10.0_dp*k + x
            data%efp_gradient%reference(x, k) = 300.0_dp + 10.0_dp*k + x
         end do
      end do
      call written_document(data, json, "jw_efp_gradient.json")
      do v = 1, 3
         do k = 1, 2
            do x = 1, 3
               write (path, "(A,I0,A,I0,A)") "jw_efp_gradient.efp.fragments(", k, &
                  ")."//trim(VECTORS(v))//"(", x, ")"
               call json%get(trim(path), value, found)
               call check(error, found .and. &
                          abs(value - (100.0_dp*v + 10.0_dp*k + x)) < 1.0e-10_dp, &
                          "missing or not what was put there: "//trim(path))
               if (allocated(error)) return
            end do
         end do
      end do
   end subroutine test_efp_section

   subroutine test_bond_matrices(error)
      !! The quasi-atomic bond index is written whole, as stored, beside the
      !! kinetic bond order when there is one, and both bond-order sections say
      !! the expansion order only when they were assembled
      !!
      !! The matrix is not symmetric here, so a transposed write shows.
      type(error_type), allocatable, intent(out) :: error

      type(json_output_data_t) :: data
      type(json_file) :: json
      real(dp) :: value
      integer :: level
      logical :: found

      data%output_mode = OUTPUT_MODE_UNFRAGMENTED
      data%total_energy = -76.0_dp
      data%has_energy = .true.

      call written_document(data, json, "jw_no_bond_index.json")
      call json%info("jw_no_bond_index.quao_bond_index", found=found)
      call check(error,.not. found, "a bond-index section was written with no matrix")
      if (allocated(error)) return
      call json%destroy()

      data%quao_bond_index = reshape([0.0_dp, 0.93_dp, 0.02_dp, &
                                      0.91_dp, 0.0_dp, 0.04_dp, &
                                      0.03_dp, 0.05_dp, 0.0_dp], [3, 3])
      data%quao_kinetic_bond_order = -10.0_dp*data%quao_bond_index
      data%bond_orders = data%quao_bond_index
      data%bond_order_valences = sum(data%bond_orders, dim=2)
      data%bond_order_scheme = "mayer"
      data%has_bond_orders = .true.
      call written_document(data, json, "jw_bond_index.json")

      ! Row 1, column 2 as stored: 0.91
      call json%get("jw_bond_index.quao_bond_index.matrix(1)(2)", value, found)
      call check(error, found .and. abs(value - 0.91_dp) < 1.0e-12_dp, &
                 "the bond index was written transposed or not at all")
      if (allocated(error)) return
      call json%get("jw_bond_index.quao_bond_index.kinetic_bond_order_kcal_mol(1)(2)", value, found)
      call check(error, found .and. abs(value + 9.1_dp) < 1.0e-12_dp, &
                 "the kinetic bond order is missing beside the index")
      if (allocated(error)) return
      call json%info("jw_bond_index.quao_bond_index.mbe_level", found=found)
      call check(error,.not. found, "one calculation's bond index claims an expansion order")
      if (allocated(error)) return
      call json%info("jw_bond_index.bond_orders.mbe_level", found=found)
      call check(error,.not. found, "one calculation's bond orders claim an expansion order")
      if (allocated(error)) return
      call json%destroy()

      ! Assembled: the order is said, and the kinetic bond order is not expanded
      deallocate (data%quao_kinetic_bond_order)
      data%quao_mbe_level = 3
      data%bond_orders_mbe_level = 3
      call written_document(data, json, "jw_bond_index_mbe.json")
      call json%get("jw_bond_index_mbe.quao_bond_index.mbe_level", level, found)
      call check(error, found .and. level == 3, "the assembled bond index does not say its order")
      if (allocated(error)) return
      call json%get("jw_bond_index_mbe.bond_orders.mbe_level", level, found)
      call check(error, found .and. level == 3, "the assembled bond orders do not say their order")
      if (allocated(error)) return
      call json%info("jw_bond_index_mbe.quao_bond_index.kinetic_bond_order_kcal_mol", found=found)
      call check(error,.not. found, "a kinetic bond order was written for an assembled run")
   end subroutine test_bond_matrices

   subroutine test_correlating_section(error)
      !! `bonding_correlating` holds what the report prints, and only when it was built
      !!
      !! Water as a correlated set sees it: nine correlating orbitals on the
      !! oxygen, and two hydrogens the set has no correlating shells for. The
      !! hydrogens are written, with no orbitals, so the atom list is as long
      !! as the molecule and an index means an atom.
      type(error_type), allocatable, intent(out) :: error

      type(json_output_data_t) :: data
      type(json_file) :: json
      character(len=:), allocatable :: name
      real(dp) :: value
      integer :: count, n_atoms
      logical :: found, flag

      data%output_mode = OUTPUT_MODE_UNFRAGMENTED
      data%total_energy = -76.0_dp
      data%has_energy = .true.

      call written_document(data, json, "jw_no_correlating.json")
      call json%info("jw_no_correlating.bonding_correlating", found=found)
      call check(error,.not. found, "a correlating section was written with nothing built")
      if (allocated(error)) return
      call json%destroy()

      data%quao_correlating%available = .true.
      data%quao_correlating%correlating_basis = "caambs-correlating"
      data%quao_correlating%n_orbitals = [9, 0, 0]
      data%quao_correlating%atom_electrons = [0.068_dp, 0.0_dp, 0.0_dp]
      data%quao_correlating%weakest_overlap = [0.47_dp, 0.0_dp, 0.0_dp]
      data%quao_correlating%has_shells = [.true., .false., .false.]
      data%quao_correlating%density_electrons = 10.0_dp
      data%quao_correlating%quasi_atomic_electrons = 9.92_dp
      data%quao_correlating%correlating_electrons = 0.068_dp
      data%quao_correlating%remainder = 0.012_dp
      call written_document(data, json, "jw_correlating.json")

      call json%get("jw_correlating.bonding_correlating.correlating_basis", name, found)
      call check(error, found, "the correlating basis is not named")
      if (allocated(error)) return
      call check(error, name, "caambs-correlating")
      if (allocated(error)) return
      call json%get("jw_correlating.bonding_correlating.electrons", value, found)
      call check(error, found .and. abs(value - 10.0_dp) < 1.0e-12_dp, &
                 "the trace of the density analysed is missing")
      if (allocated(error)) return
      call json%get("jw_correlating.bonding_correlating.quasi_atomic_electrons", value, found)
      call check(error, found .and. abs(value - 9.92_dp) < 1.0e-12_dp, &
                 "the electrons in the quasi-atomic orbitals are missing")
      if (allocated(error)) return
      call json%get("jw_correlating.bonding_correlating.correlating_electrons", value, found)
      call check(error, found .and. abs(value - 0.068_dp) < 1.0e-12_dp, &
                 "the electrons in the correlating orbitals are missing")
      if (allocated(error)) return
      call json%get("jw_correlating.bonding_correlating.remainder", value, found)
      call check(error, found .and. abs(value - 0.012_dp) < 1.0e-12_dp, &
                 "the electrons in neither are missing")
      if (allocated(error)) return

      call json%info("jw_correlating.bonding_correlating.atoms", found=found, &
                     n_children=n_atoms)
      call check(error, found .and. n_atoms == 3, &
                 "every atom should have an entry, with or without orbitals")
      if (allocated(error)) return
      ! 0-based in the file, as an atom is everywhere else in it.
      call json%get("jw_correlating.bonding_correlating.atoms(1).index", count, found)
      call check(error, found .and. count == 0, "atom indices should start at zero")
      if (allocated(error)) return
      call json%get("jw_correlating.bonding_correlating.atoms(1).orbitals", count, found)
      call check(error, found .and. count == 9, "the oxygen's orbital count is wrong")
      if (allocated(error)) return
      call json%get("jw_correlating.bonding_correlating.atoms(1).electrons", value, found)
      call check(error, found .and. abs(value - 0.068_dp) < 1.0e-12_dp, &
                 "the oxygen's electrons are wrong")
      if (allocated(error)) return
      call json%get("jw_correlating.bonding_correlating.atoms(1).weakest_overlap", value, found)
      call check(error, found .and. abs(value - 0.47_dp) < 1.0e-12_dp, &
                 "the oxygen's weakest overlap is wrong")
      if (allocated(error)) return
      call json%get("jw_correlating.bonding_correlating.atoms(3).has_shells", flag, found)
      call check(error, found .and. .not. flag, &
                 "a hydrogen should be marked as having no correlating shells")
      if (allocated(error)) return
      call json%get("jw_correlating.bonding_correlating.atoms(3).orbitals", count, found)
      call check(error, found .and. count == 0, "a hydrogen should hold no orbitals")
      call json%destroy()
   end subroutine test_correlating_section

   subroutine written_document(data, json, path)
      !! Write `data` and open what came out, under a name of this test's own.
      type(json_output_data_t), intent(inout) :: data
      type(json_file), intent(out) :: json
      character(len=*), intent(in) :: path

      call set_output_json_filename(path)
      call write_json_output(data)
      call json%initialize()
      call json%load_file(trim(get_output_json_filename()))
   end subroutine written_document

   subroutine test_field_gradient_section(error)
      !! A field gradient's entry: principal values, asymmetry, and the constant
      !!
      !! Nitrogen has a quadrupolar isotope and carbon none, so the first
      !! entry carries `isotope`, its moment and the coupling constant and
      !! the second carries none of the three: a constant of zero would read
      !! as a measurement. The constant is the largest principal value times
      !! the moment, 234.9647 MHz for an atomic unit and a barn.
      type(error_type), allocatable, intent(out) :: error

      type(json_output_data_t) :: data
      type(json_file) :: json
      character(len=:), allocatable :: name
      real(dp) :: value
      logical :: found

      data%output_mode = OUTPUT_MODE_UNFRAGMENTED
      data%total_energy = -1.1_dp
      data%has_energy = .true.
      data%atomic_numbers = [7, 6]
      allocate (data%electric_field_gradient(3, 3, 2))
      data%electric_field_gradient = 0.0_dp
      data%electric_field_gradient(1, 1, 1) = 0.2_dp
      data%electric_field_gradient(2, 2, 1) = 0.8_dp
      data%electric_field_gradient(3, 3, 1) = -1.0_dp
      data%electric_field_gradient(1, 1, 2) = -0.5_dp
      data%electric_field_gradient(2, 2, 2) = 0.25_dp
      data%electric_field_gradient(3, 3, 2) = 0.25_dp

      call written_document(data, json, "jw_field_gradient.json")
      call json%get("jw_field_gradient.electric_field_gradient.atoms(1).isotope", name, found)
      call check(error, found .and. name == "14N", "nitrogen's constant is not quoted for 14N")
      if (allocated(error)) return
      call json%get("jw_field_gradient.electric_field_gradient.atoms(1).principal(3)", &
                    value, found)
      call check(error, found .and. abs(value + 1.0_dp) < 1.0e-12_dp, &
                 "the largest principal value is not written last")
      if (allocated(error)) return
      call json%get("jw_field_gradient.electric_field_gradient.atoms(1).asymmetry", value, found)
      call check(error, found .and. abs(value - 0.6_dp) < 1.0e-12_dp, &
                 "the asymmetry of (0.2, 0.8, -1) is not 0.6")
      if (allocated(error)) return
      call json%get("jw_field_gradient.electric_field_gradient.atoms(1)."// &
                    "quadrupole_coupling_mhz", value, found)
      call check(error, found .and. abs(value + 234.9647_dp*0.02044_dp) < 1.0e-4_dp, &
                 "nitrogen's constant is not Vzz times its moment, in MHz")
      if (allocated(error)) return
      call json%get("jw_field_gradient.electric_field_gradient.atoms(1).tensor(2)(2)", &
                    value, found)
      call check(error, found .and. abs(value - 0.8_dp) < 1.0e-12_dp, &
                 "the tensor is not written row by row")
      if (allocated(error)) return
      call json%get("jw_field_gradient.electric_field_gradient.atoms(2).principal(3)", &
                    value, found)
      call check(error, found .and. abs(value + 0.5_dp) < 1.0e-12_dp, &
                 "carbon's principal values were not written")
      if (allocated(error)) return
      call json%info("jw_field_gradient.electric_field_gradient.atoms(2).isotope", found=found)
      call check(error,.not. found, "carbon was given a quadrupolar isotope")
      if (allocated(error)) return
      call json%info("jw_field_gradient.electric_field_gradient.atoms(2)."// &
                     "quadrupole_coupling_mhz", found=found)
      call check(error,.not. found, "carbon was given a coupling constant")
      call json%destroy()
   end subroutine test_field_gradient_section

   subroutine test_probe_shieldings(error)
      !! A probe's entry: where it is, its tensor, and the shift read from it
      !!
      !! The position goes out in ångström though it is held in Bohr, `nics`
      !! is the negative of the isotropic shielding and `nics_zz` of the
      !! component along z. Without probes the section has no `probes`.
      type(error_type), allocatable, intent(out) :: error

      type(json_output_data_t) :: data
      type(json_file) :: json
      real(dp) :: value
      real(dp), parameter :: BOHR_PER_ANGSTROM = 1.8897261254578281_dp
      logical :: found

      data%output_mode = OUTPUT_MODE_UNFRAGMENTED
      data%total_energy = -1.1_dp
      data%has_energy = .true.
      data%atomic_numbers = [1]
      allocate (data%nmr_shielding(3, 3, 1))
      data%nmr_shielding = 0.0_dp
      data%nmr_shielding(1, 1, 1) = 30.0_dp
      data%nmr_shielding(2, 2, 1) = 30.0_dp
      data%nmr_shielding(3, 3, 1) = 30.0_dp

      call written_document(data, json, "jw_no_probes.json")
      call json%info("jw_no_probes.nmr_shielding.atoms", found=found)
      call check(error, found, "the atoms' shieldings were not written")
      if (allocated(error)) return
      call json%info("jw_no_probes.nmr_shielding.probes", found=found)
      call check(error,.not. found, "probes were written when none were asked for")
      if (allocated(error)) return
      call json%destroy()

      allocate (data%nmr_probes(3, 2), data%nmr_probe_shielding(3, 3, 2))
      data%nmr_probes(:, 1) = [0.0_dp, 0.0_dp, 0.0_dp]
      data%nmr_probes(:, 2) = [0.0_dp, 0.0_dp, 1.0_dp*BOHR_PER_ANGSTROM]
      data%nmr_probe_shielding = 0.0_dp
      data%nmr_probe_shielding(1, 1, 2) = 3.0_dp
      data%nmr_probe_shielding(2, 2, 2) = 6.0_dp
      data%nmr_probe_shielding(3, 3, 2) = 21.0_dp
      data%nmr_probe_shielding(1, 3, 2) = 0.5_dp

      call written_document(data, json, "jw_probes.json")
      call json%get("jw_probes.nmr_shielding.probes(2).position_angstrom(3)", value, found)
      call check(error, found .and. abs(value - 1.0_dp) < 1.0e-9_dp, &
                 "a probe's position is not written in angstrom")
      if (allocated(error)) return
      call json%get("jw_probes.nmr_shielding.probes(2).isotropic", value, found)
      call check(error, found .and. abs(value - 10.0_dp) < 1.0e-12_dp, &
                 "a probe's isotropic shielding is not a third of the trace")
      if (allocated(error)) return
      call json%get("jw_probes.nmr_shielding.probes(2).nics", value, found)
      call check(error, found .and. abs(value + 10.0_dp) < 1.0e-12_dp, &
                 "nics is not the negative of the isotropic shielding")
      if (allocated(error)) return
      call json%get("jw_probes.nmr_shielding.probes(2).nics_zz", value, found)
      call check(error, found .and. abs(value + 21.0_dp) < 1.0e-12_dp, &
                 "nics_zz is not the negative of the zz component")
      if (allocated(error)) return
      call json%get("jw_probes.nmr_shielding.probes(2).tensor(1)(3)", value, found)
      call check(error, found .and. abs(value - 0.5_dp) < 1.0e-12_dp, &
                 "a probe's tensor is not written row by row")
      if (allocated(error)) return
      call json%get("jw_probes.nmr_shielding.probes(1).probe", value, found)
      call check(error, found .and. abs(value - 1.0_dp) < 1.0e-12_dp, &
                 "probes are not numbered from one")
      call json%destroy()
   end subroutine test_probe_shieldings

   subroutine test_coupling_terms(error)
      !! A coupling section says which terms it is the sum of, and holds each
      !!
      !! Two terms computed out of four: `terms` lists those two, in the order
      !! of `COUPLING_*`, and `contributions` has a matrix for each and none
      !! for the others. A backend with the contact term alone leaves the term
      !! array unallocated, and the section then says so in one word and has
      !! no `contributions`: the total is that term.
      type(error_type), allocatable, intent(out) :: error

      type(json_output_data_t) :: data
      type(json_file) :: json
      character(len=:), allocatable :: name
      real(dp) :: total, part
      real(dp), parameter :: G_H = 5.5856946893_dp
      logical :: found

      data%output_mode = OUTPUT_MODE_UNFRAGMENTED
      data%total_energy = -1.1_dp
      data%has_energy = .true.
      data%atomic_numbers = [1, 1]
      allocate (data%spin_spin_terms(2, 2, N_COUPLING_TERMS))
      data%spin_spin_terms = 0.0_dp
      data%spin_spin_terms(1, 2, COUPLING_FC) = 3.0e-9_dp
      data%spin_spin_terms(2, 1, COUPLING_FC) = 3.0e-9_dp
      data%spin_spin_terms(1, 2, COUPLING_PSO) = -1.0e-9_dp
      data%spin_spin_terms(2, 1, COUPLING_PSO) = -1.0e-9_dp
      data%spin_spin_has(COUPLING_FC) = .true.
      data%spin_spin_has(COUPLING_PSO) = .true.
      data%spin_spin_coupling = sum(data%spin_spin_terms, dim=3)

      call written_document(data, json, "jw_coupling_terms.json")
      call json%get("jw_coupling_terms.spin_spin_coupling.terms(1)", name, found)
      call check(error, found .and. name == "fermi_contact", "the first term is not named")
      if (allocated(error)) return
      call json%get("jw_coupling_terms.spin_spin_coupling.terms(2)", name, found)
      call check(error, found .and. name == "paramagnetic_spin_orbit", &
                 "the second term computed is not the second named")
      if (allocated(error)) return
      call json%get("jw_coupling_terms.spin_spin_coupling.terms(3)", name, found)
      call check(error,.not. found, "a term that was not computed is named")
      if (allocated(error)) return

      call json%get("jw_coupling_terms.spin_spin_coupling.j_hz(1)(2)", total, found)
      call check(error, found .and. abs(total - reduced_to_hertz(2.0e-9_dp, G_H, G_H)) &
                 < 1.0e-10_dp, "the total is not the sum of the terms, in hertz")
      if (allocated(error)) return
      call json%get("jw_coupling_terms.spin_spin_coupling.contributions."// &
                    "paramagnetic_spin_orbit.j_hz(2)(1)", part, found)
      call check(error, found .and. abs(part - reduced_to_hertz(-1.0e-9_dp, G_H, G_H)) &
                 < 1.0e-10_dp, "a term's own matrix is missing or wrong")
      if (allocated(error)) return
      call json%get("jw_coupling_terms.spin_spin_coupling.contributions."// &
                    "fermi_contact.reduced_1e19_T2_per_J(1)(2)", part, found)
      call check(error, found .and. part > 0.0_dp, "a term's reduced coupling is missing")
      if (allocated(error)) return
      call json%info("jw_coupling_terms.spin_spin_coupling.contributions.spin_dipole", &
                     found=found)
      call check(error,.not. found, "a term that was not computed has a matrix")
      if (allocated(error)) return
      call json%destroy()

      deallocate (data%spin_spin_terms)
      data%spin_spin_has = .false.
      call written_document(data, json, "jw_coupling_contact.json")
      call json%get("jw_coupling_contact.spin_spin_coupling.terms(1)", name, found)
      call check(error, found .and. name == "fermi_contact", "a contact-only section "// &
                 "does not say it is the contact term")
      if (allocated(error)) return
      call json%info("jw_coupling_contact.spin_spin_coupling.terms(2)", found=found)
      call check(error,.not. found, "a contact-only section names a second term")
      if (allocated(error)) return
      call json%info("jw_coupling_contact.spin_spin_coupling.contributions", found=found)
      call check(error,.not. found, "a contact-only section has contributions")
      call json%destroy()
   end subroutine test_coupling_terms

   subroutine test_unfragmented(error)
      type(error_type), allocatable, intent(out) :: error

      type(json_output_data_t) :: data
      type(json_file) :: json
      real(dp) :: energy, gap
      logical :: found

      data%output_mode = OUTPUT_MODE_UNFRAGMENTED
      data%total_energy = -76.026760737428_dp
      data%has_energy = .true.
      data%has_orbitals = .true.
      data%homo = -0.4919_dp
      data%lumo = 0.1857_dp

      call written_document(data, json, "jw_unfragmented.json")

      call json%get("jw_unfragmented.total_energy", energy, found)
      call check(error, found, "total_energy is missing from the document")
      if (allocated(error)) return
      call check(error, abs(energy - data%total_energy) < 1.0e-12_dp, &
                 "total_energy came back changed")
      if (allocated(error)) return

      ! The gap is written in eV while the orbitals are in Hartree, and the
      ! conversion is the writer's own -- a consumer reading it as Hartree gets
      ! a number 27 times too large and no complaint.
      call json%get("jw_unfragmented.homo_lumo_gap_ev", gap, found)
      call check(error, found, "homo_lumo_gap_ev is missing")
      if (allocated(error)) return
      call check(error, abs(gap - (data%lumo - data%homo)*27.211386245988_dp) < 1.0e-6_dp, &
                 "the gap is not the orbital difference in eV")
      if (allocated(error)) return

      call json%destroy()
      call data%destroy()
   end subroutine test_unfragmented

   subroutine test_derivatives(error)
      type(error_type), allocatable, intent(out) :: error

      type(json_output_data_t) :: data
      type(json_file) :: json
      real(dp) :: norm
      logical :: found

      data%output_mode = OUTPUT_MODE_UNFRAGMENTED
      data%total_energy = -1.0_dp
      data%has_energy = .true.

      ! A gradient whose norm is exactly 5: 3-4-0 on one atom, nothing on the
      ! other, so a wrong reduction shows up as a round number that is wrong.
      allocate (data%gradient(3, 2))
      data%gradient = 0.0_dp
      data%gradient(1, 1) = 3.0_dp
      data%gradient(2, 1) = 4.0_dp
      data%has_gradient = .true.

      allocate (data%hessian(2, 2))
      data%hessian = 0.0_dp
      data%hessian(1, 1) = 3.0_dp
      data%hessian(2, 2) = 4.0_dp
      data%has_hessian = .true.

      call written_document(data, json, "jw_derivatives.json")

      call json%get("jw_derivatives.gradient_norm", norm, found)
      call check(error, found, "gradient_norm is missing")
      if (allocated(error)) return
      call check(error, abs(norm - 5.0_dp) < 1.0e-12_dp, "the gradient norm is wrong")
      if (allocated(error)) return

      call json%get("jw_derivatives.hessian_frobenius_norm", norm, found)
      call check(error, found, "hessian_frobenius_norm is missing")
      if (allocated(error)) return
      call check(error, abs(norm - 5.0_dp) < 1.0e-12_dp, "the Hessian norm is wrong")
      if (allocated(error)) return

      call json%destroy()
      call data%destroy()
   end subroutine test_derivatives

   subroutine test_dipole(error)
      type(error_type), allocatable, intent(out) :: error

      type(json_output_data_t) :: data
      type(json_file) :: json
      real(dp) :: x, magnitude
      logical :: found

      data%output_mode = OUTPUT_MODE_UNFRAGMENTED
      data%total_energy = -1.0_dp
      data%has_energy = .true.
      allocate (data%dipole(3))
      data%dipole = [0.0_dp, 3.0_dp, 4.0_dp]
      data%has_dipole = .true.

      call written_document(data, json, "jw_dipole.json")

      call json%get("jw_dipole.dipole.x", x, found)
      call check(error, found, "the dipole object is missing")
      if (allocated(error)) return
      call check(error, abs(x) < 1.0e-12_dp, "the dipole components are permuted")
      if (allocated(error)) return

      ! Stored in atomic units and reported in Debye. The factor is the writer's
      ! and a consumer cannot tell from the number which one it got.
      call json%get("jw_dipole.dipole.magnitude_debye", magnitude, found)
      call check(error, found, "the dipole magnitude is missing")
      if (allocated(error)) return
      call check(error, abs(magnitude - 5.0_dp*2.541746_dp) < 1.0e-5_dp, &
                 "the dipole magnitude is not the norm converted to Debye")
      if (allocated(error)) return

      call json%destroy()
      call data%destroy()
   end subroutine test_dipole

   subroutine test_mbe(error)
      type(error_type), allocatable, intent(out) :: error

      type(json_output_data_t) :: data
      type(json_file) :: json
      real(dp) :: total, monomer_sum
      integer :: count
      logical :: found

      ! Two monomers and the dimer they form: the smallest expansion that has
      ! more than one level to lay out.
      data%output_mode = OUTPUT_MODE_MBE
      data%total_energy = -152.0_dp
      data%has_energy = .true.
      data%fragment_count = 3_int64
      data%max_level = 2
      data%fragment_breakdown = "none"   ! no CSV beside the document here
      allocate (data%polymers(3, 2))
      data%polymers = 0
      data%polymers(1, 1) = 1
      data%polymers(2, 1) = 2
      data%polymers(3, 1) = 1
      data%polymers(3, 2) = 2
      allocate (data%fragment_energies(3))
      data%fragment_energies = [-76.0_dp, -76.0_dp, -152.001_dp]
      allocate (data%delta_energies(3))
      data%delta_energies = [0.0_dp, 0.0_dp, -0.001_dp]
      allocate (data%fragment_distances(3))
      data%fragment_distances = [0.0_dp, 0.0_dp, 2.9_dp]
      allocate (data%sum_by_level(2))
      data%sum_by_level = [-152.0_dp, -0.001_dp]

      call written_document(data, json, "jw_mbe.json")

      call json%get("jw_mbe.total_energy", total, found)
      call check(error, found, "total_energy is missing from an MBE document")
      if (allocated(error)) return

      ! The levels array is what a consumer walks, and the monomer level must
      ! carry the count it was given rather than the fragment total.
      call json%get("jw_mbe.levels(1).count", count, found)
      call check(error, found, "the levels array is missing")
      if (allocated(error)) return
      call check(error, count == 2, "the monomer level does not hold two fragments")
      if (allocated(error)) return

      call json%get("jw_mbe.levels(1).total_energy", monomer_sum, found)
      call check(error, found, "a level carries no total")
      if (allocated(error)) return
      call check(error, abs(monomer_sum + 152.0_dp) < 1.0e-9_dp, &
                 "the monomer level total is not the sum it was given")
      if (allocated(error)) return

      call json%destroy()
      call data%destroy()
   end subroutine test_mbe

   subroutine test_connected_pairs(error)
      !! A peptide-shaped table: the bonded pair is flagged, noted, and last
      !!
      !! Three monomers in a chain, as a backbone fragmented by residue is.
      !! Pairs 1-2 and 2-3 are joined by a bond the partition cut; 1-3 is a
      !! genuine through-space interaction. The joined rows carry the energy of
      !! re-forming a bond and are three orders of magnitude larger, so sorting
      !! by strength alone would put the two rows a reader must not trust at
      !! the top of the table. They go last instead, and the real interaction
      !! leads.
      type(error_type), allocatable, intent(out) :: error

      type(json_output_data_t) :: data
      type(json_file) :: json
      real(dp) :: value
      character(len=:), allocatable :: text
      logical :: found, flag

      data%output_mode = OUTPUT_MODE_MBE
      data%total_energy = -100.0_dp
      data%has_energy = .true.
      data%fragment_count = 6_int64
      data%max_level = 2
      data%fragment_breakdown = "json"
      allocate (data%polymers(6, 2))
      data%polymers = 0
      data%polymers(1, 1) = 1
      data%polymers(2, 1) = 2
      data%polymers(3, 1) = 3
      data%polymers(4, :) = [1, 2]
      data%polymers(5, :) = [2, 3]
      data%polymers(6, :) = [1, 3]
      allocate (data%fragment_energies(6), source=-30.0_dp)
      allocate (data%delta_energies(6))
      ! The two bonded pairs dwarf the real one, which is the whole problem.
      data%delta_energies = [0.0_dp, 0.0_dp, 0.0_dp, -0.42_dp, -0.31_dp, -0.0007_dp]
      allocate (data%fragment_connected(6))
      data%fragment_connected = [.false., .false., .false., .true., .true., .false.]
      allocate (data%sum_by_level(2))
      data%sum_by_level = [-90.0_dp, -0.7307_dp]

      call written_document(data, json, "jw_connected.json")

      ! The note is written once, above the levels, so a reader who never opens
      ! a per-row key still meets it.
      call json%get("jw_connected.connected_pair_note", text, found)
      call check(error, found, "the connected-pair note is missing")
      if (allocated(error)) return
      call check(error, index(text, "not an interaction energy") > 0, &
                 "the note does not say the plain thing it exists to say")
      if (allocated(error)) return

      ! Strongest *real* interaction first: the 1-3 pair, smallest in
      ! magnitude, leads because the two larger rows are bonded.
      call json%get("jw_connected.levels(2).fragments(1).delta_energy", value, found)
      call check(error, found, "the first dimer object is missing")
      if (allocated(error)) return
      call check(error, value, -0.0007_dp, thr=1.0e-12_dp, &
                 message="a bonded pair led the table by magnitude")
      if (allocated(error)) return

      call json%get("jw_connected.levels(2).fragments(1).connected", flag, found)
      call check(error, found, "the connected flag is missing from a dimer")
      if (allocated(error)) return
      call check(error,.not. flag, "the through-space pair was marked connected")
      if (allocated(error)) return

      ! And the bonded rows follow, still strongest first among themselves.
      call json%get("jw_connected.levels(2).fragments(2).delta_energy", value, found)
      call check(error, found, "the second dimer object is missing")
      if (allocated(error)) return
      call check(error, value, -0.42_dp, thr=1.0e-12_dp, &
                 message="the bonded rows are not ordered among themselves")
      if (allocated(error)) return

      call json%get("jw_connected.levels(2).fragments(2).connected", flag, found)
      call check(error, found, "the connected flag is missing from the bonded row")
      if (allocated(error)) return
      call check(error, flag, "a bonded pair was not flagged")
      if (allocated(error)) return

      ! A monomer has no such question, so it carries no such key.
      call json%get("jw_connected.levels(1).fragments(1).connected", flag, found)
      call check(error,.not. found, "a monomer carried a connected flag")
   end subroutine test_connected_pairs

   subroutine test_correlation_split(error)
      !! A correlated expansion writes its SCF and correlation parts beside
      !! every total, and the two add up to it
      !!
      !! Two monomers and their pair. Only the correlation numbers are given;
      !! the SCF ones are written as the difference, so a sign slip there would
      !! show as a pair that no longer sums to the total.
      type(error_type), allocatable, intent(out) :: error

      type(json_output_data_t) :: data
      type(json_file) :: json
      real(dp) :: value, scf, correlation
      logical :: found

      data%output_mode = OUTPUT_MODE_MBE
      data%total_energy = -152.5_dp
      data%has_energy = .true.
      data%fragment_count = 3_int64
      data%max_level = 2
      data%fragment_breakdown = "json"
      allocate (data%polymers(3, 2))
      data%polymers = 0
      data%polymers(1, 1) = 1
      data%polymers(2, 1) = 2
      data%polymers(3, :) = [1, 2]
      allocate (data%fragment_energies(3))
      data%fragment_energies = [-76.24_dp, -76.25_dp, -152.5_dp]
      allocate (data%delta_energies(3))
      data%delta_energies = [-76.24_dp, -76.25_dp, -0.01_dp]
      allocate (data%sum_by_level(2))
      data%sum_by_level = [-152.49_dp, -0.01_dp]
      allocate (data%fragment_correlation(3))
      data%fragment_correlation = [-0.2_dp, -0.21_dp, -0.414_dp]
      allocate (data%correlation_deltas(3))
      data%correlation_deltas = [-0.2_dp, -0.21_dp, -0.004_dp]
      allocate (data%correlation_by_level(2))
      data%correlation_by_level = [-0.41_dp, -0.004_dp]
      allocate (data%correlation_parts_by_level(2, N_CORRELATION_PARTS))
      data%correlation_parts_by_level = 0.0_dp
      data%correlation_parts_by_level(:, 4) = [-0.40_dp, -0.003_dp]
      data%correlation_parts_by_level(:, 5) = [-0.01_dp, -0.001_dp]
      data%correlation_part_present = [.false., .false., .false., .true., .true., .false., &
                                       .false., .false.]

      call written_document(data, json, "jw_corr.json")

      call json%get("jw_corr.correlation_energy", correlation, found)
      call check(error, found, "the top-level correlation energy is missing")
      if (allocated(error)) return
      call check(error, correlation, -0.414_dp, thr=1.0e-12_dp, &
                 message="the top-level correlation energy is not the levels' sum")
      if (allocated(error)) return
      call json%get("jw_corr.scf_energy", scf, found)
      call check(error, found, "the top-level SCF energy is missing")
      if (allocated(error)) return
      call check(error, scf + correlation, -152.5_dp, thr=1.0e-12_dp, &
                 message="the top-level parts do not add up to the total")
      if (allocated(error)) return

      call json%get("jw_corr.levels(2).correlation_energy", value, found)
      call check(error, found, "the dimer level carries no correlation energy")
      if (allocated(error)) return
      call check(error, value, -0.004_dp, thr=1.0e-12_dp, &
                 message="the dimer level's correlation energy is wrong")
      if (allocated(error)) return
      call json%get("jw_corr.levels(2).scf_energy", value, found)
      call check(error, found, "the dimer level carries no SCF energy")
      if (allocated(error)) return
      call check(error, value, -0.006_dp, thr=1.0e-12_dp, &
                 message="the dimer level's SCF energy is not total minus correlation")
      if (allocated(error)) return

      ! The parts some term had, and only those, under their own names.
      call json%get("jw_corr.levels(2).correlation_parts.cc_triples", value, found)
      call check(error, found, "the dimer level carries no (T) part")
      if (allocated(error)) return
      call check(error, value, -0.001_dp, thr=1.0e-12_dp, &
                 message="the dimer level's (T) part is wrong")
      if (allocated(error)) return
      call json%get("jw_corr.correlation_parts.cc_doubles", value, found)
      call check(error, found, "the top level carries no doubles part")
      if (allocated(error)) return
      call check(error, value, -0.403_dp, thr=1.0e-12_dp, &
                 message="the top-level doubles part is not the levels' sum")
      if (allocated(error)) return
      call json%get("jw_corr.correlation_parts.mp2_same_spin", value, found)
      call check(error,.not. found, "a part no term had was written")
      if (allocated(error)) return

      call json%get("jw_corr.levels(2).fragments(1).correlation_delta_energy", value, found)
      call check(error, found, "the pair carries no correlation increment")
      if (allocated(error)) return
      call check(error, value, -0.004_dp, thr=1.0e-12_dp, &
                 message="the pair's correlation increment is wrong")
      if (allocated(error)) return

      ! A monomer's increment is its energy, so like `delta_energy` it is not
      ! written there.
      call json%get("jw_corr.levels(1).fragments(1).correlation_delta_energy", value, found)
      call check(error,.not. found, "a monomer carried a correlation increment")
      if (allocated(error)) return
      call json%get("jw_corr.levels(1).fragments(1).correlation_energy", value, found)
      call check(error, found, "a monomer carried no correlation energy")
   end subroutine test_correlation_split

   subroutine test_unfragmented_correlation(error)
      !! One system's correlated energy is written split as a fragmented run's
      !! is: SCF and correlation adding up to the total, and the parts the
      !! method has, under their own names, adding up to the correlation
      !!
      !! An unfragmented coupled cluster run used to write `total_energy` and
      !! nothing else, so the reference energy and the triples correction had
      !! to be read from the log. The numbers below are distinct in every part
      !! so that a part written under another's name shows.
      type(error_type), allocatable, intent(out) :: error

      type(json_output_data_t) :: data
      type(json_file) :: json
      type(energy_t) :: energy
      real(dp) :: value, scf, correlation
      logical :: found

      energy%scf = -76.02_dp
      energy%cc%singles = -0.0001_dp
      energy%cc%doubles = -0.2100_dp
      energy%cc%triples = -0.0030_dp

      data%output_mode = OUTPUT_MODE_UNFRAGMENTED
      data%total_energy = energy%total()
      data%has_energy = .true.
      call data%set_correlation(energy)

      call written_document(data, json, "jw_unfrag_corr.json")

      call json%get("jw_unfrag_corr.correlation_energy", correlation, found)
      call check(error, found, "the correlation energy is missing")
      if (allocated(error)) return
      call check(error, correlation, -0.2131_dp, thr=1.0e-12_dp, &
                 message="the correlation energy is not singles + doubles + triples")
      if (allocated(error)) return
      call json%get("jw_unfrag_corr.scf_energy", scf, found)
      call check(error, found, "the SCF energy is missing")
      if (allocated(error)) return
      call check(error, scf, -76.02_dp, thr=1.0e-12_dp, &
                 message="the SCF energy is not the reference's")
      if (allocated(error)) return
      call check(error, scf + correlation, data%total_energy, thr=1.0e-12_dp, &
                 message="the two parts do not add up to the total")
      if (allocated(error)) return

      call json%get("jw_unfrag_corr.correlation_parts.cc_singles", value, found)
      call check(error, found, "the singles part is missing")
      if (allocated(error)) return
      call check(error, value, -0.0001_dp, thr=1.0e-12_dp, message="the singles part is wrong")
      if (allocated(error)) return
      call json%get("jw_unfrag_corr.correlation_parts.cc_doubles", value, found)
      call check(error, found, "the doubles part is missing")
      if (allocated(error)) return
      call check(error, value, -0.2100_dp, thr=1.0e-12_dp, message="the doubles part is wrong")
      if (allocated(error)) return
      call json%get("jw_unfrag_corr.correlation_parts.cc_triples", value, found)
      call check(error, found, "the (T) part is missing")
      if (allocated(error)) return
      call check(error, value, -0.0030_dp, thr=1.0e-12_dp, message="the (T) part is wrong")
      if (allocated(error)) return
      call json%get("jw_unfrag_corr.correlation_parts.mp2_same_spin", value, found)
      call check(error,.not. found, "a part the method does not have was written")
      if (allocated(error)) return
      call json%destroy()
      call data%destroy()

      ! A run with no correlation energy writes none of the three keys: an
      ! `scf_energy` beside every Hartree-Fock total would say nothing, and a
      ! `correlation_energy` of zero would read as a method that found none.
      call data%reset()
      energy%cc%singles = 0.0_dp
      energy%cc%doubles = 0.0_dp
      energy%cc%triples = 0.0_dp
      data%output_mode = OUTPUT_MODE_UNFRAGMENTED
      data%total_energy = energy%total()
      data%has_energy = .true.
      call data%set_correlation(energy)
      call written_document(data, json, "jw_unfrag_scf.json")
      call json%get("jw_unfrag_scf.correlation_energy", value, found)
      call check(error,.not. found, "an SCF-only run wrote a correlation energy")
      if (allocated(error)) return
      call json%get("jw_unfrag_scf.scf_energy", value, found)
      call check(error,.not. found, "an SCF-only run wrote an scf_energy")
      call json%destroy()
      call data%destroy()
   end subroutine test_unfragmented_correlation

   subroutine test_pie(error)
      type(error_type), allocatable, intent(out) :: error

      type(json_output_data_t) :: data
      type(json_file) :: json
      integer :: count
      logical :: found

      ! Three unique atom sets, one of which cancelled to a zero coefficient.
      ! The count is of the terms that survive, which is the number a GMBE
      ! reader compares against its own enumeration.
      data%output_mode = OUTPUT_MODE_GMBE_PIE
      data%total_energy = -228.0_dp
      data%has_energy = .true.
      data%n_pie_terms = 3_int64
      allocate (data%pie_atom_sets(3, 3))
      data%pie_atom_sets = 0
      data%pie_atom_sets(1, 1) = 1
      data%pie_atom_sets(1, 2) = 2
      data%pie_atom_sets(1, 3) = 3
      allocate (data%pie_coefficients(3))
      data%pie_coefficients = [1, 0, -1]
      allocate (data%pie_energies(3))
      data%pie_energies = [-76.0_dp, -76.0_dp, -76.0_dp]

      call written_document(data, json, "jw_pie.json")

      call json%get("jw_pie.pie_terms.count", count, found)
      call check(error, found, "the pie_terms object is missing")
      if (allocated(error)) return
      call check(error, count == 2, &
                 "a term whose coefficient cancelled was counted anyway")
      if (allocated(error)) return

      call json%destroy()
      call data%destroy()
   end subroutine test_pie

   subroutine test_pie_full_set(error)
      !! An atom set that fills its column has no negative sentinel to stop on
      !!
      !! The walk that measures each term's atom list is bounded by `max_atoms`
      !! *and* by a negative sentinel. Written as one `.and.` condition, the
      !! bound does not protect the subscript: Fortran may evaluate both
      !! operands, so a column with no sentinel reads `pie_atom_sets(max_atoms
      !! + 1, i)` on the last pass. `-fcheck=bounds` traps it; a release build
      !! reads out of the next column and says nothing.
      !!
      !! Every atom index here is non-negative, so the sentinel never fires and
      !! only the bound can end the walk.
      type(error_type), allocatable, intent(out) :: error

      type(json_output_data_t) :: data
      type(json_file) :: json
      integer :: count
      logical :: found

      data%output_mode = OUTPUT_MODE_GMBE_PIE
      data%total_energy = -152.0_dp
      data%has_energy = .true.
      data%n_pie_terms = 1_int64
      allocate (data%pie_atom_sets(2, 1))
      data%pie_atom_sets(:, 1) = [0, 1]
      allocate (data%pie_coefficients(1))
      data%pie_coefficients = [1]
      allocate (data%pie_energies(1))
      data%pie_energies = [-76.0_dp]

      call written_document(data, json, "jw_pie_full.json")

      call json%get("jw_pie_full.pie_terms.count", count, found)
      call check(error, found, "the pie_terms object is missing")
      if (allocated(error)) return
      call check(error, count == 1, "the only term was not written")
      if (allocated(error)) return

      call json%destroy()
      call data%destroy()
   end subroutine test_pie_full_set

   subroutine test_fingerprint(error)
      type(error_type), allocatable, intent(out) :: error

      type(json_output_data_t) :: data
      type(json_file) :: json
      character(len=:), allocatable :: stamp
      logical :: found

      data%output_mode = OUTPUT_MODE_UNFRAGMENTED
      data%total_energy = -1.0_dp
      data%has_energy = .true.
      data%fingerprint = "0123456789abcdef"

      call written_document(data, json, "jw_fingerprint.json")

      ! What a restart compares before it reuses anything, so an unwritten
      ! fingerprint is a checkpoint that cannot be validated.
      call json%get("jw_fingerprint.fingerprint", stamp, found)
      call check(error, found, "the fingerprint is missing")
      if (allocated(error)) return
      call check(error, stamp == "0123456789abcdef", "the fingerprint came back changed")
      if (allocated(error)) return

      call json%destroy()
      call data%destroy()

      ! And absent when there is none: an empty stamp must not be written as a
      ! key holding an empty string, which reads as "checked and matched".
      data%output_mode = OUTPUT_MODE_UNFRAGMENTED
      data%total_energy = -1.0_dp
      data%has_energy = .true.
      data%fingerprint = ""
      call written_document(data, json, "jw_no_fingerprint.json")
      call json%get("jw_no_fingerprint.fingerprint", stamp, found)
      call check(error,.not. found, "an empty fingerprint was written as a key")
      call json%destroy()
      call data%destroy()
   end subroutine test_fingerprint

   subroutine test_excited_states(error)
      !! The spectrum, written and read back state by state
      !!
      !! The per-state object is the contract: a consumer looking for the
      !! brightest root reads one object, not four parallel arrays it has to
      !! index consistently. Both the eV conversion and the spin word are
      !! produced by the writer and exist nowhere in the data, so both are
      !! checked here rather than assumed.
      type(error_type), allocatable, intent(out) :: error

      type(json_output_data_t) :: data
      type(json_file) :: json
      real(dp) :: value
      character(len=:), allocatable :: text
      logical :: found

      data%output_mode = OUTPUT_MODE_UNFRAGMENTED
      data%total_energy = -76.026767997_dp
      data%has_energy = .true.
      data%excitation_energies = [0.3386923781_dp, 0.3047529969_dp]
      data%excited_total_energies = [-75.6880756189_dp, -75.7220150001_dp]
      data%oscillator_strengths = [0.02847955_dp, 0.0_dp]
      data%oscillator_strengths_velocity = [0.12950160_dp, 0.0_dp]
      data%transition_dipoles = reshape([0.3551480624_dp, 0.0_dp, 0.0_dp, &
                                         0.0_dp, 0.0_dp, 0.0_dp], [3, 2])
      data%transition_velocities = reshape([0.2159163096_dp, 0.0_dp, 0.0_dp, &
                                            0.0_dp, 0.0_dp, 0.0_dp], [3, 2])
      data%transition_dipole_origin = [0.0_dp, 0.0_dp, 0.1257326_dp]
      data%nto_leading_weight = [0.9997741843_dp, 0.9812_dp]
      data%state_spin = [STATE_SPIN_SINGLET, STATE_SPIN_TRIPLET]
      data%excited_method = "tda"
      data%excited_spin = "both"
      data%has_excited_states = .true.

      call written_document(data, json, "jw_excited.json")

      call json%get("jw_excited.excited_states.n_states", value, found)
      call check(error, found, "excited_states.n_states is missing")
      if (allocated(error)) return
      call check(error, nint(value) == 2, "n_states is not the number of roots written")
      if (allocated(error)) return

      call json%get("jw_excited.excited_states.method", text, found)
      call check(error, found, "excited_states.method is missing")
      if (allocated(error)) return
      call check(error, text == "tda", "the response problem came back changed")
      if (allocated(error)) return

      call json%get("jw_excited.excited_states.spin", text, found)
      call check(error, found, "excited_states.spin is missing")
      if (allocated(error)) return
      call check(error, text == "both", "the requested spin came back changed")
      if (allocated(error)) return

      call json%get("jw_excited.excited_states.states(1).state", value, found)
      call check(error, found, "the first state object is missing")
      if (allocated(error)) return
      call check(error, nint(value) == 1, "states are numbered from one")
      if (allocated(error)) return

      call json%get("jw_excited.excited_states.states(1).excitation_energy_hartree", &
                    value, found)
      call check(error, found, "excitation_energy_hartree is missing")
      if (allocated(error)) return
      call check(error, abs(value - 0.3386923781_dp) < 1.0e-12_dp, &
                 "the excitation energy came back changed")
      if (allocated(error)) return

      ! Written in eV as well as Hartree, and the conversion is the writer's
      ! own -- a consumer reading the eV column as Hartree is off by 27.
      call json%get("jw_excited.excited_states.states(1).excitation_energy_ev", value, found)
      call check(error, found, "excitation_energy_ev is missing")
      if (allocated(error)) return
      call check(error, abs(value - 0.3386923781_dp*27.211386245988_dp) < 1.0e-6_dp, &
                 "the eV column is not the Hartree one converted")
      if (allocated(error)) return

      ! The state's own total energy, which is what a spectrum is plotted
      ! against the ground state with. It is carried rather than derived:
      ! the reference it sits on is not always the one printed beside it.
      call json%get("jw_excited.excited_states.states(1).total_energy_hartree", &
                    value, found)
      call check(error, found, "total_energy_hartree is missing")
      if (allocated(error)) return
      call check(error, abs(value + 75.6880756189_dp) < 1.0e-12_dp, &
                 "the excited-state total energy came back changed")
      if (allocated(error)) return

      call json%get("jw_excited.excited_states.states(1).spin", text, found)
      call check(error, found, "the state spin label is missing")
      if (allocated(error)) return
      call check(error, text == "singlet", "the first state should be labelled singlet")
      if (allocated(error)) return

      call json%get("jw_excited.excited_states.states(1).oscillator_strength", value, found)
      call check(error, found, "oscillator_strength is missing")
      if (allocated(error)) return
      call check(error, abs(value - 0.02847955_dp) < 1.0e-12_dp, &
                 "the oscillator strength came back changed")
      if (allocated(error)) return

      ! Both gauges, because they are different numbers and a consumer that
      ! read one for the other would be wrong by a factor of four here.
      call json%get("jw_excited.excited_states.states(1).oscillator_strength_velocity", &
                    value, found)
      call check(error, found, "oscillator_strength_velocity is missing")
      if (allocated(error)) return
      call check(error, abs(value - 0.12950160_dp) < 1.0e-12_dp, &
                 "the velocity-gauge oscillator strength came back changed")
      if (allocated(error)) return

      call json%get("jw_excited.excited_states.states(1).transition_dipole(1)", value, found)
      call check(error, found, "the transition dipole is missing")
      if (allocated(error)) return
      call check(error, abs(value - 0.3551480624_dp) < 1.0e-12_dp, &
                 "the transition dipole x component came back changed")
      if (allocated(error)) return

      ! The velocity-gauge moment, beside its length-gauge partner. The two
      ! gauges are the diagnostic the module reports both for, and a document
      ! carrying only one of them cannot show the gap.
      call json%get("jw_excited.excited_states.states(1).transition_velocity(1)", &
                    value, found)
      call check(error, found, "the velocity-gauge transition moment is missing")
      if (allocated(error)) return
      call check(error, abs(value - 0.2159163096_dp) < 1.0e-12_dp, &
                 "the velocity-gauge moment x component came back changed")
      if (allocated(error)) return

      ! One origin for the whole spectrum, on the section rather than per
      ! state: it says which convention the dipoles were measured in.
      call json%get("jw_excited.excited_states.dipole_origin_bohr(3)", value, found)
      call check(error, found, "the transition dipole origin is missing")
      if (allocated(error)) return
      call check(error, abs(value - 0.1257326_dp) < 1.0e-12_dp, &
                 "the transition dipole origin came back changed")
      if (allocated(error)) return

      call json%get("jw_excited.excited_states.states(1).nto_leading_weight", &
                    value, found)
      call check(error, found, "nto_leading_weight is missing")
      if (allocated(error)) return
      call check(error, abs(value - 0.9997741843_dp) < 1.0e-12_dp, &
                 "the leading natural transition orbital weight came back changed")
      if (allocated(error)) return

      ! The second root is a triplet, whose zero oscillator strength is a real
      ! value rather than a missing one.
      call json%get("jw_excited.excited_states.states(2).spin", text, found)
      call check(error, found, "the second state spin label is missing")
      if (allocated(error)) return
      call check(error, text == "triplet", "the second state should be labelled triplet")
      if (allocated(error)) return

      call json%destroy()
      call data%destroy()

      ! And nothing at all when no states were computed: the section is the
      ! signal that a spectrum exists.
      data%output_mode = OUTPUT_MODE_UNFRAGMENTED
      data%total_energy = -1.0_dp
      data%has_energy = .true.
      call written_document(data, json, "jw_no_excited.json")
      call json%get("jw_no_excited.excited_states.n_states", value, found)
      call check(error,.not. found, "an excited_states section appeared with no states")
      call json%destroy()
      call data%destroy()
   end subroutine test_excited_states

   subroutine test_efmo_pairs(error)
      !! The per-pair interaction map, written and read back
      !!
      !! Three things exist only in the writer and so are checked rather than
      !! assumed: the ordering, which is by descending magnitude and not the
      !! order the pairs arrive in; the treatment word, which is produced from
      !! a logical; and the suppression of the four named terms on a quantum
      !! pair, which has no such decomposition to report.
      type(error_type), allocatable, intent(out) :: error

      type(json_output_data_t) :: data
      type(json_file) :: json
      real(dp) :: value
      character(len=:), allocatable :: text
      logical :: found

      data%output_mode = OUTPUT_MODE_UNFRAGMENTED
      data%total_energy = -228.1_dp
      data%has_energy = .true.
      allocate (data%efmo_terms(N_EFMO_TERMS), source=0.0_dp)
      data%has_efmo = .true.

      ! Deliberately not in magnitude order, and with the largest last, so a
      ! writer that simply echoed the array would fail the first check.
      data%efmo_pair_fragments = reshape([1, 2, 1, 3, 2, 3], [2, 3])
      data%efmo_pair_distance = [0.91_dp, 2.60_dp, 1.75_dp]
      data%efmo_pair_qm = [.true., .false., .false.]
      data%efmo_pair_energy = [-0.0012_dp, -0.0004_dp, -0.0250_dp]
      data%efmo_fragment_charges = [0, -1, 1]
      data%efmo_pair_terms = reshape([0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
                                      -0.0003_dp, -0.0001_dp, 0.0002_dp, -0.0002_dp, &
                                      -0.0200_dp, -0.0030_dp, 0.0010_dp, -0.0030_dp], &
                                     [4, 3])

      call written_document(data, json, "jw_efmo_pairs.json")

      ! Strongest first: the 2-3 pair, written third, has to come back first.
      call json%get("jw_efmo_pairs.efmo.pairs(1).interaction_energy", value, found)
      call check(error, found, "the first pair object is missing")
      if (allocated(error)) return
      call check(error, value, -0.0250_dp, thr=1.0e-12_dp, &
                 message="the pairs did not come back strongest first")
      if (allocated(error)) return

      call json%get("jw_efmo_pairs.efmo.pairs(1).fragments(1)", value, found)
      call check(error, found, "the fragment list is missing")
      if (allocated(error)) return
      call check(error, nint(value) == 2, "the fragment numbers do not follow the sort")
      if (allocated(error)) return

      call json%get("jw_efmo_pairs.efmo.pairs(1).treatment", text, found)
      call check(error, found, "the treatment word is missing")
      if (allocated(error)) return
      call check(error, text == "classical", "a far pair is not called classical")
      if (allocated(error)) return

      call json%get("jw_efmo_pairs.efmo.pairs(1).electrostatics", value, found)
      call check(error, found, "a far pair did not carry its named terms")
      if (allocated(error)) return
      call check(error, value, -0.0200_dp, thr=1.0e-12_dp, &
                 message="the electrostatics term came back changed")
      if (allocated(error)) return

      ! By magnitude the order is 2-3, then the quantum 1-2, then 1-3, so the
      ! quantum pair lands in the middle rather than where it was written.
      call json%get("jw_efmo_pairs.efmo.pairs(2).treatment", text, found)
      call check(error, found, "the middle pair object is missing")
      if (allocated(error)) return
      call check(error, text == "quantum", "the dimer-SCF pair is not called quantum")
      if (allocated(error)) return

      call json%get("jw_efmo_pairs.efmo.pairs(2).electrostatics", value, found)
      call check(error,.not. found, &
                 "a quantum pair reported an electrostatics term it does not have")
      if (allocated(error)) return

      ! And its own distance travelled with it through the sort.
      call json%get("jw_efmo_pairs.efmo.pairs(2).distance", value, found)
      call check(error, found, "the distance is missing")
      if (allocated(error)) return
      call check(error, value, 0.91_dp, thr=1.0e-12_dp, &
                 message="the distance did not travel with its own pair")
      if (allocated(error)) return

      call json%get("jw_efmo_pairs.efmo.pairs(3).interaction_energy", value, found)
      call check(error, found, "the last pair object is missing")
      if (allocated(error)) return
      call check(error, value, -0.0004_dp, thr=1.0e-12_dp, &
                 message="the weakest pair is not last")
      if (allocated(error)) return

      ! The charges sit beside the pairs, one per fragment and in fragment
      ! order, so the sort cannot have touched them.
      call json%get("jw_efmo_pairs.efmo.fragment_charges(2)", value, found)
      call check(error, found, "the fragment charges are missing")
      if (allocated(error)) return
      call check(error, nint(value) == -1, &
                 "the fragment charges came back reordered or changed")
   end subroutine test_efmo_pairs

   subroutine test_unrestricted_spin(error)
      !! `STATE_SPIN_UNRESTRICTED` comes back as the word, and so does the gap
      !!
      !! The third spin label, and the one a deck can never ask for: it says
      !! the reference was unrestricted and its roots are not spin
      !! eigenstates. Like the other two it exists only in the writer -- the
      !! container carries an integer -- so a round trip is the only place it
      !! is checked. `STATE_SPIN_UNKNOWN` is here for the same reason: the
      !! `select case` has a default arm whose job is to invent nothing, and
      !! a label silently replaced by a guess would be believed.
      type(error_type), allocatable, intent(out) :: error

      type(json_output_data_t) :: data
      type(json_file) :: json
      character(len=:), allocatable :: text
      logical :: found

      data%output_mode = OUTPUT_MODE_UNFRAGMENTED
      data%total_energy = -75.939126000634_dp
      data%has_energy = .true.
      data%excitation_energies = [0.088470327358_dp, 0.234583947377_dp]
      data%state_spin = [STATE_SPIN_UNRESTRICTED, STATE_SPIN_UNKNOWN]
      data%excited_method = "tda"
      data%excited_spin = "singlet"
      data%has_excited_states = .true.

      call written_document(data, json, "jw_unrestricted.json")

      call json%get("jw_unrestricted.excited_states.states(1).spin", text, found)
      call check(error, found, "the unrestricted state spin label is missing")
      if (allocated(error)) return
      call check(error, text == "unrestricted", "an unrestricted root should be "// &
                 "labelled unrestricted, not with a multiplicity it does not have")
      if (allocated(error)) return

      call json%get("jw_unrestricted.excited_states.states(2).spin", text, found)
      call check(error, found, "the unassigned state spin label is missing")
      if (allocated(error)) return
      call check(error, text == "unknown", "a state nothing assigned a spin to "// &
                 "should say so rather than be given one")

      call json%destroy()
      call data%destroy()
   end subroutine test_unrestricted_spin

end module test_mqc_json_writer

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_json_writer, only: collect_mqc_json_writer_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_json_writer", collect_mqc_json_writer_tests)]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, '(i0, 1x, a)') stat, "test(s) failed!"
      error stop
   end if
end program tester
