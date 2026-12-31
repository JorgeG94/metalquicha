!! Centralized JSON output writer
!! Single entry point for all JSON output in metalquicha
module mqc_json_writer
   use pic_types, only: int64, dp
   use pic_logger, only: logger => global_logger
   use mqc_json_output_types, only: json_output_data_t, ordered_rows_for_level, &
                                    OUTPUT_MODE_UNFRAGMENTED, OUTPUT_MODE_MBE, OUTPUT_MODE_GMBE_PIE
   use mqc_io_helpers, only: get_output_json_filename, get_basename
   use mqc_physical_constants, only: HARTREE_TO_EV, HARTREE_TO_KCALMOL, HARTREE_TO_CM1
   use mqc_physical_constants, only: HARTREE_TO_CALMOL, R_CALMOLK, AU_TO_DEBYE, CAL_TO_J, &
                                     BOHR_TO_ANGSTROM
   use mqc_program_limits, only: JSON_REAL_FORMAT
   use mqc_ieda_formation_types, only: IEDA_N_ROWS, IEDA_N_STEPS, IEDA_N_SHELLS, &
                                       IEDA_KINETIC, IEDA_NUCLEAR, IEDA_REPULSION, &
                                       IEDA_ENERGY_COLUMN, IEDA_KINETIC_COLUMN, &
                                       IEDA_POTENTIAL_COLUMN, ieda_row_name, &
                                       ieda_step_name, ieda_shell_name
   use mqc_mbe_io, only: get_frag_level_name
   use mqc_fragment_table_writer, only: write_fragment_table
   use mqc_result_types, only: N_CORRELATION_PARTS, CORRELATION_PART_NAMES
   use mqc_result_types, only: STATE_SPIN_SINGLET, STATE_SPIN_TRIPLET, &
                               STATE_SPIN_UNRESTRICTED, STATE_SPIN_SPIN_FLIP
   use json_module, only: json_core, json_value
   use mqc_nmr_summary, only: shielding_summary, field_gradient_summary
   use mqc_nmr_isotopes, only: nmr_isotope, reduced_to_hertz, reduced_to_si, &
                               quadrupolar_isotope, quadrupole_coupling_mhz, &
                               ISOTOPE_LABEL_LEN
   use mqc_calculation_defaults, only: N_COUPLING_TERMS, COUPLING_FC, COUPLING_TERM_NAMES
   implicit none
   private

   public :: write_json_output  !! Single entry point for all JSON output

contains

   subroutine add_gradient(json, parent, gradient)
      !! Nuclear gradient, as the norm and as the components it came from
      !!
      !! The norm alone cannot separate a correct gradient from one with a sign
      !! error, a swapped pair of atoms, or a wrong component that preserves the
      !! magnitude, so validation compares the components. Hartree/Bohr, the
      !! internal unit -- unlike the optimization trajectory, which converts to
      !! Angstrom.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      real(dp), intent(in) :: gradient(:, :)  !! (3, natoms)

      type(json_value), pointer :: grad_arr, atom_arr
      integer :: iatom, icomp

      call json%add(parent, "gradient_norm", sqrt(sum(gradient**2)))
      call json%add(parent, "gradient_units", "hartree/bohr")

      ! One [x, y, z] triple per atom, in input order.
      call json%create_array(grad_arr, "gradient")
      call json%add(parent, grad_arr)
      do iatom = 1, size(gradient, 2)
         call json%create_array(atom_arr, "")
         call json%add(grad_arr, atom_arr)
         do icomp = 1, size(gradient, 1)
            call json%add(atom_arr, "", gradient(icomp, iatom))
         end do
      end do

   end subroutine add_gradient

   subroutine add_vector_field(json, parent, name, vector)
      !! A per-atom `[x, y, z]` array under an arbitrary key, plus its norm --
      !! `add_gradient`'s array shape, for a quantity that is not itself a
      !! nuclear gradient (a nonadiabatic coupling's `d_IJ`/`h_IJ`/CSF term).
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      character(len=*), intent(in) :: name
      real(dp), intent(in) :: vector(:, :)  !! (3, natoms)

      type(json_value), pointer :: vec_arr, atom_arr
      integer :: iatom, icomp

      call json%add(parent, name//"_norm", sqrt(sum(vector**2)))
      call json%create_array(vec_arr, name)
      call json%add(parent, vec_arr)
      do iatom = 1, size(vector, 2)
         call json%create_array(atom_arr, "")
         call json%add(vec_arr, atom_arr)
         do icomp = 1, size(vector, 1)
            call json%add(atom_arr, "", vector(icomp, iatom))
         end do
      end do
   end subroutine add_vector_field

   subroutine add_hessian(json, parent, hessian)
      !! Second derivatives, as the Frobenius norm and as the matrix itself
      !!
      !! The norm is one number out of `9N^2` and invariant under any orthogonal
      !! mixing, so a transposed block, a swapped atom pair or a sign flip in an
      !! off-diagonal element all leave it unchanged. It is kept for a manifest
      !! of many systems; it is not what a Hessian should be validated on.
      !!
      !! One row per array row, in the `(3N, 3N)` order the vibrational
      !! analysis reads, atom-major with `x, y, z` inside each atom. Hartree
      !! per Bohr squared, the internal unit.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      real(dp), intent(in) :: hessian(:, :)  !! (3*natoms, 3*natoms)

      type(json_value), pointer :: hess_arr, row_arr
      integer :: i, j

      call json%add(parent, "hessian_frobenius_norm", sqrt(sum(hessian**2)))
      call json%add(parent, "hessian_units", "hartree/bohr^2")

      call json%create_array(hess_arr, "hessian")
      call json%add(parent, hess_arr)
      do i = 1, size(hessian, 1)
         call json%create_array(row_arr, "")
         call json%add(hess_arr, row_arr)
         do j = 1, size(hessian, 2)
            call json%add(row_arr, "", hessian(i, j))
         end do
      end do

   end subroutine add_hessian

   subroutine write_json_output(output_data)
      !! The single entry point for all JSON output
      !!
      !! The only place in the codebase where a JSON output file is written,
      !! and the only writer: every mode gets the same document, opened and
      !! closed the same way and carrying the same common sections, and
      !! `output_mode` adds its own on top -- the levels of a many-body
      !! expansion, the terms of an inclusion-exclusion one, or, for a Hessian
      !! run in any mode, the vibrational analysis in their place.
      type(json_output_data_t), intent(in) :: output_data

      type(json_core) :: json
      type(json_value), pointer :: root, main_obj

      select case (output_data%output_mode)
      case (OUTPUT_MODE_UNFRAGMENTED, OUTPUT_MODE_MBE, OUTPUT_MODE_GMBE_PIE)
         continue
      case default
         call logger%error("Unknown output mode in write_json_output")
         return
      end select

      call open_document(json, root, main_obj, output_data)
      call write_common_sections(json, main_obj, output_data)

      if (output_data%has_vibrational) then
         call write_vibrational_section(json, main_obj, output_data)
      else if (output_data%output_mode == OUTPUT_MODE_MBE) then
         call write_levels_section(json, main_obj, output_data)
      else if (output_data%output_mode == OUTPUT_MODE_GMBE_PIE) then
         ! TODO(mqc): no per-fragment CSV is written here, where the MBE
         ! branch below writes one. `fragment_breakdown` defaults to "csv"
         ! for both, so a GMBE run asked for a table gets none.
         call write_pie_section(json, main_obj, output_data)
      end if

      call close_document(json, root)

      ! The per-fragment table goes to exactly one place: in the JSON it costs
      ! six times as much per fragment and forces the consumer to hold the
      ! whole document resident. The summary is written either way, so "csv"
      ! loses nothing but the duplication.
      if (output_data%output_mode == OUTPUT_MODE_MBE .and. .not. output_data%has_vibrational) then
         if (trim(output_data%fragment_breakdown) == "csv") call write_fragment_table(output_data)
      end if
   end subroutine write_json_output

   subroutine open_document(json, root, main_obj, data)
      !! Start the document: the root, and under it the object named for the deck
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(out) :: root
      type(json_value), pointer, intent(out) :: main_obj
         !! Where every section goes
      type(json_output_data_t), intent(in) :: data

      character(len=256) :: basename

      basename = get_basename()
      call json%initialize(real_format=JSON_REAL_FORMAT)
      call json%create_object(root, "")
      call json%create_object(main_obj, trim(basename))
      call json%add(root, main_obj)
      ! A restart reads it before it reuses anything.
      if (len_trim(data%fingerprint) > 0) then
         call json%add(main_obj, "fingerprint", trim(data%fingerprint))
      end if
   end subroutine open_document

   subroutine close_document(json, root)
      !! Write the document to the output file and release it
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(inout) :: root

      integer :: iunit, io_stat
      character(len=256) :: output_file

      output_file = get_output_json_filename()
      call logger%info("Writing JSON output to "//trim(output_file))
      open (newunit=iunit, file=trim(output_file), status="replace", action="write", iostat=io_stat)
      if (io_stat /= 0) then
         call logger%error("Failed to open "//trim(output_file)//" for writing")
         call json%destroy(root)
         return
      end if

      call json%print(root, iunit)
      close (iunit)
      call json%destroy(root)
      call logger%info("JSON output written successfully to "//trim(output_file))
   end subroutine close_document

   pure function writes_total(data) result(yes)
      !! Whether the document carries `total_energy`
      !!
      !! One system reports a total when it has an energy. An expansion always
      !! has one, except in an interaction-energy run: its term list was
      !! reduced to what one fragment's interactions need, and the sum over it
      !! is not the system's energy, so the key a consumer reads a total from
      !! is absent rather than present and holding something else.
      type(json_output_data_t), intent(in) :: data
      logical :: yes

      if (data%output_mode == OUTPUT_MODE_UNFRAGMENTED .or. data%has_vibrational) then
         yes = data%has_energy
      else if (data%output_mode == OUTPUT_MODE_MBE) then
         yes = .not. data%has_interaction
      else
         yes = .true.
      end if
   end function writes_total

   subroutine write_common_sections(json, main_obj, data)
      !! Everything a document carries whatever the mode
      !!
      !! The energy and its parts, the analyses, the orbitals, the dipole and
      !! the derivatives. Each section writes nothing when the run did not
      !! produce it, so a mode that never fills one is unaffected by it being
      !! called here.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: main_obj
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: dipole_obj

      ! Named where it applies, so a reader of the table knows which rows are
      ! summed. Absent without counterpoise, and a deck without it is unchanged.
      if (len_trim(data%counterpoise) > 0) then
         call json%add(main_obj, "counterpoise", trim(data%counterpoise))
      end if

      ! An interaction energy is written in place of `total_energy` in an
      ! expansion (`writes_total`), and FMO2's of one fragment likewise.
      if (data%has_interaction) call write_interaction_section(json, main_obj, data)
      if (writes_total(data)) then
         call json%add(main_obj, "total_energy", data%total_energy)
         call write_correlation_section(json, main_obj, data)
      end if
      ! Inside the total above, and written again on its own: see
      ! `dispersion_energy` in `json_output_data_t`.
      if (data%has_dispersion) then
         call json%add(main_obj, "dispersion_energy", data%dispersion_energy)
      end if
      if (data%has_solvation) then
         call json%add(main_obj, "solvation_energy", data%solvation_energy)
      end if

      call write_unconverged_section(json, main_obj, data)

      call write_sapt_section(json, main_obj, data)
      call write_efp_section(json, main_obj, data)
      call write_efmo_section(json, main_obj, data)
      call write_fmo_section(json, main_obj, data)
      call write_nmr_section(json, main_obj, data)
      call write_coupling_section(json, main_obj, data)
      call write_field_gradient_section(json, main_obj, data)
      call write_polarizability_section(json, main_obj, data)
      call write_ieda_section(json, main_obj, data)
      call write_formation_section(json, main_obj, data)
      call write_correlating_section(json, main_obj, data)
      call write_charges_section(json, main_obj, data)
      call write_bond_orders_section(json, main_obj, data)
      call write_quao_bond_index_section(json, main_obj, data)
      call write_natural_orbitals_section(json, main_obj, data)
      call write_intrinsic_orbitals_section(json, main_obj, data)
      call write_fukui_section(json, main_obj, data)
      call write_stability_section(json, main_obj, data)
      call write_excited_states_section(json, main_obj, data)
      call write_mcscf_states_section(json, main_obj, data)

      ! Only where one SCF covered one system. A fragmented run never sets
      ! this, because a gap assembled from fragment gaps would be arithmetic
      ! without a meaning.
      if (data%has_orbitals) then
         call json%add(main_obj, "homo", data%homo)
         call json%add(main_obj, "lumo", data%lumo)
         call json%add(main_obj, "homo_lumo_gap_ev", (data%lumo - data%homo)*HARTREE_TO_EV)
      end if

      if (data%has_dipole .and. allocated(data%dipole)) then
         call json%create_object(dipole_obj, "dipole")
         call json%add(main_obj, dipole_obj)
         call json%add(dipole_obj, "x", data%dipole(1))
         call json%add(dipole_obj, "y", data%dipole(2))
         call json%add(dipole_obj, "z", data%dipole(3))
         call json%add(dipole_obj, "magnitude_debye", norm2(data%dipole)*AU_TO_DEBYE)
      end if

      if (data%has_gradient .and. allocated(data%gradient)) then
         call add_gradient(json, main_obj, data%gradient)
      end if
      if (allocated(data%sigma)) then
         ! dE/d(strain), three rows of three; symmetric.
         call json%add(main_obj, "strain_derivative_units", "hartree")
         call json%add(main_obj, "strain_derivative", reshape(data%sigma, [9]))
      end if
      if (data%has_hessian .and. allocated(data%hessian)) then
         call add_hessian(json, main_obj, data%hessian)
      end if
   end subroutine write_common_sections

   subroutine write_levels_section(json, main_obj, data)
      !! The `levels` array of a many-body expansion, and the note that goes with it
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: main_obj
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: levels_arr, level_obj, frags_arr, frag_obj
      integer(int64) :: i, count_by_level
      integer(int64), allocatable :: row_order(:)
      integer :: k
      integer :: fragment_size, frag_level
      integer, allocatable :: indices(:), ghosts(:)
      character(len=32) :: level_name

      if (data%max_level > 10) then
         call logger%warning("Fragment levels exceed decamers (10-mers). JSON will use generic N-mers notation.")
      end if

      ! Said once, above the levels, rather than on each row it applies to: a
      ! reader who scans the table and never reads a per-row key still meets
      ! it, and a row that is fine carries no disclaimer.
      if (allocated(data%fragment_connected)) then
         if (any(data%fragment_connected)) then
            call json%add(main_obj, "connected_pair_note", &
                          "Two-body terms marked connected join monomers across a severed "// &
                          "covalent bond. Their delta_energy includes the energy of re-forming "// &
                          "that bond and is not an interaction energy. They are sorted last.")
         end if
      end if

      ! Build levels array
      call json%create_array(levels_arr, "levels")
      call json%add(main_obj, levels_arr)

      do frag_level = 1, data%max_level
         count_by_level = 0_int64
         do i = 1_int64, data%fragment_count
            fragment_size = count(data%polymers(i, :) > 0)
            if (fragment_size == frag_level) count_by_level = count_by_level + 1_int64
         end do

         if (count_by_level > 0_int64) then
            call json%create_object(level_obj, "")
            call json%add(levels_arr, level_obj)

            level_name = get_frag_level_name(frag_level)
            call json%add(level_obj, "frag_level", frag_level)
            call json%add(level_obj, "name", trim(level_name))
            call json%add(level_obj, "count", int(count_by_level))
            if (allocated(data%sum_by_level)) then
               call json%add(level_obj, "total_energy", data%sum_by_level(frag_level))
               if (allocated(data%correlation_by_level)) then
                  if (allocated(data%correlation_parts_by_level)) then
                     call add_energy_split(json, level_obj, data%sum_by_level(frag_level), &
                                           data%correlation_by_level(frag_level), &
                                           data%correlation_part_present, &
                                           data%correlation_parts_by_level(frag_level, :))
                  else
                     call add_energy_split(json, level_obj, data%sum_by_level(frag_level), &
                                           data%correlation_by_level(frag_level))
                  end if
               end if
            end if

            ! Per-fragment detail only when this is the chosen sink for it
            if (trim(data%fragment_breakdown) /= "json") cycle

            call json%create_array(frags_arr, "fragments")
            call json%add(level_obj, frags_arr)

            call ordered_rows_for_level(data, frag_level, row_order)
            do k = 1, size(row_order)
               i = row_order(k)
               call json%create_object(frag_obj, "")
               call json%add(frags_arr, frag_obj)

               indices = pack(data%polymers(i, :), data%polymers(i, :) > 0)
               call json%add(frag_obj, "indices", indices)
               ! A counterpoise row also names monomers that are present as
               ! basis functions only. `indices` stays the real monomers and
               ! the ghosts, as positive monomer numbers, go in their own key
               ! -- written only where there are any, so a row without ghosts
               ! is written exactly as before.
               if (any(data%polymers(i, :) < 0)) then
                  ghosts = -pack(data%polymers(i, :), data%polymers(i, :) < 0)
                  call json%add(frag_obj, "ghosts", ghosts)
               end if

               if (allocated(data%fragment_energies)) then
                  call json%add(frag_obj, "energy", data%fragment_energies(i))
               end if

               if (allocated(data%fragment_distances)) then
                  call json%add(frag_obj, "distance", data%fragment_distances(i))
               end if

               if (allocated(data%fragment_correlation)) then
                  call json%add(frag_obj, "correlation_energy", data%fragment_correlation(i))
               end if

               if (frag_level > 1 .and. allocated(data%delta_energies)) then
                  call json%add(frag_obj, "delta_energy", data%delta_energies(i))
               end if

               if (frag_level > 1 .and. allocated(data%correlation_deltas)) then
                  call json%add(frag_obj, "correlation_delta_energy", data%correlation_deltas(i))
               end if

               ! Only on a two-body term, where the question means something.
               if (frag_level == 2 .and. allocated(data%fragment_connected)) then
                  call json%add(frag_obj, "connected", data%fragment_connected(i))
               end if
            end do
            deallocate (row_order)
         end if
      end do
   end subroutine write_levels_section

   subroutine write_correlation_section(json, parent, data)
      !! The whole run's `scf_energy`, `correlation_energy` and `correlation_parts`
      !!
      !! One system reports its own correlation energy; an expansion's is the
      !! sum over its levels. Either way the keys and their meaning are those
      !! of `add_energy_split`. Writes nothing without a correlation energy.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      type(json_output_data_t), intent(in) :: data

      if (data%has_correlation) then
         call add_energy_split(json, parent, data%total_energy, data%correlation_energy, &
                               data%correlation_part_present, data%correlation_parts)
      else if (allocated(data%correlation_by_level)) then
         if (allocated(data%correlation_parts_by_level)) then
            call add_energy_split(json, parent, data%total_energy, sum(data%correlation_by_level), &
                                  data%correlation_part_present, sum(data%correlation_parts_by_level, dim=1))
         else
            call add_energy_split(json, parent, data%total_energy, sum(data%correlation_by_level))
         end if
      end if
   end subroutine write_correlation_section

   subroutine add_energy_split(json, parent, total, correlation, present_parts, parts)
      !! `scf_energy`, `correlation_energy` and `correlation_parts` under `parent`
      !!
      !! The one place these keys are written, for a whole run and for a level
      !! of an expansion alike. `scf_energy` is `total` less `correlation`, so
      !! the two add up to the total beside them; `correlation_parts` holds
      !! the parts flagged in `present_parts` under `CORRELATION_PART_NAMES`,
      !! which add up to `correlation`, and is left out when `parts` is.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      real(dp), intent(in) :: total
      real(dp), intent(in) :: correlation
      logical, intent(in), optional :: present_parts(N_CORRELATION_PARTS)
      real(dp), intent(in), optional :: parts(N_CORRELATION_PARTS)

      type(json_value), pointer :: obj
      integer :: part

      call json%add(parent, "scf_energy", total - correlation)
      call json%add(parent, "correlation_energy", correlation)
      if (.not. (present(parts) .and. present(present_parts))) return
      call json%create_object(obj, "correlation_parts")
      call json%add(parent, obj)
      do part = 1, N_CORRELATION_PARTS
         if (present_parts(part)) call json%add(obj, trim(CORRELATION_PART_NAMES(part)), parts(part))
      end do
   end subroutine add_energy_split

   subroutine write_interaction_section(json, parent, data)
      !! The `interaction_energy` object of a `driver: "InteractionEnergy"` run
      !!
      !! `reference_fragment` is 0-based, the deck's own index;
      !! `reference_monomer` is the same fragment as the `levels` indices and
      !! the fragment table number it, from 1. Energies in Hartree, and the
      !! total again in kcal/mol.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: obj, arr, entry
      integer :: frag_level

      call json%create_object(obj, "interaction_energy")
      call json%add(parent, obj)
      call json%add(obj, "reference_fragment", data%reference_fragment - 1)
      call json%add(obj, "reference_monomer", data%reference_fragment)
      call json%add(obj, "reference_energy", data%reference_energy)
      call json%add(obj, "total", data%interaction_energy)
      call json%add(obj, "total_kcal_mol", data%interaction_energy*HARTREE_TO_KCALMOL)

      call json%create_array(arr, "by_level")
      call json%add(obj, arr)
      if (allocated(data%interaction_by_level) .and. allocated(data%interaction_count_by_level)) then
         do frag_level = 2, size(data%interaction_by_level)
            call json%create_object(entry, "")
            call json%add(arr, entry)
            call json%add(entry, "frag_level", frag_level)
            call json%add(entry, "name", trim(get_frag_level_name(frag_level)))
            call json%add(entry, "count", int(data%interaction_count_by_level(frag_level)))
            call json%add(entry, "energy", data%interaction_by_level(frag_level))
         end do
      end if

      ! The saving, measured against the ordinary expansion over the same
      ! fragments, level, screening and counterpoise.
      call json%add(obj, "terms_computed", int(data%fragment_count))
      if (data%full_expansion_count > 0_int64) then
         call json%add(obj, "terms_in_full_expansion", int(data%full_expansion_count))
      end if

      if (data%has_interaction_bonding) call write_interaction_bonding(json, obj, data)
   end subroutine write_interaction_section

   subroutine write_interaction_bonding(json, parent, data)
      !! `interaction_energy.bonding`: per term, the quasi-atomic atom pairs and
      !! orbital pairs crossing between the reference fragment and the rest
      !!
      !! Atoms are 0-based system indices. `id` and `monomers` are 1-based, as
      !! the fragment table and `levels` number them; `fragments` is the same
      !! membership 0-based, as the deck numbers it. An orbital pair's `ends`
      !! put the donor first when `kind` is "delocalization".
      use mqc_quao_rows, only: quao_type_name, QUAO_ROW_BOND
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: section, terms_arr, term_obj, arr, entry, ends, end_obj
      integer :: t, k, side, reference

      reference = data%reference_fragment
      call json%create_object(section, "bonding")
      call json%add(parent, section)
      call json%add(section, "analysis", "gms_quao")
      if (size(data%interaction_bonding) > 0) then
         call json%add(section, "threshold_kcal_mol", data%interaction_bonding(1)%rows%threshold)
      end if
      call json%create_array(terms_arr, "terms")
      call json%add(section, terms_arr)

      do t = 1, size(data%interaction_bonding)
         associate (term => data%interaction_bonding(t))
            call json%create_object(term_obj, "")
            call json%add(terms_arr, term_obj)
            call json%add(term_obj, "id", term%term)
            call json%add(term_obj, "monomers", abs(term%monomers))
            call json%add(term_obj, "fragments", abs(term%monomers) - 1)
            call json%add(term_obj, "orientation_stalled", term%rows%orientation_stalled)
            call json%add(term_obj, "omitted_orbital_pairs", term%omitted_rows)

            call json%create_array(arr, "atom_pairs")
            call json%add(term_obj, arr)
            do k = 1, size(term%pair_kinetic_bond_order)
               call json%create_object(entry, "")
               call json%add(arr, entry)
               call json%add(entry, "reference_atom", term%pair_atoms(1, k) - 1)
               call json%add(entry, "reference_element", &
                             trim(element_of(data, term%pair_atoms(1, k))))
               call json%add(entry, "partner_atom", term%pair_atoms(2, k) - 1)
               call json%add(entry, "partner_element", &
                             trim(element_of(data, term%pair_atoms(2, k))))
               call json%add(entry, "bond_index", term%pair_bond_index(k))
               call json%add(entry, "kinetic_bond_order", term%pair_kinetic_bond_order(k))
            end do

            call json%create_array(arr, "orbital_pairs")
            call json%add(term_obj, arr)
            do k = 1, term%rows%n
               call json%create_object(entry, "")
               call json%add(arr, entry)
               if (term%rows%kind(k) == QUAO_ROW_BOND) then
                  call json%add(entry, "kind", "bond")
               else
                  call json%add(entry, "kind", "delocalization")
                  if (term%monomer_of_atom(1, k) == reference) then
                     call json%add(entry, "direction", "reference_to_environment")
                  else
                     call json%add(entry, "direction", "environment_to_reference")
                  end if
               end if
               call json%add(entry, "bond_order", term%rows%bond_order(k))
               call json%add(entry, "kinetic_bond_order", term%rows%kinetic_bond_order(k))
               call json%create_array(ends, "ends")
               call json%add(entry, ends)
               do side = 1, 2
                  call json%create_object(end_obj, "")
                  call json%add(ends, end_obj)
                  call json%add(end_obj, "atom", term%rows%atom(side, k) - 1)
                  call json%add(end_obj, "element", trim(element_of(data, term%rows%atom(side, k))))
                  call json%add(end_obj, "fragment", term%monomer_of_atom(side, k) - 1)
                  call json%add(end_obj, "on_reference", term%monomer_of_atom(side, k) == reference)
                  call json%add(end_obj, "orbital", term%rows%orbital(side, k))
                  call json%add(end_obj, "type", trim(quao_type_name(term%rows%orbital_type(side, k), &
                                                                     term%rows%dominant_l(side, k))))
                  call json%add(end_obj, "occupation", term%rows%occupation(side, k))
                  if (term%rows%partner_atom(side, k) > 0) then
                     call json%add(end_obj, "bonded_to", term%rows%partner_atom(side, k) - 1)
                  end if
               end do
            end do
         end associate
      end do
   end subroutine write_interaction_bonding

   function element_of(data, atom) result(symbol)
      !! Element symbol of system atom `atom`, 1-based; blank without the table
      use mqc_elements, only: element_number_to_symbol
      type(json_output_data_t), intent(in) :: data
      integer, intent(in) :: atom
      character(len=4) :: symbol

      symbol = ""
      if (.not. allocated(data%atomic_numbers)) return
      symbol = element_number_to_symbol(data%atomic_numbers(atom))
   end function element_of

   subroutine write_charges_section(json, parent, data)
      !! Atomic partial charges, per atom, with the scheme that produced them
      !!
      !! The scheme travels with the numbers: two schemes disagree by design, so
      !! a charge without its scheme is not comparable against anything.
      !!
      !! `spin_populations` appears only for an unrestricted reference under
      !! Mulliken. Its absence is meaningful and not a gap: a closed shell has
      !! no spin density, and CHELPG fits a potential the spin density does not
      !! produce.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: section, arr, entry
      integer :: i, natm
      logical :: with_spin

      if (.not. data%has_charges) return
      if (.not. allocated(data%atomic_charges)) return
      natm = size(data%atomic_charges)
      with_spin = allocated(data%spin_populations)
      if (with_spin) with_spin = size(data%spin_populations) == natm

      call json%create_object(section, "atomic_charges")
      call json%add(parent, section)
      call json%add(section, "scheme", trim(data%charge_scheme))
      if (len_trim(data%analysis_density) > 0) then
         call json%add(section, "density", trim(data%analysis_density))
      end if
      ! What the column has to add up to, so a consumer can check rather than
      ! trust. Mulliken satisfies it as a trace identity and CHELPG as the
      ! constraint its fit is solved under, so a mismatch is a bookkeeping bug
      ! and never a property of the molecule.
      call json%add(section, "sum", sum(data%atomic_charges))

      call json%create_array(arr, "atoms")
      call json%add(section, arr)
      do i = 1, natm
         call json%create_object(entry, "")
         call json%add(arr, entry)
         ! Numbered rather than named, as everywhere else here: the payload
         ! carries no element symbols and the order is the input order.
         call json%add(entry, "atom", i)
         call json%add(entry, "charge", data%atomic_charges(i))
         if (with_spin) then
            call json%add(entry, "spin_population", data%spin_populations(i))
         end if
      end do
   end subroutine write_charges_section

   subroutine write_intrinsic_orbitals_section(json, parent, data)
      !! Intrinsic atomic orbital charges and the bond orbitals' atomic shares
      !!
      !! One row per bond orbital, one entry per atom, each row summing to one.
      !! The whole matrix is written: which shares count as a bond is the
      !! reader's threshold to set. An unrestricted reference has two sets,
      !! alpha's under the plain name and beta's beside it, and
      !! `orbital_occupation` says how many electrons a row stands for.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: section
      logical :: unrestricted

      if (.not. data%has_intrinsic_orbitals) return
      if (.not. allocated(data%iao_charges)) return

      call json%create_object(section, "intrinsic_orbitals")
      call json%add(parent, section)
      call json%add(section, "minimal_basis", "minao")
      call json%add(section, "charges", data%iao_charges)
      call json%add(section, "exponent", data%ibo_exponent)
      unrestricted = allocated(data%iao_spin_populations)
      if (unrestricted) call json%add(section, "spin_populations", data%iao_spin_populations)
      call json%add(section, "orbital_occupation", merge(1, 2, unrestricted))
      if (allocated(data%ibo_populations)) then
         call add_orbital_rows("bond_orbital_populations", data%ibo_populations)
      end if
      if (allocated(data%ibo_populations_beta)) then
         call add_orbital_rows("bond_orbital_populations_beta", data%ibo_populations_beta)
      end if

   contains

      subroutine add_orbital_rows(name, populations)
         !! One array per orbital, of its share on each atom
         character(len=*), intent(in) :: name
         real(dp), intent(in) :: populations(:, :)   !! (natoms, n_orb)

         type(json_value), pointer :: arr, row
         integer :: i, iatom

         call json%create_array(arr, name)
         call json%add(section, arr)
         do i = 1, size(populations, 2)
            call json%create_array(row, "")
            call json%add(arr, row)
            do iatom = 1, size(populations, 1)
               call json%add(row, "", populations(iatom, i))
            end do
         end do
      end subroutine add_orbital_rows

   end subroutine write_intrinsic_orbitals_section

   subroutine write_natural_orbitals_section(json, parent, data)
      !! Natural occupations, and the counts read off them
      !!
      !! Every occupation is written, not only the fractional ones: which
      !! orbitals count as active is the reader's decision, and the window
      !! behind `n_fractional` is one convention among several.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: section

      if (.not. data%has_natural_orbitals) return
      if (.not. allocated(data%natural_occupations)) return

      call json%create_object(section, "natural_orbitals")
      call json%add(parent, section)
      call json%add(section, "density", trim(data%natural_orbital_density))
      call json%add(section, "occupations", data%natural_occupations)
      call json%add(section, "unpaired_electrons_linear", data%natural_unpaired_linear)
      call json%add(section, "unpaired_electrons_quadratic", &
                    data%natural_unpaired_quadratic)
      call json%add(section, "n_fractional", data%natural_fractional)
   end subroutine write_natural_orbitals_section

   subroutine write_nmr_section(json, parent, data)
      !! Nuclear magnetic shielding per nucleus, in ppm
      !!
      !! One entry per atom, numbered from one with its element: the
      !! isotropic value and the anisotropy a
      !! spectrum is read from, and the whole tensor as three rows, the row
      !! being the field's direction. The tensor is not symmetric, so the
      !! rows are written as they are and not symmetrised. The two parts are
      !! written beside the total when they were kept; only the total is
      !! independent of the gauge.
      !!
      !! `probes`, when points were asked for, has one entry per point,
      !! numbered from one: where it is in ångström, the same three fields,
      !! and `nics` and `nics_zz`, the negatives of the isotropic value and
      !! of the component along z.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: section, atoms, atom
      real(dp) :: iso, aniso
      integer :: iatom

      if (.not. allocated(data%nmr_shielding)) return
      call json%create_object(section, "nmr_shielding")
      call json%add(parent, section)
      call json%add(section, "units", "ppm")
      call json%add(section, "gauge", "giao")
      call json%create_array(atoms, "atoms")
      call json%add(section, atoms)
      do iatom = 1, size(data%nmr_shielding, 3)
         call shielding_summary(data%nmr_shielding(:, :, iatom), iso, aniso)
         call json%create_object(atom, "")
         call json%add(atoms, atom)
         call json%add(atom, "atom", iatom)
         call json%add(atom, "element", trim(element_of(data, iatom)))
         call json%add(atom, "isotropic", iso)
         call json%add(atom, "anisotropy", aniso)
         call add_tensor(atom, "tensor", data%nmr_shielding(:, :, iatom))
         if (allocated(data%nmr_diamagnetic)) then
            call add_tensor(atom, "diamagnetic", data%nmr_diamagnetic(:, :, iatom))
         end if
         if (allocated(data%nmr_paramagnetic)) then
            call add_tensor(atom, "paramagnetic", data%nmr_paramagnetic(:, :, iatom))
         end if
      end do

      if (.not. (allocated(data%nmr_probes) .and. allocated(data%nmr_probe_shielding))) return
      call json%create_array(atoms, "probes")
      call json%add(section, atoms)
      do iatom = 1, size(data%nmr_probe_shielding, 3)
         call shielding_summary(data%nmr_probe_shielding(:, :, iatom), iso, aniso)
         call json%create_object(atom, "")
         call json%add(atoms, atom)
         call json%add(atom, "probe", iatom)
         call json%add(atom, "position_angstrom", BOHR_TO_ANGSTROM*data%nmr_probes(:, iatom))
         call json%add(atom, "isotropic", iso)
         call json%add(atom, "anisotropy", aniso)
         call json%add(atom, "nics", -iso)
         call json%add(atom, "nics_zz", -data%nmr_probe_shielding(3, 3, iatom))
         call add_tensor(atom, "tensor", data%nmr_probe_shielding(:, :, iatom))
      end do

   contains

      subroutine add_tensor(where, name, tensor)
         !! A 3x3 tensor as three rows
         type(json_value), pointer, intent(in) :: where
         character(len=*), intent(in) :: name
         real(dp), intent(in) :: tensor(3, 3)

         type(json_value), pointer :: rows
         integer :: x

         call json%create_array(rows, name)
         call json%add(where, rows)
         do x = 1, 3
            call json%add(rows, "", tensor(x, :))
         end do
      end subroutine add_tensor
   end subroutine write_nmr_section

   subroutine write_field_gradient_section(json, parent, data)
      !! The electric field gradient at each nucleus
      !!
      !! One entry per atom, numbered from one with its element: the
      !! `tensor` in atomic units as three rows, its `principal` values
      !! `[Vxx, Vyy, Vzz]` ordered by magnitude, and the `asymmetry`
      !! `(Vxx - Vyy)/Vzz`. An element with a quadrupolar isotope also has
      !! `isotope`, `quadrupole_moment_barn` and
      !! `quadrupole_coupling_mhz`, the constant `e Q Vzz / h`; one without
      !! has none of the three.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: section, atoms, atom, rows
      character(len=ISOTOPE_LABEL_LEN) :: label
      real(dp) :: principal(3)
      real(dp) :: asymmetry, moment
      integer :: ia, x

      if (.not. allocated(data%electric_field_gradient)) return
      if (.not. allocated(data%atomic_numbers)) return
      call json%create_object(section, "electric_field_gradient")
      call json%add(parent, section)
      call json%add(section, "units", "atomic units")
      call json%create_array(atoms, "atoms")
      call json%add(section, atoms)
      do ia = 1, size(data%electric_field_gradient, 3)
         call field_gradient_summary(data%electric_field_gradient(:, :, ia), principal, &
                                     asymmetry)
         call json%create_object(atom, "")
         call json%add(atoms, atom)
         call json%add(atom, "atom", ia)
         call json%add(atom, "element", trim(element_of(data, ia)))
         call json%add(atom, "principal", principal)
         call json%add(atom, "asymmetry", asymmetry)
         call quadrupolar_isotope(data%atomic_numbers(ia), label, moment)
         if (len_trim(label) > 0) then
            call json%add(atom, "isotope", trim(label))
            call json%add(atom, "quadrupole_moment_barn", moment)
            call json%add(atom, "quadrupole_coupling_mhz", &
                          quadrupole_coupling_mhz(principal(3), moment))
         end if
         call json%create_array(rows, "tensor")
         call json%add(atom, rows)
         do x = 1, 3
            call json%add(rows, "", data%electric_field_gradient(x, :, ia))
         end do
      end do
   end subroutine write_field_gradient_section

   subroutine write_polarizability_section(json, parent, data)
      !! The `polarizability` section: the static dipole polarizability
      !!
      !! `tensor_bohr3` is the 3 x 3 tensor, rows the dipole component and
      !! columns the field's. `isotropic_bohr3` is a third of its trace and
      !! `anisotropy_bohr3` is
      !! `sqrt(((xx-yy)^2 + (yy-zz)^2 + (zz-xx)^2)/2 + 3 (xy^2 + yz^2 + zx^2))`,
      !! with each off-diagonal element the mean of the two that should be
      !! equal. Written whenever the tensor was computed, by
      !! `properties.polarizability` or as a by-product of Raman activities.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: section, rows
      real(dp) :: a(3, 3)
      real(dp) :: xy, yz, zx
      integer :: x

      if (.not. data%has_polarizability) return
      a = data%polarizability
      xy = 0.5_dp*(a(1, 2) + a(2, 1))
      yz = 0.5_dp*(a(2, 3) + a(3, 2))
      zx = 0.5_dp*(a(3, 1) + a(1, 3))
      call json%create_object(section, "polarizability")
      call json%add(parent, section)
      call json%create_array(rows, "tensor_bohr3")
      call json%add(section, rows)
      do x = 1, 3
         call json%add(rows, "", a(x, :))
      end do
      call json%add(section, "isotropic_bohr3", (a(1, 1) + a(2, 2) + a(3, 3))/3.0_dp)
      call json%add(section, "anisotropy_bohr3", &
                    sqrt(0.5_dp*((a(1, 1) - a(2, 2))**2 + (a(2, 2) - a(3, 3))**2 &
                                 + (a(3, 3) - a(1, 1))**2) + 3.0_dp*(xy**2 + yz**2 + zx**2)))
   end subroutine write_polarizability_section

   subroutine write_coupling_section(json, parent, data)
      !! Indirect nuclear spin-spin couplings
      !!
      !! `atoms` names the isotope each coupling in hertz is quoted for, with
      !! its g factor. `j_hz` and `reduced_1e19_T2_per_J` are square,
      !! symmetric and zero on the diagonal, a row per atom in the order of
      !! `atoms`. The reduced coupling does not depend on the isotopes; an
      !! element with no isotope in the table has zeros in its row of `j_hz`
      !! and a blank `isotope`.
      !!
      !! `terms` lists which of Ramsey's four contributions the two matrices
      !! are the sum of, and `contributions` has the same two matrices for
      !! each of them. A backend that has the Fermi-contact term alone writes
      !! that one name and no `contributions`.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: section, atoms, atom, terms, parts, part
      character(len=ISOTOPE_LABEL_LEN) :: label
      real(dp), allocatable :: g(:)
      integer :: natm, ia, term
      logical :: has(N_COUPLING_TERMS)

      if (.not. allocated(data%spin_spin_coupling)) return
      if (.not. allocated(data%atomic_numbers)) return
      natm = size(data%spin_spin_coupling, 1)
      call json%create_object(section, "spin_spin_coupling")
      call json%add(parent, section)
      has = .false.
      has(COUPLING_FC) = .true.
      if (allocated(data%spin_spin_terms)) has = data%spin_spin_has
      call json%create_array(terms, "terms")
      call json%add(section, terms)
      do term = 1, N_COUPLING_TERMS
         if (has(term)) call json%add(terms, "", trim(COUPLING_TERM_NAMES(term)))
      end do

      allocate (g(natm))
      call json%create_array(atoms, "atoms")
      call json%add(section, atoms)
      do ia = 1, natm
         call nmr_isotope(data%atomic_numbers(ia), label, g(ia))
         call json%create_object(atom, "")
         call json%add(atoms, atom)
         call json%add(atom, "atom", ia)
         call json%add(atom, "element", trim(element_of(data, ia)))
         call json%add(atom, "isotope", trim(label))
         call json%add(atom, "g_factor", g(ia))
      end do

      call add_coupling_matrices(json, section, data%spin_spin_coupling, g)
      if (.not. allocated(data%spin_spin_terms)) return
      call json%create_object(parts, "contributions")
      call json%add(section, parts)
      do term = 1, N_COUPLING_TERMS
         if (.not. has(term)) cycle
         call json%create_object(part, trim(COUPLING_TERM_NAMES(term)))
         call json%add(parts, part)
         call add_coupling_matrices(json, part, data%spin_spin_terms(:, :, term), g)
      end do
   end subroutine write_coupling_section

   subroutine add_coupling_matrices(json, parent, coupling, g)
      !! `j_hz` and `reduced_1e19_T2_per_J` of one reduced coupling matrix
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      real(dp), intent(in) :: coupling(:, :)   !! Reduced, atomic units, (n_atoms, n_atoms)
      real(dp), intent(in) :: g(:)             !! Each atom's g factor, zero with no isotope

      type(json_value), pointer :: hz, reduced
      real(dp), allocatable :: row(:)
      integer :: natm, ia, ib

      natm = size(coupling, 1)
      allocate (row(natm))
      call json%create_array(hz, "j_hz")
      call json%add(parent, hz)
      call json%create_array(reduced, "reduced_1e19_T2_per_J")
      call json%add(parent, reduced)
      do ia = 1, natm
         do ib = 1, natm
            row(ib) = reduced_to_hertz(coupling(ia, ib), g(ia), g(ib))
         end do
         call json%add(hz, "", row)
         do ib = 1, natm
            row(ib) = reduced_to_si(coupling(ia, ib))
         end do
         call json%add(reduced, "", row)
      end do
   end subroutine add_coupling_matrices

   subroutine write_bond_orders_section(json, parent, data)
      !! Bond orders per atom pair, with the valence they sum to
      !!
      !! The scheme travels with the numbers for the same reason it does with
      !! the charges, and here it matters more: "bond order" names at least
      !! three different quantities in this code, and a Mayer order from an
      !! ab initio density is not comparable with a semi-empirical
      !! Wiberg-Mayer one from xTB.
      !!
      !! The whole matrix is written rather than a list of bonded pairs. Where
      !! the line between a weak bond and none falls is the consumer's
      !! question, and a threshold applied here would answer it silently.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: section, arr, row, entry
      integer :: i, j, natm
      logical :: with_valence

      if (.not. data%has_bond_orders) return
      if (.not. allocated(data%bond_orders)) return
      natm = size(data%bond_orders, 1)
      with_valence = allocated(data%bond_order_valences)
      if (with_valence) with_valence = size(data%bond_order_valences) == natm

      call json%create_object(section, "bond_orders")
      call json%add(parent, section)
      call json%add(section, "scheme", trim(data%bond_order_scheme))
      if (len_trim(data%analysis_density) > 0) then
         call json%add(section, "density", trim(data%analysis_density))
      end if
      ! Present only for an assembled matrix, so a reader can tell it from one
      ! calculation's.
      if (data%bond_orders_mbe_level > 0) then
         call json%add(section, "mbe_level", data%bond_orders_mbe_level)
      end if

      ! Row by row, symmetric, zero on the diagonal -- an atom is not bonded
      ! to itself and the diagonal of this matrix is a different quantity.
      call json%create_array(arr, "matrix")
      call json%add(section, arr)
      do i = 1, natm
         call json%create_array(row, "")
         call json%add(arr, row)
         do j = 1, natm
            call json%add(row, "", data%bond_orders(i, j))
         end do
      end do

      if (.not. with_valence) return
      call json%create_array(arr, "atoms")
      call json%add(section, arr)
      do i = 1, natm
         call json%create_object(entry, "")
         call json%add(arr, entry)
         call json%add(entry, "atom", i)
         call json%add(entry, "valence", data%bond_order_valences(i))
      end do
   end subroutine write_bond_orders_section

   subroutine write_quao_bond_index_section(json, parent, data)
      !! The quasi-atomic bonding analysis's atom-pair matrices
      !!
      !! The bond index is the Wiberg-style one: the sum of squared bond orders
      !! between the quasi-atomic orbitals of two atoms. Written whole, as the
      !! Mayer matrix is, so the threshold a bond is read off at is the
      !! reader's. The kinetic bond order goes beside it when it is one
      !! calculation's; an assembled run expands the index only.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: section

      if (.not. allocated(data%quao_bond_index)) return

      call json%create_object(section, "quao_bond_index")
      call json%add(parent, section)
      call json%add(section, "analysis", "gms_quao")
      if (data%quao_mbe_level > 0) call json%add(section, "mbe_level", data%quao_mbe_level)
      call add_square_matrix(json, section, "matrix", data%quao_bond_index)
      if (allocated(data%quao_kinetic_bond_order)) then
         call add_square_matrix(json, section, "kinetic_bond_order_kcal_mol", &
                                data%quao_kinetic_bond_order)
      end if
   end subroutine write_quao_bond_index_section

   subroutine add_square_matrix(json, parent, name, matrix)
      !! An (n, n) matrix as an array of its rows
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      character(len=*), intent(in) :: name
      real(dp), intent(in) :: matrix(:, :)

      type(json_value), pointer :: arr, row
      integer :: i, j

      call json%create_array(arr, name)
      call json%add(parent, arr)
      do i = 1, size(matrix, 1)
         call json%create_array(row, "")
         call json%add(arr, row)
         do j = 1, size(matrix, 2)
            call json%add(row, "", matrix(i, j))
         end do
      end do
   end subroutine add_square_matrix

   subroutine write_fukui_section(json, parent, data)
      !! Where the molecule reacts, per atom, for something other than a reader
      !!
      !! Emitted per atom rather than reduced to a most-reactive site: which
      !! index to rank on depends on the reaction being asked about -- `f+` for
      !! an incoming nucleophile, `f-` for an electrophile, the dual descriptor
      !! to tell the two kinds of site apart.
      !!
      !! `anion_bound` travels with the numbers. When it is false the `f_plus`
      !! column describes an orbital the basis invented rather than a real
      !! anion, and nothing about the values themselves says so -- a consumer
      !! sorting on `f_plus` would rank sites confidently off a fiction.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: section, arr, entry
      integer :: i, natm

      if (.not. data%has_fukui) return
      if (.not. allocated(data%fukui_plus)) return
      natm = size(data%fukui_plus)

      call json%create_object(section, "fukui")
      call json%add(parent, section)
      call json%add(section, "population_scheme", trim(data%fukui_scheme))
      call json%add(section, "ionisation_potential", data%fukui_ip)
      call json%add(section, "electron_affinity", data%fukui_ea)
      call json%add(section, "chemical_potential", -0.5_dp*(data%fukui_ip + data%fukui_ea))
      call json%add(section, "hardness", data%fukui_hardness)
      call json%add(section, "electrophilicity", data%fukui_electrophilicity)
      call json%add(section, "anion_bound", data%fukui_anion_bound)

      call json%create_array(arr, "atoms")
      call json%add(section, arr)
      do i = 1, natm
         call json%create_object(entry, "")
         call json%add(arr, entry)
         ! Numbered rather than named: the payload carries no element symbols
         ! and the order is the input order.
         call json%add(entry, "atom", i)
         call json%add(entry, "f_plus", data%fukui_plus(i))
         call json%add(entry, "f_minus", data%fukui_minus(i))
         call json%add(entry, "f_zero", &
                       0.5_dp*(data%fukui_plus(i) + data%fukui_minus(i)))
         call json%add(entry, "dual", data%fukui_dual(i))
      end do
   end subroutine write_fukui_section

   subroutine write_excited_states_section(json, parent, data)
      !! The linear-response spectrum, one object per root
      !!
      !! Per state rather than as parallel arrays: a consumer picking the
      !! brightest state, or the lowest triplet, needs the energy, the spin and
      !! the strength of one root together, and parallel arrays make that a
      !! join the reader has to get right.
      !!
      !! `oscillator_strength` is the length gauge and
      !! `oscillator_strength_velocity` the velocity one; the two agree only
      !! in a complete basis, and both are written because the gap between
      !! them is a statement about the basis. `transition_dipole` and
      !! `transition_velocity` are the moments those came from, in atomic
      !! units, the first measured from `dipole_origin_bohr` on the section.
      !!
      !! `total_energy_hartree` is the state's own total energy rather than
      !! its excitation: a consumer plotting a state against the ground state
      !! would otherwise have to find the reference energy elsewhere in the
      !! document and add it, and for a fragment there is more than one.
      !!
      !! The excitation energy appears twice, in Hartree and in eV. Hartree is
      !! the internal unit and what a cross-code comparison uses; eV is what a
      !! spectrum is read in, and a consumer converting it itself is a place
      !! for the conversion factor to be wrong.
      ! TODO(mqc): only the unfragmented and vibrational writers call this, so
      ! a fragmented run's spectra are carried through all six MPI routines in
      ! `mqc_result_types` and then dropped. No result is lost today -- no
      ! backend fills those arrays yet, and the reader refuses a fragmented
      ! deck asking for excited states once the solver lands -- so this is
      ! plumbing ahead of a feature. Whatever lifts that refusal has to add
      ! the fragmented writer with it.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: section, arr, entry, dip_arr, origin_arr
      integer :: i, n_states, comp

      if (.not. data%has_excited_states) return
      if (.not. allocated(data%excitation_energies)) return
      n_states = size(data%excitation_energies)

      call json%create_object(section, "excited_states")
      call json%add(parent, section)
      call json%add(section, "n_states", n_states)
      call json%add(section, "method", trim(data%excited_method))
      call json%add(section, "spin", trim(data%excited_spin))
      if (allocated(data%transition_dipole_origin)) then
         call json%create_array(origin_arr, "dipole_origin_bohr")
         call json%add(section, origin_arr)
         do comp = 1, size(data%transition_dipole_origin)
            call json%add(origin_arr, "", data%transition_dipole_origin(comp))
         end do
      end if

      call json%create_array(arr, "states")
      call json%add(section, arr)
      do i = 1, n_states
         call json%create_object(entry, "")
         call json%add(arr, entry)
         ! Numbered from one in the order the solver converged them, which is
         ! ascending in energy.
         call json%add(entry, "state", i)
         call json%add(entry, "spin", state_spin_label(data, i))
         call json%add(entry, "excitation_energy_hartree", data%excitation_energies(i))
         call json%add(entry, "excitation_energy_ev", &
                       data%excitation_energies(i)*HARTREE_TO_EV)
         ! Length as well as allocation, the way `state_spin_label` tests it.
         ! These arrays are filled together by the solver, but they reach this
         ! writer through the MPI reducers, and a short one would be read past
         ! its end rather than left out.
         if (allocated(data%excited_total_energies) .and. &
             size(data%excited_total_energies) >= n_states) then
            call json%add(entry, "total_energy_hartree", &
                          data%excited_total_energies(i))
         end if
         if (allocated(data%oscillator_strengths) .and. &
             size(data%oscillator_strengths) >= n_states) then
            call json%add(entry, "oscillator_strength", data%oscillator_strengths(i))
         end if
         if (allocated(data%oscillator_strengths_velocity) .and. &
             size(data%oscillator_strengths_velocity) >= n_states) then
            call json%add(entry, "oscillator_strength_velocity", &
                          data%oscillator_strengths_velocity(i))
         end if
         if (allocated(data%transition_dipoles) .and. &
             size(data%transition_dipoles, 2) >= n_states) then
            call json%create_array(dip_arr, "transition_dipole")
            call json%add(entry, dip_arr)
            do comp = 1, 3
               call json%add(dip_arr, "", data%transition_dipoles(comp, i))
            end do
         end if
         if (allocated(data%transition_velocities) .and. &
             size(data%transition_velocities, 2) >= n_states) then
            call json%create_array(dip_arr, "transition_velocity")
            call json%add(entry, dip_arr)
            do comp = 1, 3
               call json%add(dip_arr, "", data%transition_velocities(comp, i))
            end do
         end if
         if (allocated(data%nto_leading_weight) .and. &
             size(data%nto_leading_weight) >= n_states) then
            call json%add(entry, "nto_leading_weight", data%nto_leading_weight(i))
         end if
         if (allocated(data%excited_spin_square) .and. &
             size(data%excited_spin_square) >= n_states) then
            call json%add(entry, "spin_square", data%excited_spin_square(i))
         end if
      end do
      call write_spin_orbit_section(json, section, data)
   end subroutine write_excited_states_section

   subroutine write_spin_orbit_section(json, parent, data)
      !! The spin-orbit coupling of the roots, when it was asked for
      !!
      !! `singlet_states` and `triplet_states` are the numbers of those roots
      !! in `states`. A coupling is `sqrt(sum_M |<S|H_SO|T,M>|^2)` over the
      !! triplet's three components, in cm^-1, the form that does not depend
      !! on the phase given to each state: `ground_triplet_cm1` one per
      !! triplet, `singlet_triplet_cm1` one row per singlet. `levels` are the
      !! eigenstates of the spin-free energies plus the coupling, ascending:
      !! `energy_hartree` is measured from the spin-free ground state, so the
      !! first is the ground state's own shift, and `excitation_energy_ev`
      !! from the lowest level. `oscillator_strength` is from the lowest
      !! level, length gauge.
      !!
      !! `phosphorescence` names the lowest triplet among the roots and the
      !! 3g levels its components went to, ascending, for a lowest triplet of
      !! spatial degeneracy g (two for a 3-Pi). Each sublevel has its Einstein
      !! coefficient in vacuum, `radiative_rate_s1`, and its inverse when that
      !! is not zero; `average_rate_s1` is their mean and `average_lifetime_s`
      !! its inverse, the lifetime with the 3g sublevels equally populated.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: section, arr, row, entry, phos
      integer :: i, m, k
      real(dp) :: rate

      if (.not. allocated(data%soc_level_energies)) return
      call json%create_object(section, "spin_orbit")
      call json%add(parent, section)
      call json%add(section, "operator", trim(data%spin_orbit_operator))
      call json%add(section, "singlet_states", data%soc_singlet_states)
      call json%add(section, "triplet_states", data%soc_triplet_states)
      call json%add(section, "ground_triplet_cm1", data%soc_ground_triplet*HARTREE_TO_CM1)
      call json%create_array(arr, "singlet_triplet_cm1")
      call json%add(section, arr)
      do m = 1, size(data%soc_singlet_triplet, 1)
         call json%create_array(row, "")
         call json%add(arr, row)
         do i = 1, size(data%soc_singlet_triplet, 2)
            call json%add(row, "", data%soc_singlet_triplet(m, i)*HARTREE_TO_CM1)
         end do
      end do
      call json%create_array(arr, "levels")
      call json%add(section, arr)
      do i = 1, size(data%soc_level_energies)
         call json%create_object(entry, "")
         call json%add(arr, entry)
         call json%add(entry, "level", i)
         call json%add(entry, "energy_hartree", data%soc_level_energies(i))
         call json%add(entry, "excitation_energy_ev", &
                       (data%soc_level_energies(i) - data%soc_level_energies(1))*HARTREE_TO_EV)
         call json%add(entry, "singlet_weight", data%soc_level_singlet_weight(i))
         if (allocated(data%soc_level_oscillator_strength)) then
            call json%add(entry, "oscillator_strength", data%soc_level_oscillator_strength(i))
         end if
      end do

      if (.not. allocated(data%soc_level_oscillator_strength)) return
      call json%create_object(phos, "phosphorescence")
      call json%add(section, phos)
      call json%add(phos, "lowest_triplet", data%soc_lowest_triplet)
      call json%create_array(arr, "sublevels")
      call json%add(phos, arr)
      do k = 1, size(data%soc_phosphorescence_levels)
         i = data%soc_phosphorescence_levels(k)
         rate = data%soc_phosphorescence_rates(k)
         call json%create_object(entry, "")
         call json%add(arr, entry)
         call json%add(entry, "level", i)
         call json%add(entry, "excitation_energy_ev", &
                       (data%soc_level_energies(i) - data%soc_level_energies(1))*HARTREE_TO_EV)
         call json%add(entry, "triplet_weight", data%soc_phosphorescence_weight(k))
         call json%add(entry, "oscillator_strength", data%soc_level_oscillator_strength(i))
         call json%add(entry, "radiative_rate_s1", rate)
         if (rate > 0.0_dp) call json%add(entry, "radiative_lifetime_s", 1.0_dp/rate)
      end do
      call json%add(phos, "average_rate_s1", sum(data%soc_phosphorescence_rates) &
                    /real(size(data%soc_phosphorescence_rates), dp))
      if (data%soc_phosphorescence_lifetime > 0.0_dp) then
         call json%add(phos, "average_lifetime_s", data%soc_phosphorescence_lifetime)
      end if
   end subroutine write_spin_orbit_section

   subroutine write_mcscf_states_section(json, parent, data)
      !! State-averaged CASSCF: every root, its `<S^2>`, its weight and,
      !! off a Gradient driver, its own analytic gradient
      !!
      !! `total_energy` on the parent object, and the top-level `gradient`
      !! written beside it when the run asked for one, are `E_SA = sum_J
      !! weight(J) * energy(J)` and `dE_SA/dR` -- not any one root's own
      !! energy or gradient.
      !!
      !! A root's own gradient and gradient norm are added only for the roots
      !! named in `mcscf_gradient_roots` (`keywords.mcscf.gradient_roots`).
      !! `gradient_differences` follows with `g_i - g_j` for every pair `i <
      !! j` among those same roots -- what a conical-intersection search or a
      !! surface-hopping trajectory reads to find where two surfaces come
      !! close.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: section, arr, entry, diff_arr, diff_entry
      type(json_value), pointer :: state_pair
      integer :: i, n_states, n_roots, ir, jr
      real(dp), allocatable :: diff(:, :)

      if (.not. data%has_mcscf_states) return
      if (.not. allocated(data%mcscf_state_energies)) return
      n_states = size(data%mcscf_state_energies)

      call json%create_object(section, "mcscf_states")
      call json%add(parent, section)
      call json%add(section, "n_states", n_states)
      call json%add(section, "e_sa_hartree", data%total_energy)

      n_roots = 0
      if (allocated(data%mcscf_gradient_roots)) n_roots = size(data%mcscf_gradient_roots)

      call json%create_array(arr, "states")
      call json%add(section, arr)
      do i = 1, n_states
         call json%create_object(entry, "")
         call json%add(arr, entry)
         ! Numbered from one, ascending in energy -- the order the CI
         ! converged them and `weights`/`n_states` were given in.
         call json%add(entry, "state", i)
         call json%add(entry, "energy_hartree", data%mcscf_state_energies(i))
         if (allocated(data%mcscf_state_spins) .and. &
             size(data%mcscf_state_spins) >= n_states) then
            call json%add(entry, "s2", data%mcscf_state_spins(i))
         end if
         if (allocated(data%mcscf_state_weights) .and. &
             size(data%mcscf_state_weights) >= n_states) then
            call json%add(entry, "weight", data%mcscf_state_weights(i))
         end if
         do ir = 1, n_roots
            if (data%mcscf_gradient_roots(ir) == i) then
               call add_gradient(json, entry, data%mcscf_state_gradients(:, :, ir))
               exit
            end if
         end do
      end do

      ! Only the differences need two roots. The couplings are independent of
      ! them: `nac_pairs` may name a pair whose roots `gradient_roots` left out.
      if (n_roots >= 2) then
         call json%create_array(diff_arr, "gradient_differences")
         call json%add(section, diff_arr)
         do ir = 1, n_roots
            do jr = ir + 1, n_roots
               call json%create_object(diff_entry, "")
               call json%add(diff_arr, diff_entry)
               call json%create_array(state_pair, "states")
               call json%add(diff_entry, state_pair)
               call json%add(state_pair, "", data%mcscf_gradient_roots(ir))
               call json%add(state_pair, "", data%mcscf_gradient_roots(jr))
               diff = data%mcscf_state_gradients(:, :, ir) - data%mcscf_state_gradients(:, :, jr)
               call add_gradient(json, diff_entry, diff)
            end do
         end do
      end if

      call write_mcscf_nac_section(json, section, data)
   end subroutine write_mcscf_states_section

   subroutine write_mcscf_nac_section(json, parent, data)
      !! `nonadiabatic_couplings`: one entry per pair in `mcscf_nac_pairs`
      !! (`keywords.mcscf.nac_pairs`), from `czt_sa_casscf_nacs`. `coupling`
      !! is `d_IJ` (1/Bohr), `interstate_coupling` is `h_IJ = (E_J-E_I) d_IJ`
      !! (Hartree/Bohr, always including the CSF term -- no keyword turns it
      !! off; subtract `csf_term` for PySCF's `use_etfs=True` numbers),
      !! `csf_term` is that CSF piece alone (Hartree/Bohr), and `energy_difference` is
      !! `E_J - E_I` in Hartree -- `mqc_czt_sa_nac`'s conventions exactly.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: nac_arr, nac_entry, nac_pair
      integer :: n_pairs, ip

      if (.not. allocated(data%mcscf_nac_pairs)) return
      n_pairs = size(data%mcscf_nac_pairs, 2)
      if (n_pairs < 1) return

      call json%create_array(nac_arr, "nonadiabatic_couplings")
      call json%add(parent, nac_arr)
      do ip = 1, n_pairs
         call json%create_object(nac_entry, "")
         call json%add(nac_arr, nac_entry)
         call json%create_array(nac_pair, "states")
         call json%add(nac_entry, nac_pair)
         call json%add(nac_pair, "", data%mcscf_nac_pairs(1, ip))
         call json%add(nac_pair, "", data%mcscf_nac_pairs(2, ip))
         call json%add(nac_entry, "energy_difference_hartree", data%mcscf_nac_energy_diff(ip))
         call add_vector_field(json, nac_entry, "coupling", data%mcscf_nac_couplings(:, :, ip))
         call json%add(nac_entry, "coupling_units", "1/bohr")
         call add_vector_field(json, nac_entry, "interstate_coupling", &
                               data%mcscf_nac_interstate(:, :, ip))
         call json%add(nac_entry, "interstate_coupling_units", "hartree/bohr")
         call add_vector_field(json, nac_entry, "csf_term", data%mcscf_nac_csf(:, :, ip))
         call json%add(nac_entry, "csf_term_units", "hartree/bohr")
      end do
   end subroutine write_mcscf_nac_section

   pure function state_spin_label(data, i) result(label)
      !! The `STATE_SPIN_*` code of state `i` as the word a reader expects
      !!
      !! "unrestricted" where the reference is one and its roots are not spin
      !! eigenstates, and "unknown" where nothing assigned a spin at all. Never
      !! a guess: a label invented here would be believed.
      type(json_output_data_t), intent(in) :: data
      integer, intent(in) :: i
      character(len=:), allocatable :: label

      label = "unknown"
      if (.not. allocated(data%state_spin)) return
      if (i > size(data%state_spin)) return
      select case (data%state_spin(i))
      case (STATE_SPIN_SINGLET)
         label = "singlet"
      case (STATE_SPIN_TRIPLET)
         label = "triplet"
      case (STATE_SPIN_UNRESTRICTED)
         label = "unrestricted"
      case (STATE_SPIN_SPIN_FLIP)
         label = "spin-flip"
      case default
         ! STATE_SPIN_UNKNOWN, and anything a later spin treatment adds
         ! without teaching this routine about it. The initialiser above
         ! already holds the right answer.
      end select
   end function state_spin_label

   subroutine write_stability_section(json, parent, data)
      !! Whether the reference is a minimum, for something other than a reader
      !!
      !! `stable` is the answer and the rest is provenance. `lowest_curvature`
      !! is emitted only when it exists, rather than as a zero: a zero written
      !! into the field unconditionally would read as a reference sitting
      !! exactly on the edge -- the one value that would most alarm whoever is
      !! reading this. `curvature_known` says which case it is, because a
      !! consumer that only looks for the key cannot tell an absent number
      !! from a missing feature.
      !!
      !! `rotations` is the size of the space that was searched, which is what
      !! makes the verdict checkable: a stability analysis over the wrong space
      !! is the failure mode that looks like success.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: section

      if (.not. data%has_stability) return

      call json%create_object(section, "stability")
      call json%add(parent, section)
      call json%add(section, "stable", data%stability_stable)
      call json%add(section, "curvature_known", data%stability_has_curvature)
      if (data%stability_has_curvature) then
         call json%add(section, "lowest_curvature", data%stability_curvature)
      end if
      call json%add(section, "rotations", data%stability_rotations)
      ! Said out loud rather than implied, because "stable" on its own reads
      ! as a stronger claim than the matrix supports.
      call json%add(section, "wrt", "real closed-shell orbital rotations")
   end subroutine write_stability_section

   subroutine write_unconverged_section(json, parent, data)
      !! The fragments whose SCF failed, in a form a follow-up job can be built from
      !!
      !! Written whenever the method reports convergence at all, **including
      !! when nothing failed**: a `count` of zero is a statement, so a consumer
      !! reads a missing section as "no information" rather than "all good".
      !!
      !! Each entry carries the monomers the fragment was built from, so a
      !! dimer can be reconstructed without reading back the per-fragment
      !! table -- which for a large run is a separate CSV of millions of rows.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: section, arr, entry
      integer, allocatable :: members(:)
      integer(int64) :: i
      integer :: level

      if (.not. allocated(data%unconverged_ids)) return

      call json%create_object(section, "unconverged")
      call json%add(parent, section)
      call json%add(section, "count", int(size(data%unconverged_ids)))

      call json%create_array(arr, "fragments")
      call json%add(section, arr)
      do i = 1_int64, int(size(data%unconverged_ids), int64)
         call json%create_object(entry, "")
         call json%add(arr, entry)
         call json%add(entry, "id", int(data%unconverged_ids(i)))
         ! Zero-padded in storage, so the real membership is the non-zero part
         ! and the level is how many of those there are.
         members = pack(data%unconverged_monomers(i, :), &
                        data%unconverged_monomers(i, :) > 0)
         level = size(members)
         call json%add(entry, "level", level)
         call json%add(entry, "monomers", members)
         if (allocated(data%unconverged_deltas)) then
            call json%add(entry, "delta_energy", data%unconverged_deltas(i))
         end if
      end do

      ! How much of the total rests on fragments that never converged.
      if (size(data%unconverged_ids) > 0 .and. allocated(data%unconverged_deltas)) then
         ! Signed, because the failures are a subset of a sum with cancellation
         ! in it. The largest single one is given beside it, since a net near
         ! zero can still be two large terms that happen to oppose.
         call json%add(section, "energy_at_stake", sum(data%unconverged_deltas))
         call json%add(section, "largest_contribution", &
                       maxval(abs(data%unconverged_deltas)))
      end if

      ! Failures cluster on their cause, so the monomers that keep appearing are
      ! the short list worth looking at. Four hundred failed dimers sharing one
      ! monomer is one bad monomer.
      if (allocated(data%culprit_monomers)) then
         if (size(data%culprit_monomers) > 0) then
            call json%create_array(arr, "monomers_involved")
            call json%add(section, arr)
            do i = 1_int64, int(size(data%culprit_monomers), int64)
               call json%create_object(entry, "")
               call json%add(arr, entry)
               call json%add(entry, "monomer", data%culprit_monomers(i))
               call json%add(entry, "fragments", int(data%culprit_counts(i)))
            end do
         end if
      end if
   end subroutine write_unconverged_section

   subroutine write_pie_section(json, main_obj, data)
      !! The inclusion-exclusion terms of a GMBE run, under `pie_terms`
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: main_obj
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: pie_obj, terms_arr, term_obj
      integer :: max_atoms, n_atoms
      integer(int64) :: i, n_nonzero_terms
      integer, allocatable :: atom_indices(:)

      ! Count non-zero coefficient terms
      if (allocated(data%pie_coefficients)) then
         n_nonzero_terms = count(data%pie_coefficients(1:data%n_pie_terms) /= 0)
      else
         n_nonzero_terms = 0
      end if

      ! PIE terms section
      call json%create_object(pie_obj, "pie_terms")
      call json%add(main_obj, pie_obj)
      call json%add(pie_obj, "count", int(n_nonzero_terms))

      call json%create_array(terms_arr, "terms")
      call json%add(pie_obj, terms_arr)

      if (allocated(data%pie_atom_sets) .and. allocated(data%pie_coefficients) .and. &
          allocated(data%pie_energies)) then
         max_atoms = size(data%pie_atom_sets, 1)

         do i = 1_int64, data%n_pie_terms
            if (data%pie_coefficients(i) == 0) cycle

            call json%create_object(term_obj, "")
            call json%add(terms_arr, term_obj)

            ! Atoms until the negative sentinel. The bound and the sentinel are
            ! tested in separate statements on purpose: Fortran does not promise
            ! to short-circuit `.and.`, so writing both in one condition lets the
            ! compiler read `pie_atom_sets(max_atoms + 1, i)` on the last pass of
            ! a full set -- one element past the column, which `-fcheck=bounds`
            ! traps and a release build reads out of the next column in silence.
            n_atoms = 0
            do while (n_atoms < max_atoms)
               if (data%pie_atom_sets(n_atoms + 1, i) < 0) exit
               n_atoms = n_atoms + 1
            end do

            allocate (atom_indices(n_atoms))
            atom_indices = data%pie_atom_sets(1:n_atoms, i)
            call json%add(term_obj, "atom_indices", atom_indices)
            deallocate (atom_indices)

            call json%add(term_obj, "coefficient", data%pie_coefficients(i))
            call json%add(term_obj, "energy", data%pie_energies(i))
            call json%add(term_obj, "weighted_energy", real(data%pie_coefficients(i), dp)*data%pie_energies(i))
         end do
      end if
   end subroutine write_pie_section

   subroutine write_vibrational_section(json, main_obj, data)
      !! The `vibrational_analysis` and `thermochemistry` objects of a Hessian run
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: main_obj
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: vib_obj, thermo_obj
      type(json_value), pointer :: moi_obj, rot_obj, pf_obj, contrib_obj, table_obj
      type(json_value), pointer :: trans_obj, rot_contrib, vib_contrib, elec_obj
      type(json_value), pointer :: vib_row, rot_row, int_row, tr_row, tot_row
      type(json_value), pointer :: thermal_obj, total_e_obj, pol_rows
      integer :: ipol
      real(dp) :: pV_cal, H_vib_cal, H_rot_cal, H_trans_cal, H_total_cal
      real(dp) :: Cv_total, S_total, S_total_J, H_int_cal, Cv_int, S_int, S_int_J, Cp_trans

      ! Vibrational analysis section
      call json%create_object(vib_obj, "vibrational_analysis")
      call json%add(main_obj, vib_obj)
      if (allocated(data%frequencies)) then
         call json%add(vib_obj, "n_modes", size(data%frequencies))
         call json%add(vib_obj, "frequencies_cm1", data%frequencies)
      end if
      if (allocated(data%reduced_masses)) then
         call json%add(vib_obj, "reduced_masses_amu", data%reduced_masses)
      end if
      if (allocated(data%force_constants)) then
         call json%add(vib_obj, "force_constants_mdyne_ang", data%force_constants)
      end if
      if (allocated(data%raman_activities)) then
         call json%add(vib_obj, "raman_activities_A4_amu", data%raman_activities)
      end if
      if (allocated(data%raman_depolarization)) then
         call json%add(vib_obj, "raman_depolarization_ratios", data%raman_depolarization)
      end if
      if (data%has_polarizability) then
         call json%create_array(pol_rows, "polarizability_bohr3")
         call json%add(vib_obj, pol_rows)
         do ipol = 1, 3
            call json%add(pol_rows, "", data%polarizability(ipol, :))
         end do
      end if
      if (data%has_ir_intensities .and. allocated(data%ir_intensities)) then
         call json%add(vib_obj, "ir_intensities_km_mol", data%ir_intensities)
      end if

      ! Thermochemistry section
      call json%create_object(thermo_obj, "thermochemistry")
      call json%add(main_obj, thermo_obj)

      ! Conditions
      call json%add(thermo_obj, "temperature_K", data%thermo%temperature)
      call json%add(thermo_obj, "pressure_atm", data%thermo%pressure)
      call json%add(thermo_obj, "molecular_mass_amu", data%thermo%total_mass)
      call json%add(thermo_obj, "symmetry_number", data%thermo%symmetry_number)
      call json%add(thermo_obj, "spin_multiplicity", data%thermo%spin_multiplicity)
      call json%add(thermo_obj, "is_linear", data%thermo%is_linear)
      call json%add(thermo_obj, "is_atom", data%thermo%is_atom)
      call json%add(thermo_obj, "n_real_frequencies", data%thermo%n_real_freqs)
      call json%add(thermo_obj, "n_imaginary_frequencies", data%thermo%n_imag_freqs)

      ! Moments of inertia
      call json%create_object(moi_obj, "moments_of_inertia_amu_ang2")
      call json%add(thermo_obj, moi_obj)
      call json%add(moi_obj, "Ia", data%thermo%moments(1))
      call json%add(moi_obj, "Ib", data%thermo%moments(2))
      call json%add(moi_obj, "Ic", data%thermo%moments(3))

      ! Rotational constants
      call json%create_object(rot_obj, "rotational_constants_GHz")
      call json%add(thermo_obj, rot_obj)
      call json%add(rot_obj, "A", data%thermo%rot_const(1))
      call json%add(rot_obj, "B", data%thermo%rot_const(2))
      call json%add(rot_obj, "C", data%thermo%rot_const(3))

      ! Partition functions
      call json%create_object(pf_obj, "partition_functions")
      call json%add(thermo_obj, pf_obj)
      call json%add(pf_obj, "translational", data%thermo%q_trans)
      call json%add(pf_obj, "rotational", data%thermo%q_rot)
      call json%add(pf_obj, "vibrational", data%thermo%q_vib)

      ! Thermodynamic contributions
      call json%create_object(contrib_obj, "contributions")
      call json%add(thermo_obj, contrib_obj)

      call json%create_object(trans_obj, "translational")
      call json%add(contrib_obj, trans_obj)
      call json%add(trans_obj, "energy_hartree", data%thermo%E_trans)
      call json%add(trans_obj, "entropy_cal_mol_K", data%thermo%S_trans)
      call json%add(trans_obj, "Cv_cal_mol_K", data%thermo%Cv_trans)

      call json%create_object(rot_contrib, "rotational")
      call json%add(contrib_obj, rot_contrib)
      call json%add(rot_contrib, "energy_hartree", data%thermo%E_rot)
      call json%add(rot_contrib, "entropy_cal_mol_K", data%thermo%S_rot)
      call json%add(rot_contrib, "Cv_cal_mol_K", data%thermo%Cv_rot)

      call json%create_object(vib_contrib, "vibrational")
      call json%add(contrib_obj, vib_contrib)
      call json%add(vib_contrib, "energy_hartree", data%thermo%E_vib)
      call json%add(vib_contrib, "entropy_cal_mol_K", data%thermo%S_vib)
      call json%add(vib_contrib, "Cv_cal_mol_K", data%thermo%Cv_vib)

      call json%create_object(elec_obj, "electronic")
      call json%add(contrib_obj, elec_obj)
      call json%add(elec_obj, "energy_hartree", data%thermo%E_elec)
      call json%add(elec_obj, "entropy_cal_mol_K", data%thermo%S_elec)

      ! Contribution table
      pV_cal = R_CALMOLK*data%thermo%temperature
      H_vib_cal = data%thermo%E_vib*HARTREE_TO_CALMOL
      H_rot_cal = data%thermo%E_rot*HARTREE_TO_CALMOL
      H_trans_cal = data%thermo%E_trans*HARTREE_TO_CALMOL + pV_cal
      H_total_cal = H_vib_cal + H_rot_cal + H_trans_cal
      H_int_cal = H_vib_cal + H_rot_cal
      Cp_trans = data%thermo%Cv_trans + R_CALMOLK
      Cv_int = data%thermo%Cv_vib + data%thermo%Cv_rot
      Cv_total = Cp_trans + data%thermo%Cv_rot + data%thermo%Cv_vib
      S_int = data%thermo%S_vib + data%thermo%S_rot
      S_int_J = S_int*CAL_TO_J
      S_total = data%thermo%S_trans + data%thermo%S_rot + data%thermo%S_vib + data%thermo%S_elec
      S_total_J = S_total*CAL_TO_J

      call json%create_object(table_obj, "contribution_table")
      call json%add(thermo_obj, table_obj)

      call json%create_object(vib_row, "VIB")
      call json%add(table_obj, vib_row)
      call json%add(vib_row, "H_cal_mol", H_vib_cal)
      call json%add(vib_row, "Cp_cal_mol_K", data%thermo%Cv_vib)
      call json%add(vib_row, "S_cal_mol_K", data%thermo%S_vib)
      call json%add(vib_row, "S_J_mol_K", data%thermo%S_vib*CAL_TO_J)

      call json%create_object(rot_row, "ROT")
      call json%add(table_obj, rot_row)
      call json%add(rot_row, "H_cal_mol", H_rot_cal)
      call json%add(rot_row, "Cp_cal_mol_K", data%thermo%Cv_rot)
      call json%add(rot_row, "S_cal_mol_K", data%thermo%S_rot)
      call json%add(rot_row, "S_J_mol_K", data%thermo%S_rot*CAL_TO_J)

      call json%create_object(int_row, "INT")
      call json%add(table_obj, int_row)
      call json%add(int_row, "H_cal_mol", H_int_cal)
      call json%add(int_row, "Cp_cal_mol_K", Cv_int)
      call json%add(int_row, "S_cal_mol_K", S_int)
      call json%add(int_row, "S_J_mol_K", S_int_J)

      call json%create_object(tr_row, "TR")
      call json%add(table_obj, tr_row)
      call json%add(tr_row, "H_cal_mol", H_trans_cal)
      call json%add(tr_row, "Cp_cal_mol_K", Cp_trans)
      call json%add(tr_row, "S_cal_mol_K", data%thermo%S_trans)
      call json%add(tr_row, "S_J_mol_K", data%thermo%S_trans*CAL_TO_J)

      call json%create_object(tot_row, "TOT")
      call json%add(table_obj, tot_row)
      call json%add(tot_row, "H_cal_mol", H_total_cal)
      call json%add(tot_row, "Cp_cal_mol_K", Cv_total)
      call json%add(tot_row, "S_cal_mol_K", S_total)
      call json%add(tot_row, "S_J_mol_K", S_total_J)

      ! Zero-point energy
      call json%add(thermo_obj, "zero_point_energy_hartree", data%thermo%zpe_hartree)
      call json%add(thermo_obj, "zero_point_energy_kcal_mol", data%thermo%zpe_kcalmol)

      ! Thermal corrections
      call json%create_object(thermal_obj, "thermal_corrections_hartree")
      call json%add(thermo_obj, thermal_obj)
      call json%add(thermal_obj, "to_energy", data%thermo%thermal_correction_energy)
      call json%add(thermal_obj, "to_enthalpy", data%thermo%thermal_correction_enthalpy)
      call json%add(thermal_obj, "to_gibbs", data%thermo%thermal_correction_gibbs)

      ! Total energies
      call json%create_object(total_e_obj, "total_energies_hartree")
      call json%add(thermo_obj, total_e_obj)
      call json%add(total_e_obj, "electronic", data%total_energy)
      call json%add(total_e_obj, "electronic_plus_zpe", data%total_energy + data%thermo%zpe_hartree)
      call json%add(total_e_obj, "electronic_plus_thermal_E", data%total_energy + data%thermo%thermal_correction_energy)
      call json%add(total_e_obj, "electronic_plus_thermal_H", data%total_energy + data%thermo%thermal_correction_enthalpy)
      call json%add(total_e_obj, "electronic_plus_thermal_G", data%total_energy + data%thermo%thermal_correction_gibbs)
   end subroutine write_vibrational_section

   subroutine write_formation_section(json, parent, data)
      !! The energy of formation resolved, under `bonding_formation`
      !!
      !! Written when `properties.bonding_analysis.adaptation_split` ran. The
      !! `rows` are the seven contributions of Del Angel Cruz, Gordon and
      !! Ruedenberg, J. Am. Chem. Soc. 147, 42262 (2025), Table 1, in the
      !! paper's order, each with its energy, kinetic and potential part; they
      !! sum to `energy_of_formation`. `atoms` holds the three intra-atomic
      !! steps on each atom, the potential divided into nucleus-electron and
      !! electron-electron, and each step again by shell. Hartree. **Atom
      !! indices are 0-based.** `free_atom` names the free atom the molecule
      !! was measured against; two different ones are not comparable. An
      !! atom's `charge` is the one it has free and in the no-sharing wave
      !! function, and is zero but for a bare hydrogen nucleus. `s2` is
      !! `<S^2>` of the wave function resolved, as it is of an MCSCF state.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: section, rows_arr, row_obj, atoms_arr, atom_obj
      type(json_value), pointer :: step_obj, shells_obj, shell_obj
      integer :: i, k, shell

      if (.not. data%formation_resolution%available) return
      associate (f => data%formation_resolution)
         call json%create_object(section, "bonding_formation")
         call json%add(parent, section)
         call json%add(section, "free_atom", f%free_atom)
         call json%add(section, "energy", f%energy)
         call json%add(section, "energy_no_sharing", f%energy_no_sharing)
         call json%add(section, "s2", f%s_squared)
         call json%add(section, "neutral_weight", f%neutral_weight)
         call json%add(section, "adapted_overlap", f%adapted_overlap)
         call json%add(section, "free_atom_overlap", f%free_overlap)
         call add_columns(section, "energy_of_formation", f%formation)
         call add_columns(section, "no_sharing", f%no_sharing)
         call add_columns(section, "sharing", f%sharing)

         call json%create_array(rows_arr, "rows")
         call json%add(section, rows_arr)
         do k = 1, IEDA_N_ROWS
            call json%create_object(row_obj, "")
            call json%add(rows_arr, row_obj)
            call json%add(row_obj, "name", ieda_row_name(k))
            call json%add(row_obj, "energy", f%rows(IEDA_ENERGY_COLUMN, k))
            call json%add(row_obj, "kinetic", f%rows(IEDA_KINETIC_COLUMN, k))
            call json%add(row_obj, "potential", f%rows(IEDA_POTENTIAL_COLUMN, k))
         end do

         if (.not. allocated(f%atom_steps)) return
         call json%create_array(atoms_arr, "atoms")
         call json%add(section, atoms_arr)
         do i = 1, size(f%atom_steps, 4)
            call json%create_object(atom_obj, "")
            call json%add(atoms_arr, atom_obj)
            call json%add(atom_obj, "index", i - 1)
            if (allocated(f%atom_charges)) call json%add(atom_obj, "charge", f%atom_charges(i))
            call json%add(atom_obj, "free_atom", f%free_energy(i))
            call json%add(atom_obj, "quasi_atom", f%quasi_atom_energy(i))
            do k = 1, IEDA_N_STEPS
               call json%create_object(step_obj, ieda_step_name(k))
               call json%add(atom_obj, step_obj)
               call json%add(step_obj, "energy", sum(f%atom_steps(:, :, k, i)))
               call json%add(step_obj, "kinetic", sum(f%atom_steps(IEDA_KINETIC, :, k, i)))
               call json%add(step_obj, "nuclear_attraction", &
                             sum(f%atom_steps(IEDA_NUCLEAR, :, k, i)))
               call json%add(step_obj, "electron_repulsion", &
                             sum(f%atom_steps(IEDA_REPULSION, :, k, i)))
               call json%create_object(shells_obj, "shells")
               call json%add(step_obj, shells_obj)
               do shell = 1, IEDA_N_SHELLS
                  call json%create_object(shell_obj, ieda_shell_name(shell))
                  call json%add(shells_obj, shell_obj)
                  call json%add(shell_obj, "kinetic", f%atom_steps(IEDA_KINETIC, shell, k, i))
                  call json%add(shell_obj, "nuclear_attraction", &
                                f%atom_steps(IEDA_NUCLEAR, shell, k, i))
                  call json%add(shell_obj, "electron_repulsion", &
                                f%atom_steps(IEDA_REPULSION, shell, k, i))
               end do
            end do
         end do
      end associate

   contains

      subroutine add_columns(owner, name, values)
         !! An object holding one row's energy, kinetic and potential part
         type(json_value), pointer, intent(in) :: owner
         character(len=*), intent(in) :: name
         real(dp), intent(in) :: values(:)

         type(json_value), pointer :: obj

         call json%create_object(obj, name)
         call json%add(owner, obj)
         call json%add(obj, "energy", values(IEDA_ENERGY_COLUMN))
         call json%add(obj, "kinetic", values(IEDA_KINETIC_COLUMN))
         call json%add(obj, "potential", values(IEDA_POTENTIAL_COLUMN))
      end subroutine add_columns

   end subroutine write_formation_section

   subroutine write_correlating_section(json, parent, data)
      !! The quasi-atomic correlating orbitals' electrons, under `bonding_correlating`
      !!
      !! Written when the bonding analysis ran on a correlated density with a
      !! minimal basis that names atomic correlating shells
      !! (`correlating_basis`). `electrons` is the trace of the density
      !! analysed, and `quasi_atomic_electrons`, `correlating_electrons` and
      !! `remainder` add up to it. `atoms` holds, for every atom, how many
      !! correlating orbitals it has, the electrons in them and the weakest
      !! overlap any of them was claimed with; an atom whose element the set
      !! has no shells for has `has_shells` false, no orbitals and zeros.
      !! **Atom indices are 0-based.**
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: section, atoms_arr, atom_obj
      integer :: i

      if (.not. data%quao_correlating%available) return
      associate (c => data%quao_correlating)
         call json%create_object(section, "bonding_correlating")
         call json%add(parent, section)
         call json%add(section, "correlating_basis", c%correlating_basis)
         call json%add(section, "electrons", c%density_electrons)
         call json%add(section, "quasi_atomic_electrons", c%quasi_atomic_electrons)
         call json%add(section, "correlating_electrons", c%correlating_electrons)
         call json%add(section, "remainder", c%remainder)

         if (.not. allocated(c%n_orbitals)) return
         call json%create_array(atoms_arr, "atoms")
         call json%add(section, atoms_arr)
         do i = 1, size(c%n_orbitals)
            call json%create_object(atom_obj, "")
            call json%add(atoms_arr, atom_obj)
            call json%add(atom_obj, "index", i - 1)
            call json%add(atom_obj, "has_shells", c%has_shells(i))
            call json%add(atom_obj, "orbitals", c%n_orbitals(i))
            call json%add(atom_obj, "electrons", c%atom_electrons(i))
            call json%add(atom_obj, "weakest_overlap", c%weakest_overlap(i))
         end do
      end associate
   end subroutine write_correlating_section

   subroutine write_ieda_section(json, parent, data)
      !! The energy resolved onto atoms and atom pairs, under `bonding_energy`
      !!
      !! Written whenever `properties.bonding_analysis.energy_decomposition`
      !! ran. The tables are printed too, but a printed table is not a number a
      !! script can act on.
      !!
      !! **Atom indices are 0-based**, as everywhere else in the interfaces,
      !! and the pairs are written once each with `i < j` carrying the full
      !! pair energy -- the (A,B)/(B,A) doubling of the internal matrices is an
      !! internal convention and there is no reason to export it. So the total
      !! is `sum(atoms) + sum(pairs)` here, with no factor of a half.
      !!
      !! `energy_of_formation` and each atom's `free_atom` and `adaptation` are
      !! left out when the free atoms are not known, which is a charged
      !! molecule whose deck gives no `atom_charges`.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: ieda_obj, atoms_arr, atom_obj, pairs_arr, pair_obj
      type(json_value), pointer :: indices_arr
      integer :: i, j, natm

      if (.not. data%has_ieda) return
      if (.not. allocated(data%ieda_atom)) return
      natm = size(data%ieda_atom)

      call json%create_object(ieda_obj, "bonding_energy")
      call json%add(parent, ieda_obj)
      if (allocated(data%ieda_free_atom)) then
         call json%add(ieda_obj, "energy_of_formation", data%ieda_formation)
      end if

      call json%create_array(atoms_arr, "atoms")
      call json%add(ieda_obj, atoms_arr)
      do i = 1, natm
         call json%create_object(atom_obj, "")
         call json%add(atoms_arr, atom_obj)
         call json%add(atom_obj, "index", i - 1)
         call json%add(atom_obj, "energy", data%ieda_atom(i))
         if (allocated(data%ieda_free_atom)) then
            call json%add(atom_obj, "free_atom", data%ieda_free_atom(i))
            ! What it cost to prepare this atom in the shape the molecule
            ! needs. Written out rather than left as a subtraction the reader
            ! has to know to make.
            call json%add(atom_obj, "adaptation", &
                          data%ieda_atom(i) - data%ieda_free_atom(i))
         end if
      end do

      if (.not. allocated(data%ieda_pair)) return
      call json%create_array(pairs_arr, "pairs")
      call json%add(ieda_obj, pairs_arr)
      do i = 1, natm
         do j = i + 1, natm
            call json%create_object(pair_obj, "")
            call json%add(pairs_arr, pair_obj)
            call json%create_array(indices_arr, "atoms")
            call json%add(pair_obj, indices_arr)
            call json%add(indices_arr, "", i - 1)
            call json%add(indices_arr, "", j - 1)
            call json%add(pair_obj, "energy", data%ieda_pair(i, j))
            if (allocated(data%ieda_classical)) then
               call json%add(pair_obj, "classical", data%ieda_classical(i, j))
               ! The part no electrostatic model can produce, which is the
               ! claim the analysis exists to make.
               call json%add(pair_obj, "interference", &
                             data%ieda_pair(i, j) - data%ieda_classical(i, j))
            end if
         end do
      end do
   end subroutine write_ieda_section

   subroutine write_efp_section(json, parent, data)
      !! An EFP2 energy's terms and its fragments' gradients, under `efp`
      !!
      !! The gradient is here and not only in the per-atom `gradient`, because
      !! these are its real coordinates: a rigid fragment has six, and the
      !! per-atom array is made from them.
      use mqc_program_limits, only: EFP_TERM_NAMES
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: efp_obj, frags_arr, frag_obj
      integer :: i

      if (.not. allocated(data%efp_terms)) return
      call json%create_object(efp_obj, "efp")
      call json%add(parent, efp_obj)
      do i = 1, size(data%efp_terms)
         call json%add(efp_obj, trim(EFP_TERM_NAMES(i)), data%efp_terms(i))
      end do

      if (.not. allocated(data%efp_gradient%translational)) return
      call json%add(efp_obj, "translational_gradient_units", "hartree/bohr")
      call json%add(efp_obj, "rotational_gradient_units", "hartree/radian")
      call json%add(efp_obj, "reference_point_units", "bohr")
      call json%create_array(frags_arr, "fragments")
      call json%add(efp_obj, frags_arr)
      do i = 1, size(data%efp_gradient%translational, 2)
         call json%create_object(frag_obj, "")
         call json%add(frags_arr, frag_obj)
         call json%add(frag_obj, "translational_gradient", data%efp_gradient%translational(:, i))
         call json%add(frag_obj, "rotational_gradient", data%efp_gradient%rotational(:, i))
         call json%add(frag_obj, "reference_point", data%efp_gradient%reference(:, i))
      end do
   end subroutine write_efp_section

   subroutine write_efmo_section(json, parent, data)
      !! The EFMO breakdown, under `efmo`, when there is one
      !!
      !! Named rather than a bare array, as the SAPT one is: the order is fixed
      !! in `EFMO_TERM_NAMES` and nothing downstream should have to know it. The
      !! dimer counts go alongside, because the same system at two cutoffs gives
      !! two different splits and the totals alone do not say which ran.
      use mqc_program_limits, only: N_EFMO_TERMS, EFMO_TERM_NAMES
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: efmo_obj
      integer :: i

      if (.not. data%has_efmo) return
      if (.not. allocated(data%efmo_terms)) return
      if (size(data%efmo_terms) /= N_EFMO_TERMS) return

      call json%create_object(efmo_obj, "efmo")
      call json%add(parent, efmo_obj)
      do i = 1, N_EFMO_TERMS
         call json%add(efmo_obj, trim(EFMO_TERM_NAMES(i)), data%efmo_terms(i))
      end do
      call json%add(efmo_obj, "qm_dimers", data%efmo_qm_dimers)
      call json%add(efmo_obj, "efp_dimers", data%efmo_efp_dimers)
      call json%add(efmo_obj, "qm_groups", data%efmo_qm_groups)
      ! Beside the pairs rather than inside them: a charge belongs to a
      ! fragment, and repeating it on every row a fragment appears in would
      ! invite a reader to sum it.
      if (allocated(data%efmo_fragment_charges)) then
         call json%add(efmo_obj, "fragment_charges", data%efmo_fragment_charges)
      end if
      call write_efmo_pairs(json, efmo_obj, data)
   end subroutine write_efmo_section

   subroutine write_efmo_pairs(json, parent, data)
      !! The per-pair interaction map, under `efmo.pairs`
      !!
      !! **Strongest first**, by the magnitude of the contribution rather than
      !! its sign: an interaction map of a protein is read from the top, and
      !! the enumeration order the pairs arrive in -- quantum ones first, then
      !! by fragment index -- puts the largest terms nowhere in particular.
      !! Nothing else in this writer sorts, so this is a deliberate departure
      !! and not an accident of how the array was built.
      !!
      !! **Fragment numbers are 1-based**, as the printed table and the MBE
      !! fragment lists write them. Atom indices elsewhere are 0-based; these
      !! are not atoms.
      !!
      !! The four named terms are written only for a pair that has them. A
      !! quantum pair's dimer SCF produces no such split, and writing four
      !! zeros there would be a decomposition that reads as real.
      !!
      !! Three things a consumer cannot see from the key names:
      !!
      !! * `charge_transfer` is the explicit perturbative term, the one GAMESS
      !!   reports from `ECHTR`, computed from occupied-on-A to virtual-on-B
      !!   amplitudes. It is **not** a residual left after the other three, so
      !!   it is not PIEDA's `Ect+mix` and does not carry that quantity's
      !!   basis-set superposition error.
      !! * **No per-pair polarization is written.** The induction is solved
      !!   over the whole system at once and has no per-pair value. A quantum
      !!   pair's `interaction_energy` does have its own `E_IJ^pol` subtracted,
      !!   because that is how the EFMO energy expression is written -- but
      !!   that is a term of this method, not a polarization component of a
      !!   decomposition.
      !! * **Every pair here is covalently unconnected.** `efmo_options_t`
      !!   carries no bond-breaking option, so an EFMO fragment is a whole
      !!   molecule and no row of this table can be a severed bond reading in
      !!   Hartree where its neighbours read in kcal/mol.
      use pic_types, only: int_index
      use pic_sorting, only: sort_index
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: pairs_arr, pair_obj, frags_arr
      integer(int_index), allocatable :: order(:)
      real(dp), allocatable :: key(:)
      integer :: k, p, n

      if (.not. allocated(data%efmo_pair_energy)) return
      if (.not. allocated(data%efmo_pair_fragments)) return
      if (.not. allocated(data%efmo_pair_distance)) return
      if (.not. allocated(data%efmo_pair_qm)) return
      n = size(data%efmo_pair_energy)
      if (n == 0) return

      ! `sort_index` sorts its key in place and writes 1-based positions into
      ! an `index` that the caller sizes -- it is not allocatable, and an
      ! unallocated one is a zero-length array it stops on. `reverse` turns the
      ! non-decreasing sort of the magnitudes into the non-increasing one this
      ! wants, so nothing here has to negate a key and remember it did.
      allocate (key(n), order(n))
      do k = 1, n
         key(k) = abs(data%efmo_pair_energy(k))
      end do
      call sort_index(key, order, reverse=.true.)

      call json%create_array(pairs_arr, "pairs")
      call json%add(parent, pairs_arr)
      do k = 1, n
         p = int(order(k))
         call json%create_object(pair_obj, "")
         call json%add(pairs_arr, pair_obj)
         call json%create_array(frags_arr, "fragments")
         call json%add(pair_obj, frags_arr)
         call json%add(frags_arr, "", data%efmo_pair_fragments(1, p))
         call json%add(frags_arr, "", data%efmo_pair_fragments(2, p))
         call json%add(pair_obj, "distance", data%efmo_pair_distance(p))
         if (data%efmo_pair_qm(p)) then
            call json%add(pair_obj, "treatment", "quantum")
         else
            call json%add(pair_obj, "treatment", "classical")
         end if
         call json%add(pair_obj, "interaction_energy", data%efmo_pair_energy(p))
         if (.not. data%efmo_pair_qm(p) .and. allocated(data%efmo_pair_terms)) then
            call json%add(pair_obj, "electrostatics", data%efmo_pair_terms(1, p))
            call json%add(pair_obj, "dispersion", data%efmo_pair_terms(2, p))
            call json%add(pair_obj, "exchange_repulsion", data%efmo_pair_terms(3, p))
            call json%add(pair_obj, "charge_transfer", data%efmo_pair_terms(4, p))
         end if
      end do
   end subroutine write_efmo_pairs

   subroutine write_fmo_section(json, parent, data)
      !! The FMO or EE-MBE breakdown, under `fmo`, when there is one
      !!
      !! The sums the total is made of, then the pairs. `pair_sum` holds every
      !! term of two or more fragments, so above level two it is more than the
      !! pairs add up to; `level_sums` says by how much.
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: fmo_obj

      if (.not. data%has_fmo) return

      call json%create_object(fmo_obj, "fmo")
      call json%add(parent, fmo_obj)
      call json%add(fmo_obj, "expansion", trim(data%fmo_expansion))
      call json%add(fmo_obj, "embedding", trim(data%fmo_embedding))
      ! An interaction-energy run solved only the reference's pairs, so its
      ! sums are no expansion's: monomer_sum plus pair_sum would read as a
      ! total, and response_sum would be read as the full run's. The pairs
      ! and their responses are what it has, and the interaction block
      ! carries their sum.
      if (.not. data%has_interaction) then
         call json%add(fmo_obj, "monomer_sum", data%fmo_monomer_sum)
         call json%add(fmo_obj, "pair_sum", data%fmo_pair_sum)
         call json%add(fmo_obj, "response_sum", data%fmo_response_sum)
      end if
      if (allocated(data%fmo_level_sum) .and. .not. data%has_interaction) then
         call json%add(fmo_obj, "level_sums", data%fmo_level_sum)
      end if
      call write_fmo_pairs(json, fmo_obj, data)
   end subroutine write_fmo_section

   subroutine write_fmo_pairs(json, parent, data)
      !! The per-pair map, under `fmo.pairs`
      !!
      !! Shaped like `efmo.pairs` -- `fragments` numbered from one,
      !! `distance`, `interaction_energy` -- with MBE's `delta_energy` and
      !! `connected` beside them, and ordered as MBE orders its pair rows:
      !! strongest first by magnitude, pairs joined by a detached bond last.
      !!
      !! `delta_energy` is on every row: the pair's term of the expansion,
      !! which is what sums to `level_sums(2)`. `interaction_energy` is the
      !! same number, written only where it is one -- under the FMO expansion
      !! (or with no field) and on a pair no detached bond joins. Under EE-MBE
      !! a monomer's own energy already holds its electrostatics with every
      !! other fragment, so a pair term is a correction; and a connected pair's
      !! term carries the bond itself.
      !!
      !! `distance` is the closest interatomic approach in **Angstrom**, as in
      !! the MBE fragment table. EFMO's is a unitless vdW-scaled `R_IJ`.
      !!
      !! `response` is `Tr(dD_IJ u_IJ)`, already inside `delta_energy`.
      use pic_types, only: int_index
      use pic_sorting, only: sort_index
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: pairs_arr, pair_obj, frags_arr
      integer(int_index), allocatable :: idx(:)
      integer, allocatable :: pick(:)
      real(dp), allocatable :: key(:)
      integer :: k, p, n, block
      logical :: interactions, joined

      if (.not. allocated(data%fmo_pair_energy)) return
      if (.not. allocated(data%fmo_pair_fragments)) return
      if (.not. allocated(data%fmo_pair_distance)) return
      if (.not. allocated(data%fmo_pair_connected)) return
      n = size(data%fmo_pair_energy)
      if (n == 0) return

      interactions = trim(data%fmo_expansion) == "fmo" .or. &
                     trim(data%fmo_embedding) == "none"
      if (.not. interactions) then
         call json%add(parent, "pair_note", &
                       "Under the embedded MBE expansion a monomer's energy already "// &
                       "holds its electrostatics with every other fragment, so each "// &
                       "pair's delta_energy is a correction and not an interaction "// &
                       "energy. No interaction_energy is written.")
      end if
      if (allocated(data%fmo_pair_separated)) then
         if (any(data%fmo_pair_separated)) then
            call json%add(parent, "separated_pair_note", &
                          "Pairs marked separated lie beyond resdim. No pair SCF was "// &
                          "run: their delta_energy is the electrostatic interaction "// &
                          "of the two monomers (GAMESS's ES dimer), and their "// &
                          "response is zero.")
         end if
      end if
      if (any(data%fmo_pair_connected)) then
         call json%add(parent, "connected_pair_note", &
                       "Pairs marked connected are joined by a detached bond. Their "// &
                       "delta_energy includes the energy of re-forming that bond and "// &
                       "is not an interaction energy. They are sorted last.")
      end if

      ! Whether each pair's `edi` is inside its `delta_energy`, so a reader knows
      ! whether `ees + eex + ect_mix + edi` closes it or `edi` is read beside it.
      if (allocated(data%fmo_pair_pieda)) then
         if (any(data%fmo_pair_pieda)) then
            call json%add(parent, "edi_in_energy", data%fmo_edi_in_energy)
         end if
      end if

      call json%create_array(pairs_arr, "pairs")
      call json%add(parent, pairs_arr)
      do block = 1, 2
         joined = block == 2
         pick = pack([(k, k=1, n)], data%fmo_pair_connected .eqv. joined)
         if (size(pick) == 0) cycle
         key = abs(data%fmo_pair_energy(pick))
         if (allocated(idx)) deallocate (idx)
         allocate (idx(size(pick)))
         call sort_index(key, idx, reverse=.true.)
         do k = 1, size(pick)
            p = pick(idx(k))
            call json%create_object(pair_obj, "")
            call json%add(pairs_arr, pair_obj)
            call json%create_array(frags_arr, "fragments")
            call json%add(pair_obj, frags_arr)
            call json%add(frags_arr, "", data%fmo_pair_fragments(1, p))
            call json%add(frags_arr, "", data%fmo_pair_fragments(2, p))
            call json%add(pair_obj, "distance", data%fmo_pair_distance(p))
            call json%add(pair_obj, "connected", data%fmo_pair_connected(p))
            if (allocated(data%fmo_pair_separated)) then
               call json%add(pair_obj, "separated", data%fmo_pair_separated(p))
            end if
            call json%add(pair_obj, "delta_energy", data%fmo_pair_energy(p))
            if (interactions .and. .not. joined) then
               call json%add(pair_obj, "interaction_energy", data%fmo_pair_energy(p))
            end if
            if (allocated(data%fmo_pair_response)) then
               call json%add(pair_obj, "response", data%fmo_pair_response(p))
            end if
            if (allocated(data%fmo_pair_pieda)) then
               if (data%fmo_pair_pieda(p)) then
                  call json%add(pair_obj, "ees", data%fmo_pair_ees(p))
                  call json%add(pair_obj, "eex", data%fmo_pair_eex(p))
                  call json%add(pair_obj, "ect_mix", data%fmo_pair_ect_mix(p))
                  if (allocated(data%fmo_pair_edi)) then
                     call json%add(pair_obj, "edi", data%fmo_pair_edi(p))
                  end if
               end if
            end if
            if (allocated(data%fmo_pair_doubly_cut_neighbor)) then
               if (data%fmo_pair_doubly_cut_neighbor(p)) then
                  call json%add(pair_obj, "doubly_cut_neighbor", .true.)
               end if
            end if
         end do
      end do
   end subroutine write_fmo_pairs

   subroutine write_sapt_section(json, parent, data)
      !! The decomposition, under `sapt`, when there is one
      !!
      !! Named rather than a bare array: the order is fixed in
      !! `SAPT2_TERM_NAMES` and nothing downstream should have to know it.
      ! TODO(mqc): `SAPT_TERM_NAMES` is imported and never used -- both levels
      ! are labelled from `SAPT2_TERM_NAMES`, whose first terms it duplicates.
      use mqc_program_limits, only: N_SAPT_TERMS, SAPT_TERM_NAMES, &
                                    N_SAPT2_TERMS, SAPT2_TERM_NAMES
      type(json_core), intent(inout) :: json
      type(json_value), pointer, intent(in) :: parent
      type(json_output_data_t), intent(in) :: data

      type(json_value), pointer :: sapt_obj
      integer :: i

      if (.not. data%has_sapt) return
      if (.not. allocated(data%sapt_terms)) return
      ! The term count says which level ran: SAPT2 reports every SAPT0 term
      ! in the same slots and appends its own, so the first twelve names are
      ! shared and a SAPT0 consumer can read a SAPT2 output unchanged.
      if (size(data%sapt_terms) /= N_SAPT_TERMS .and. &
          size(data%sapt_terms) /= N_SAPT2_TERMS) return

      call json%create_object(sapt_obj, "sapt")
      call json%add(parent, sapt_obj)
      do i = 1, size(data%sapt_terms)
         call json%add(sapt_obj, trim(SAPT2_TERM_NAMES(i)), data%sapt_terms(i))
      end do
   end subroutine write_sapt_section

end module mqc_json_writer
