submodule(mqc_mbe_fragment_distribution_scheme) mqc_unfragmented_workflow
   implicit none
contains
   module subroutine unfragmented_calculation(sys_geom, config, result_out, json_data, hessian_declined)
      !! Run unfragmented calculation on the entire system (nlevel=0)
      !! This is a simple single-process calculation without MPI distribution
      !! If result_out is present, returns result instead of writing JSON and destroying it
      !! If json_data is present, populates it for centralized JSON output
      use mqc_physical_constants, only: HARTREE_TO_EV, AU_TO_DEBYE
      use mqc_error, only: error_t
      use mqc_vibrational_analysis, only: compute_vibrational_frequencies, &
                                          compute_vibrational_analysis, print_vibrational_analysis
      use mqc_thermochemistry, only: thermochemistry_result_t, compute_thermochemistry
      use mqc_json_output_types, only: json_output_data_t, OUTPUT_MODE_UNFRAGMENTED
      use mqc_program_limits, only: MAX_PRINTED_HESSIAN_DIM
      type(system_geometry_t), intent(in) :: sys_geom
      type(driver_config_t), intent(in) :: config  !! Driver configuration (includes method_config, calc_type, etc.)
      type(calculation_result_t), intent(out), optional :: result_out
      type(json_output_data_t), intent(out), optional :: json_data
      logical, intent(out), optional :: hessian_declined
         !! Present asks a Hessian run for the analytic one alone. True when
         !! there is none, and nothing else is then filled.

      type(calculation_result_t) :: result
      integer :: total_atoms
      type(physical_fragment_t) :: full_system
      type(error_t) :: error
      integer :: i

      total_atoms = sys_geom%total_atoms

      call logger%info("============================================")
      call logger%info("Running unfragmented calculation")
      call logger%info("  Total atoms: "//to_char(total_atoms))
      call logger%info("============================================")

      ! Build the full system as a single fragment
      ! For overlapping fragments, we use the full system directly (not concatenating fragments)
      full_system%n_atoms = total_atoms
      full_system%n_caps = 0
      allocate (full_system%element_numbers(total_atoms))
      allocate (full_system%coordinates(3, total_atoms))

      ! Copy all atoms from system geometry
      full_system%element_numbers = sys_geom%element_numbers
      full_system%coordinates = sys_geom%coordinates
      full_system%cell = sys_geom%cell

      ! Set charge and multiplicity from system
      full_system%charge = sys_geom%charge
      full_system%multiplicity = sys_geom%multiplicity
      call full_system%compute_nelec()

      ! Validate geometry (check for spatially overlapping atoms)
      call check_duplicate_atoms(full_system, error)
      if (error%has_error()) then
         call logger%error(error%get_full_trace())
         error stop "Overlapping atoms in unfragmented system"
      end if

      ! Process the full system
      call do_fragment_work(0_int64, result, config%method_config, phys_frag=full_system, &
                            calc_type=config%calc_type, sole_calculation=.true., &
                            hessian_declined=hessian_declined)
      if (present(hessian_declined)) then
         if (hessian_declined) return
      end if

      ! Check for calculation errors
      if (result%has_error) then
         call logger%error("Unfragmented calculation failed: "//result%error%get_message())
         if (present(result_out)) then
            result_out = result
            return
         end if

         error stop "Unfragmented calculation failed"
      end if

      call logger%info("============================================")
      call logger%info("Unfragmented calculation completed")
      block
         character(len=2048) :: result_line  ! Large buffer for Hessian matrix rows
         integer :: current_log_level, iatom, i, j
         real(dp) :: hess_norm

         write (result_line, "(a,f25.15)") "  Final energy: ", result%energy%total()
         call logger%info(trim(result_line))

         ! The parts, whenever the total is more than the SCF. Every backend
         ! fills the same fields, so this is the one place a correlated run
         ! says what it added, whichever engine computed it.
         if (result%energy%total() /= result%energy%scf) then
            write (result_line, "(a,f25.15)") "    SCF:            ", result%energy%scf
            call logger%info(trim(result_line))
            if (result%energy%mp2%os /= 0.0_dp .or. result%energy%mp2%ss /= 0.0_dp) then
               write (result_line, "(a,f25.15)") "    MP2 OS:         ", result%energy%mp2%os
               call logger%info(trim(result_line))
               write (result_line, "(a,f25.15)") "    MP2 SS:         ", result%energy%mp2%ss
               call logger%info(trim(result_line))
               write (result_line, "(a,f25.15)") "    MP2 corr:       ", result%energy%mp2%total()
               call logger%info(trim(result_line))
            end if
            if (result%energy%cc%total() /= 0.0_dp) then
               write (result_line, "(a,f25.15)") "    CC corr:        ", result%energy%cc%total()
               call logger%info(trim(result_line))
            end if
            if (result%energy%f12%total() /= 0.0_dp) then
               write (result_line, "(a,f25.15)") "    F12 correction: ", result%energy%f12%correction
               call logger%info(trim(result_line))
               write (result_line, "(a,f25.15)") "    CABS singles:   ", result%energy%f12%cabs_singles
               call logger%info(trim(result_line))
            end if
            if (result%energy%mrpt2 /= 0.0_dp) then
               write (result_line, "(a,f25.15)") "    NEVPT2 corr:    ", result%energy%mrpt2
               call logger%info(trim(result_line))
            end if
            if (result%energy%dh_pt2 /= 0.0_dp) then
               write (result_line, "(a,f25.15)") "    double hybrid:  ", result%energy%dh_pt2
               call logger%info(trim(result_line))
            end if
            if (result%energy%dispersion /= 0.0_dp) then
               write (result_line, "(a,f25.15)") "    dispersion:     ", result%energy%dispersion
               call logger%info(trim(result_line))
            end if
            if (result%energy%solvation /= 0.0_dp) then
               write (result_line, "(a,f25.15)") "    solvation:      ", result%energy%solvation
               call logger%info(trim(result_line))
            end if
         end if

         if (result%has_dipole) then
            write (result_line, "(a,3f15.8)") "  Dipole (e*Bohr): ", result%dipole
            call logger%info(trim(result_line))
            write (result_line, "(a,f15.8)") "  Dipole magnitude (Debye): ", norm2(result%dipole)*AU_TO_DEBYE
            call logger%info(trim(result_line))
         end if

         if (result%has_orbitals) then
            write (result_line, "(a,f15.8,a,f15.8)") "  HOMO (Hartree): ", result%homo, &
               "   LUMO: ", result%lumo
            call logger%info(trim(result_line))
            write (result_line, "(a,f12.6)") "  HOMO-LUMO gap (eV): ", &
               (result%lumo - result%homo)*HARTREE_TO_EV
            call logger%info(trim(result_line))
         end if

         if (result%has_gradient) then
            write (result_line, "(a,f25.15)") "  Gradient norm: ", sqrt(sum(result%gradient**2))
            call logger%info(trim(result_line))

            ! Print full gradient if verbose and system is small
            call logger%configuration(level=current_log_level)
            if (current_log_level >= verbose_level .and. total_atoms < 100) then
               call logger%info(" ")
               call logger%info("Gradient (Hartree/Bohr):")
               do iatom = 1, total_atoms
                  write (result_line, "(a,i5,a,3f20.12)") "  Atom ", iatom, ": ", &
                     result%gradient(1, iatom), result%gradient(2, iatom), result%gradient(3, iatom)
                  call logger%info(trim(result_line))
               end do
               call logger%info(" ")
            end if
         end if

         if (result%has_hessian) then
            ! Compute Frobenius norm of Hessian
            hess_norm = sqrt(sum(result%hessian**2))
            write (result_line, "(a,f25.15)") "  Hessian Frobenius norm: ", hess_norm
            call logger%info(trim(result_line))

            ! Print the Hessian if verbose and it is small enough to read
            call logger%configuration(level=current_log_level)
            if (current_log_level >= verbose_level .and. 3*total_atoms > MAX_PRINTED_HESSIAN_DIM) then
               call logger%info("  Hessian is "//to_char(3*total_atoms)//" x "//to_char(3*total_atoms)// &
                                "; not printed beyond "//to_char(MAX_PRINTED_HESSIAN_DIM)// &
                                " x "//to_char(MAX_PRINTED_HESSIAN_DIM)//", see the JSON output")
            end if
            if (current_log_level >= verbose_level .and. 3*total_atoms <= MAX_PRINTED_HESSIAN_DIM) then
               call logger%info(" ")
               call logger%info("Hessian matrix (Hartree/Bohr^2):")
               do i = 1, 3*total_atoms
                  write (result_line, "(a,i5,a,999f15.8)") "  Row ", i, ": ", (result%hessian(i, j), j=1, 3*total_atoms)
                  call logger%info(trim(result_line))
               end do
               call logger%info(" ")
            end if

            ! Compute and print vibrational analysis
            block
               real(dp), allocatable :: frequencies(:), eigenvalues(:), projected_hessian(:, :)
               real(dp), allocatable :: reduced_masses(:), force_constants(:)
               real(dp), allocatable :: cart_disp(:, :), fc_mdyne(:), ir_intensities(:)
               real(dp), allocatable :: raman_activities(:), raman_depolarization(:)
               integer :: ii, jj

               ! First get projected Hessian for verbose output
               call logger%info("  Computing vibrational analysis (projecting trans/rot modes)...")
               call compute_vibrational_frequencies(result%hessian, sys_geom%element_numbers, frequencies, eigenvalues, &
                                                    coordinates=sys_geom%coordinates, project_trans_rot=.true., &
                                                    projected_hessian_out=projected_hessian)

               ! Print projected mass-weighted Hessian if verbose and small enough to read
               if (current_log_level >= verbose_level .and. 3*total_atoms <= MAX_PRINTED_HESSIAN_DIM) then
                  if (allocated(projected_hessian)) then
                     call logger%info(" ")
                     call logger%info("Mass-weighted Hessian after trans/rot projection (a.u.):")
                     do ii = 1, 3*total_atoms
                        write (result_line, "(a,i5,a,999f15.8)") "  Row ", ii, ": ", &
                           (projected_hessian(ii, jj), jj=1, 3*total_atoms)
                        call logger%info(trim(result_line))
                     end do
                     call logger%info(" ")
                  end if
               end if

               ! Compute full vibrational analysis and print (with IR intensities if available)
               ! An unallocated derivative array is an absent argument, so one
               ! call serves a run with neither, either or both.
               call compute_vibrational_analysis(result%hessian, sys_geom%element_numbers, frequencies, &
                                                 reduced_masses, force_constants, cart_disp, &
                                                 coordinates=sys_geom%coordinates, &
                                                 project_trans_rot=.true., &
                                                 force_constants_mdyne=fc_mdyne, &
                                                 dipole_derivatives=result%dipole_derivatives, &
                                                 ir_intensities=ir_intensities, &
                                                 polarizability_derivatives= &
                                                 result%polarizability_derivatives, &
                                                 raman_activities=raman_activities, &
                                                 raman_depolarization=raman_depolarization)

               if (allocated(frequencies)) then
                  ! Compute thermochemistry for JSON output
                  block
                     type(thermochemistry_result_t) :: thermo_result
                     integer :: n_modes, n_at

                     n_at = size(sys_geom%element_numbers)
                     n_modes = size(frequencies)

                     call compute_thermochemistry(sys_geom%coordinates, sys_geom%element_numbers, &
                                                  frequencies, n_at, n_modes, thermo_result, &
                                               temperature=config%hessian%temperature, pressure=config%hessian%pressure, &
                                                  spin_multiplicity=sys_geom%multiplicity)

                     ! Print vibrational analysis to log
                     ! An unallocated intensity array is an absent argument.
                     call print_vibrational_analysis(frequencies, reduced_masses, force_constants, &
                                                     cart_disp, sys_geom%element_numbers, &
                                                     force_constants_mdyne=fc_mdyne, &
                                                     ir_intensities=ir_intensities, &
                                                     coordinates=sys_geom%coordinates, &
                                                     electronic_energy=result%energy%total(), &
                                                     temperature=config%hessian%temperature, &
                                                     pressure=config%hessian%pressure, &
                                                     raman_activities=raman_activities, &
                                                     raman_depolarization=raman_depolarization, &
                                                     spin_multiplicity=sys_geom%multiplicity)

                     ! Populate json_data if present (for centralized JSON output)
                     if (present(json_data)) then
                        json_data%output_mode = OUTPUT_MODE_UNFRAGMENTED
                        json_data%total_energy = result%energy%total()
                        json_data%has_orbitals = result%has_orbitals
                        json_data%homo = result%homo
                        json_data%lumo = result%lumo
                        json_data%has_energy = result%has_energy
                        json_data%has_vibrational = .true.

                        ! The dispersion correction, beside the total it is
                        ! already inside.
                        if (result%energy%dispersion /= 0.0_dp) then
                           json_data%dispersion_energy = result%energy%dispersion
                           json_data%has_dispersion = .true.
                        end if
                        if (result%energy%solvation /= 0.0_dp) then
                           json_data%solvation_energy = result%energy%solvation
                           json_data%has_solvation = .true.
                        end if
                        call json_data%set_correlation(result%energy)

                        ! The excited-state spectrum, when
                        ! `keywords.excited_states` asked for one. The request
                        ! itself travels beside the roots: which response
                        ! problem produced them is not recoverable from the
                        ! numbers, and a consumer comparing a TDA energy with
                        ! an RPA one has no way to notice.
                        if (result%has_excited_states) then
                           json_data%excitation_energies = result%excitation_energies
                           if (allocated(result%excited_total_energies)) then
                              json_data%excited_total_energies = &
                                 result%excited_total_energies
                           end if
                           if (allocated(result%oscillator_strengths)) then
                              json_data%oscillator_strengths = result%oscillator_strengths
                           end if
                           if (allocated(result%oscillator_strengths_velocity)) then
                              json_data%oscillator_strengths_velocity = &
                                 result%oscillator_strengths_velocity
                           end if
                           if (allocated(result%transition_dipoles)) then
                              json_data%transition_dipoles = result%transition_dipoles
                           end if
                           if (allocated(result%transition_velocities)) then
                              json_data%transition_velocities = &
                                 result%transition_velocities
                           end if
                           if (allocated(result%transition_dipole_origin)) then
                              json_data%transition_dipole_origin = &
                                 result%transition_dipole_origin
                           end if
                           if (allocated(result%nto_leading_weight)) then
                              json_data%nto_leading_weight = result%nto_leading_weight
                           end if
                           if (allocated(result%excited_spin_square)) then
                              json_data%excited_spin_square = result%excited_spin_square
                           end if
                           if (allocated(result%state_spin)) then
                              json_data%state_spin = result%state_spin
                           end if
                           json_data%excited_method = config%method_config%excited%method
                           json_data%excited_spin = config%method_config%excited%spin
                           if (allocated(result%soc_level_energies)) then
                              json_data%soc_singlet_states = result%soc_singlet_states
                              json_data%soc_triplet_states = result%soc_triplet_states
                              json_data%soc_ground_triplet = result%soc_ground_triplet
                              json_data%soc_singlet_triplet = result%soc_singlet_triplet
                              json_data%soc_level_energies = result%soc_level_energies
                              json_data%soc_level_singlet_weight = result%soc_level_singlet_weight
                              if (allocated(result%soc_level_oscillator_strength)) then
                                 json_data%soc_level_oscillator_strength = result%soc_level_oscillator_strength
                                 json_data%soc_lowest_triplet = result%soc_lowest_triplet
                                 json_data%soc_phosphorescence_levels = result%soc_phosphorescence_levels
                                 json_data%soc_phosphorescence_weight = result%soc_phosphorescence_weight
                                 json_data%soc_phosphorescence_rates = result%soc_phosphorescence_rates
                                 json_data%soc_phosphorescence_lifetime = result%soc_phosphorescence_lifetime
                              end if
                              json_data%spin_orbit_operator = config%method_config%excited%spin_orbit
                           end if
                           json_data%has_excited_states = .true.
                        end if

                        ! State-averaged CASSCF, when `keywords.mcscf.n_states`
                        ! asked for more than one.
                        if (result%has_mcscf_states) then
                           json_data%mcscf_state_energies = result%mcscf_state_energies
                           json_data%mcscf_state_spins = result%mcscf_state_spins
                           json_data%mcscf_state_weights = result%mcscf_state_weights
                           if (allocated(result%mcscf_state_gradients)) then
                              json_data%mcscf_state_gradients = result%mcscf_state_gradients
                              json_data%mcscf_gradient_roots = result%mcscf_gradient_roots
                           end if
                           if (allocated(result%mcscf_nac_pairs)) then
                              json_data%mcscf_nac_pairs = result%mcscf_nac_pairs
                              json_data%mcscf_nac_couplings = result%mcscf_nac_couplings
                              json_data%mcscf_nac_interstate = result%mcscf_nac_interstate
                              json_data%mcscf_nac_csf = result%mcscf_nac_csf
                              json_data%mcscf_nac_energy_diff = result%mcscf_nac_energy_diff
                           end if
                           json_data%has_mcscf_states = .true.
                        end if

                        ! Whether the reference the whole calculation rests on
                        ! is a minimum, when `keywords.scf.stability` asked.
                        if (result%has_stability) then
                           json_data%stability_stable = result%stability_stable
                           json_data%stability_curvature = result%stability_curvature
                           json_data%stability_has_curvature = &
                              result%stability_has_curvature
                           json_data%stability_rotations = result%stability_rotations
                           json_data%has_stability = .true.
                        end if

                        ! Copy vibrational data
                        allocate (json_data%frequencies(n_modes))
                        allocate (json_data%reduced_masses(n_modes))
                        allocate (json_data%force_constants(n_modes))
                        json_data%frequencies = frequencies
                        json_data%reduced_masses = reduced_masses
                        json_data%force_constants = fc_mdyne
                        json_data%thermo = thermo_result

                        if (allocated(raman_activities)) then
                           json_data%raman_activities = raman_activities
                           if (allocated(raman_depolarization)) then
                              json_data%raman_depolarization = raman_depolarization
                           end if
                        end if
                        if (result%has_polarizability) then
                           json_data%polarizability = result%polarizability
                           json_data%has_polarizability = .true.
                        end if
                        if (allocated(ir_intensities)) then
                           allocate (json_data%ir_intensities(n_modes))
                           json_data%ir_intensities = ir_intensities
                           json_data%has_ir_intensities = .true.
                        end if

                        ! Copy dipole if available
                        if (result%has_dipole) then
                           allocate (json_data%dipole(3))
                           json_data%dipole = result%dipole
                           json_data%has_dipole = .true.
                        end if

                        ! Copy gradient if available
                        if (result%has_gradient) then
                           allocate (json_data%gradient(3, total_atoms))
                           json_data%gradient = result%gradient
                           json_data%has_gradient = .true.
                           if (sys_geom%cell%active .and. result%has_sigma) json_data%sigma = result%sigma
                        end if

                        ! Copy hessian if available
                        if (result%has_hessian) then
                           allocate (json_data%hessian(3*total_atoms, 3*total_atoms))
                           json_data%hessian = result%hessian
                           json_data%has_hessian = .true.
                        end if
                     end if

                     if (allocated(ir_intensities)) deallocate (ir_intensities)
                  end block
                  deallocate (frequencies, reduced_masses, force_constants, cart_disp, fc_mdyne)
               end if

               if (allocated(eigenvalues)) deallocate (eigenvalues)
               if (allocated(projected_hessian)) deallocate (projected_hessian)
            end block
         end if
      end block
      call logger%info("============================================")

      ! Both, not either. These were exclusive, so asking for the result
      ! silently suppressed the files -- and a session always asks for the
      ! result, which meant an unfragmented run driven from Python wrote
      ! nothing at all and its fingerprint and gap read back as absent. The
      ! fragmented path was fixed for this; this one was not.
      if (present(result_out)) result_out = result

      ! The field gradient, which only an Energy or a Gradient deck may ask
      ! for. Then shieldings, which go out whichever writer follows: a Hessian
      ! deck may ask for them too, and they were dropped there while only the
      ! energy branch below copied them.
      if (present(json_data)) then
         if (allocated(result%electric_field_gradient)) then
            json_data%electric_field_gradient = result%electric_field_gradient
            if (.not. allocated(json_data%atomic_numbers)) then
               json_data%atomic_numbers = sys_geom%element_numbers
            end if
         end if
         if (allocated(result%nmr_shielding)) then
            json_data%nmr_shielding = result%nmr_shielding
            ! The element travels with each shielding: a spectrum is of one
            ! nucleus, and the output is read by programs that have no
            ! geometry to look it up in.
            if (.not. allocated(json_data%atomic_numbers)) then
               json_data%atomic_numbers = sys_geom%element_numbers
            end if
            if (allocated(result%nmr_diamagnetic)) then
               json_data%nmr_diamagnetic = result%nmr_diamagnetic
            end if
            if (allocated(result%nmr_paramagnetic)) then
               json_data%nmr_paramagnetic = result%nmr_paramagnetic
            end if
            if (allocated(result%nmr_probe_shielding)) then
               json_data%nmr_probes = result%nmr_probes
               json_data%nmr_probe_shielding = result%nmr_probe_shielding
            end if
         end if
      end if

      block
         ! Populate json_data for non-Hessian case if present
         ! (Hessian case already handled above in the vibrational block)
         if (present(json_data) .and. .not. result%has_hessian) then
            json_data%output_mode = OUTPUT_MODE_UNFRAGMENTED
            json_data%total_energy = result%energy%total()
            json_data%has_orbitals = result%has_orbitals
            json_data%homo = result%homo
            json_data%lumo = result%lumo
            json_data%has_energy = result%has_energy

            if (result%has_dipole) then
               allocate (json_data%dipole(3))
               json_data%dipole = result%dipole
               json_data%has_dipole = .true.
            end if

            if (result%has_gradient) then
               allocate (json_data%gradient(3, total_atoms))
               json_data%gradient = result%gradient
               json_data%has_gradient = .true.
               if (sys_geom%cell%active .and. result%has_sigma) json_data%sigma = result%sigma
            end if

            ! The energy decomposition, when `properties.bonding_analysis`
            ! asked for one. Carried whole rather than summarised: a caller
            ! screening atoms or pairs by contribution needs the terms, and
            ! there is no norm of this the way there is of a gradient.
            if (result%has_ieda) then
               json_data%ieda_atom = result%ieda_atom
               if (allocated(result%ieda_free_atom)) then
                  json_data%ieda_free_atom = result%ieda_free_atom
               end if
               if (allocated(result%ieda_pair)) then
                  json_data%ieda_pair = result%ieda_pair
               end if
               if (allocated(result%ieda_classical)) then
                  json_data%ieda_classical = result%ieda_classical
               end if
               json_data%ieda_formation = result%ieda_formation
               json_data%has_ieda = .true.
            end if
            if (result%formation_resolution%available) then
               json_data%formation_resolution = result%formation_resolution
            end if
            if (result%quao_correlating%available) then
               json_data%quao_correlating = result%quao_correlating
            end if

            ! Partial charges, when `properties.charges` asked. Fragment-local
            ! and caps included, exactly as the backend produced them -- for an
            ! unfragmented run there are no caps, which is the only case that
            ! reaches this writer.
            if (result%has_charges) then
               json_data%atomic_charges = result%atomic_charges
               if (allocated(result%spin_populations)) then
                  json_data%spin_populations = result%spin_populations
               end if
               json_data%charge_scheme = result%charge_scheme
               json_data%analysis_density = result%analysis_density
               json_data%has_charges = .true.
            end if

            ! Bond orders, when `properties.bond_orders` asked. The matrix
            ! whole, plus the valence it sums to: the valence is what a reader
            ! looks at and the matrix is what a consumer filters, and neither
            ! can be recovered from the other after the fact.
            if (result%has_polarizability) then
               json_data%polarizability = result%polarizability
               json_data%has_polarizability = .true.
            end if
            if (allocated(result%spin_spin_coupling)) then
               json_data%spin_spin_coupling = result%spin_spin_coupling
               if (allocated(result%spin_spin_terms)) then
                  json_data%spin_spin_terms = result%spin_spin_terms
                  json_data%spin_spin_has = result%spin_spin_has
               end if
               if (.not. allocated(json_data%atomic_numbers)) then
                  json_data%atomic_numbers = sys_geom%element_numbers
               end if
            end if
            if (result%has_bond_orders) then
               json_data%bond_orders = result%bond_orders
               if (allocated(result%bond_order_valences)) then
                  json_data%bond_order_valences = result%bond_order_valences
               end if
               json_data%bond_order_scheme = result%bond_order_scheme
               json_data%analysis_density = result%analysis_density
               json_data%has_bond_orders = .true.
            end if
            ! The quasi-atomic analysis's atom-pair matrices, which the log
            ! prints only as orbital pairs. The bond index is the Wiberg-style
            ! number a reader asks the analysis for.
            if (result%has_quao_rows .and. allocated(result%quao_rows%atom_bond_index)) then
               json_data%quao_bond_index = result%quao_rows%atom_bond_index
               if (allocated(result%quao_rows%atom_kinetic_bond_order)) then
                  json_data%quao_kinetic_bond_order = result%quao_rows%atom_kinetic_bond_order
               end if
            end if
            if (result%has_intrinsic_orbitals) then
               json_data%iao_charges = result%iao_charges
               json_data%ibo_populations = result%ibo_populations
               if (allocated(result%iao_spin_populations)) then
                  json_data%iao_spin_populations = result%iao_spin_populations
               end if
               if (allocated(result%ibo_populations_beta)) then
                  json_data%ibo_populations_beta = result%ibo_populations_beta
               end if
               json_data%ibo_exponent = result%ibo_exponent
               json_data%has_intrinsic_orbitals = .true.
            end if
            if (result%has_natural_orbitals) then
               json_data%natural_occupations = result%natural_occupations
               json_data%natural_orbital_density = result%natural_orbital_density
               json_data%natural_unpaired_linear = result%natural_unpaired_linear
               json_data%natural_unpaired_quadratic = result%natural_unpaired_quadratic
               json_data%natural_fractional = result%natural_fractional
               json_data%has_natural_orbitals = .true.
            end if

            ! Where the molecule reacts, when `properties.fukui` asked. Carried
            ! per atom rather than reduced to "the most reactive site": ranking
            ! sites is what the caller is doing, and which index to rank on
            ! depends on the reaction being asked about.
            if (result%has_fukui) then
               json_data%fukui_plus = result%fukui_plus
               json_data%fukui_minus = result%fukui_minus
               json_data%fukui_dual = result%fukui_dual
               json_data%fukui_ip = result%fukui_ip
               json_data%fukui_ea = result%fukui_ea
               json_data%fukui_hardness = result%fukui_hardness
               json_data%fukui_electrophilicity = result%fukui_electrophilicity
               json_data%fukui_anion_bound = result%fukui_anion_bound
               json_data%fukui_scheme = result%fukui_scheme
               json_data%has_fukui = .true.
            end if

            ! The dispersion correction, beside the total it is already
            ! inside.
            if (result%energy%dispersion /= 0.0_dp) then
               json_data%dispersion_energy = result%energy%dispersion
               json_data%has_dispersion = .true.
            end if
            if (result%energy%solvation /= 0.0_dp) then
               json_data%solvation_energy = result%energy%solvation
               json_data%has_solvation = .true.
            end if
            call json_data%set_correlation(result%energy)

            ! The excited-state spectrum, when `keywords.excited_states` asked
            ! for one. The request itself travels beside the roots: which
            ! response problem produced them is not recoverable from the
            ! numbers, and a consumer comparing a TDA energy with an RPA one
            ! has no way to notice.
            if (result%has_excited_states) then
               json_data%excitation_energies = result%excitation_energies
               if (allocated(result%excited_total_energies)) then
                  json_data%excited_total_energies = result%excited_total_energies
               end if
               if (allocated(result%oscillator_strengths)) then
                  json_data%oscillator_strengths = result%oscillator_strengths
               end if
               if (allocated(result%oscillator_strengths_velocity)) then
                  json_data%oscillator_strengths_velocity = &
                     result%oscillator_strengths_velocity
               end if
               if (allocated(result%transition_dipoles)) then
                  json_data%transition_dipoles = result%transition_dipoles
               end if
               if (allocated(result%transition_velocities)) then
                  json_data%transition_velocities = result%transition_velocities
               end if
               if (allocated(result%transition_dipole_origin)) then
                  json_data%transition_dipole_origin = result%transition_dipole_origin
               end if
               if (allocated(result%nto_leading_weight)) then
                  json_data%nto_leading_weight = result%nto_leading_weight
               end if
               if (allocated(result%excited_spin_square)) then
                  json_data%excited_spin_square = result%excited_spin_square
               end if
               if (allocated(result%state_spin)) then
                  json_data%state_spin = result%state_spin
               end if
               json_data%excited_method = config%method_config%excited%method
               json_data%excited_spin = config%method_config%excited%spin
               if (allocated(result%soc_level_energies)) then
                  json_data%soc_singlet_states = result%soc_singlet_states
                  json_data%soc_triplet_states = result%soc_triplet_states
                  json_data%soc_ground_triplet = result%soc_ground_triplet
                  json_data%soc_singlet_triplet = result%soc_singlet_triplet
                  json_data%soc_level_energies = result%soc_level_energies
                  json_data%soc_level_singlet_weight = result%soc_level_singlet_weight
                  if (allocated(result%soc_level_oscillator_strength)) then
                     json_data%soc_level_oscillator_strength = result%soc_level_oscillator_strength
                     json_data%soc_lowest_triplet = result%soc_lowest_triplet
                     json_data%soc_phosphorescence_levels = result%soc_phosphorescence_levels
                     json_data%soc_phosphorescence_weight = result%soc_phosphorescence_weight
                     json_data%soc_phosphorescence_rates = result%soc_phosphorescence_rates
                     json_data%soc_phosphorescence_lifetime = result%soc_phosphorescence_lifetime
                  end if
                  json_data%spin_orbit_operator = config%method_config%excited%spin_orbit
               end if
               json_data%has_excited_states = .true.
            end if

            ! State-averaged CASSCF, when `keywords.mcscf.n_states` asked for
            ! more than one.
            if (result%has_mcscf_states) then
               json_data%mcscf_state_energies = result%mcscf_state_energies
               json_data%mcscf_state_spins = result%mcscf_state_spins
               json_data%mcscf_state_weights = result%mcscf_state_weights
               if (allocated(result%mcscf_state_gradients)) then
                  json_data%mcscf_state_gradients = result%mcscf_state_gradients
                  json_data%mcscf_gradient_roots = result%mcscf_gradient_roots
               end if
               if (allocated(result%mcscf_nac_pairs)) then
                  json_data%mcscf_nac_pairs = result%mcscf_nac_pairs
                  json_data%mcscf_nac_couplings = result%mcscf_nac_couplings
                  json_data%mcscf_nac_interstate = result%mcscf_nac_interstate
                  json_data%mcscf_nac_csf = result%mcscf_nac_csf
                  json_data%mcscf_nac_energy_diff = result%mcscf_nac_energy_diff
               end if
               json_data%has_mcscf_states = .true.
            end if

            ! Whether the reference the whole calculation rests on
            ! is a minimum, when `keywords.scf.stability` asked.
            if (result%has_stability) then
               json_data%stability_stable = result%stability_stable
               json_data%stability_curvature = result%stability_curvature
               json_data%stability_has_curvature = &
                  result%stability_has_curvature
               json_data%stability_rotations = result%stability_rotations
               json_data%has_stability = .true.
            end if
         end if
      end block
      call result%destroy()

   end subroutine unfragmented_calculation

end submodule mqc_unfragmented_workflow
