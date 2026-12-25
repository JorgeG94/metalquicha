!! Fragment-level entry point for cuEST-backed SCF calculations
module mqc_cuest_driver
   !! One place where a `physical_fragment_t` becomes a converged SCF result.
   !!
   !! Hartree-Fock and Kohn-Sham both come through here; they differ only in
   !! whether a functional is named.
   use pic_types, only: dp
   use mqc_string_utils, only: int_to_text
   use mqc_error, only: error_t, ERROR_VALIDATION, ERROR_GENERIC
   use pic_logger, only: logger => global_logger
   use pic_io, only: to_char
   use mqc_cgto, only: molecular_basis_type
   use mqc_elements, only: element_number_to_symbol
   use mqc_basis_utils, only: find_basis_file
   use mqc_json_basis_reader, only: build_molecular_basis_json, check_basis_has_its_ecp
   use mqc_physical_fragment, only: physical_fragment_t
   use mqc_result_types, only: calculation_result_t, SCF_CONVERGED, SCF_NOT_CONVERGED, &
                               scf_not_converged_message, &
                               frontier_orbitals
   use mqc_cuest_context, only: cuest_context_t, get_cuest_context
   use mqc_cuest_integrals, only: cuest_system_t
   use mqc_cuest_functionals, only: functional_name_to_id
   use mqc_cuest_scf, only: scf_result_t, run_rhf_scf, run_uks_scf, spin_occupations, &
                            SCF_GUESS_CORE, SCF_GUESS_GWH, SCF_GUESS_SAC
   use mqc_cuest_atomic_guess, only: build_sac_guess, atom_ao_counts
   use mqc_population_analysis, only: ao_owner_from_counts, mulliken_atomic_charges, &
                                      mulliken_atomic_spin_populations
   use mqc_cuest_gradient, only: compute_scf_gradient
   use mqc_cuest_iface, only: cuest_scf_settings_t
   use mqc_dft_grid, only: grid_level_radial, grid_level_angular
   use mqc_scf_convergence, only: scf_convergence_t, parse_convergence_metric, &
                                  CONV_METRIC_DENSITY
   implicit none
   private

   public :: run_cuest_scf         !! Fragment -> converged result

contains

   subroutine run_cuest_scf(settings, fragment, result, want_gradient)
      !! Run a cuEST SCF for one fragment, restricted or unrestricted
      !!
      !! With `want_gradient`, the analytic nuclear gradient is evaluated from
      !! the converged density before the cuEST objects are torn down.
      type(cuest_scf_settings_t), intent(in) :: settings
      type(physical_fragment_t), intent(in) :: fragment
      type(calculation_result_t), intent(inout) :: result
      logical, intent(in), optional :: want_gradient

      type(cuest_context_t), pointer :: context
      type(cuest_system_t) :: system
      type(scf_result_t) :: scf
      type(molecular_basis_type) :: orbital_basis, auxiliary_basis
      type(error_t) :: error
      real(dp), allocatable :: gradient(:, :)
      real(dp), allocatable :: guess_alpha(:, :), guess_beta(:, :)
      type(molecular_basis_type), allocatable :: atom_bases(:), atom_aux_bases(:)
      integer :: guess_type, n_guess_columns
      integer :: n_radial, n_angular
      type(scf_convergence_t) :: conv
      logical :: metric_ok
      character(len=8), allocatable :: element_symbols(:)
      integer :: iatom, functional_id, n_alpha, n_beta
      logical :: need_gradient, unrestricted, occupations_ok

      need_gradient = .false.
      if (present(want_gradient)) need_gradient = want_gradient

      ! A counterpoise term's ghost centres keep their element, and the system
      ! built below takes a nucleus of that charge for every atom while the
      ! electron count leaves the ghosts out: a different, highly charged
      ! molecule rather than a basis-set correction. Refused until this backend
      ! can place a centre with basis functions and no nucleus.
      if (any(fragment%ghost_mask())) then
         call error%set(ERROR_VALIDATION, "this fragment has ghost atoms -- a "// &
                        "counterpoise term -- and the GPU backend cannot yet take a "// &
                        "centre with basis functions and no nucleus, so it would put "// &
                        "a nucleus on every ghost. Ask for backend 'libcint', or drop "// &
                        "keywords.fragmentation.counterpoise.")
         call record_failure(result, error)
         return
      end if

      ! cuEST exposes ECP entry points and this backend calls none of them, so
      ! an ECP deck would run all-electron, converge, and report a number
      ! hundreds of Hartree out. Refused by name until those are wired.
      if (len_trim(settings%ecp_set) > 0) then
         call error%set(ERROR_VALIDATION, "model.ecp is set, but the GPU backend does "// &
                        "not apply effective core potentials: cuEST provides the entry "// &
                        "points and this backend does not yet call them, so the "// &
                        "calculation would silently run all-electron. Refused rather "// &
                        "than answered wrongly; the CPU backend carries it.")
         call record_failure(result, error)
         return
      end if

      if (trim(settings%relativistic) /= "none") then
         call error%set(ERROR_VALIDATION, "model.relativistic '"// &
                        trim(settings%relativistic)//"' is not carried by the GPU "// &
                        "backend, which builds its own non-relativistic core "// &
                        "Hamiltonian. Refused rather than answered wrongly; the CPU "// &
                        "backend carries it.")
         call record_failure(result, error)
         return
      end if

      ! This backend's DIIS is device-resident and Pulay-only -- there is no
      ! EDIIS or ADIIS under `backends/cuest` -- so anything else is refused
      ! rather than run as DIIS without saying so. The unimplemented and the
      ! misspelled go through the one branch.
      if (len_trim(settings%accelerator) > 0 .and. &
          trim(adjustl(settings%accelerator)) /= "diis") then
         call error%set(ERROR_VALIDATION, "keywords.scf.accelerator is '"// &
                        trim(settings%accelerator)//"', and the GPU backend has only "// &
                        "DIIS: its extrapolation is device-resident and no energy-based "// &
                        "scheme is implemented there. Refused rather than run as DIIS "// &
                        "without saying so. Use the CPU backend for EDIIS, ADIIS or "// &
                        "SOSCF, or drop the keyword.")
         call record_failure(result, error)
         return
      end if

      ! The same refusal for the other spelling of the same request. There is
      ! no orbital-rotation Hessian under `backends/cuest`, so a Newton phase
      ! cannot be run here; a deck that asked for one would otherwise get a
      ! plain DIIS SCF and no indication that it had.
      if (settings%restricted_open) then
         call error%set(ERROR_VALIDATION, "model.restricted_open asks for a "// &
                        "restricted open-shell reference, which the cuEST backend "// &
                        "does not have. Refused rather than run unrestricted "// &
                        "without saying so. Use the CPU backend.")
         call record_failure(result, error)
         return
      end if
      if (settings%raman) then
         call error%set(ERROR_VALIDATION, "properties.raman asks for Raman "// &
                        "activities, which the cuEST backend does not have. "// &
                        "Refused rather than run without them. Use the CPU backend.")
         call record_failure(result, error)
         return
      end if
      if (settings%gdm) then
         call error%set(ERROR_VALIDATION, "keywords.scf.gdm asks for geometric "// &
                        "direct minimisation, which the cuEST backend does not "// &
                        "have. Refused rather than run as DIIS without saying so. "// &
                        "Use the CPU backend, or drop the keyword.")
         call record_failure(result, error)
         return
      end if
      if (settings%second_order) then
         call error%set(ERROR_VALIDATION, "keywords.scf.second_order (or "// &
                        "keywords.scf.accelerator 'soscf') asks for a trust-region "// &
                        "Newton finish, and the GPU backend has no orbital-rotation "// &
                        "Hessian to take one with. Refused rather than run as DIIS "// &
                        "without saying so. Use the CPU backend, or drop the keyword.")
         call record_failure(result, error)
         return
      end if

      ! ---- which functional, if any ----------------------------------------
      if (len_trim(settings%functional) == 0) then
         functional_id = -1   ! pure Hartree-Fock, no XC plan
      else
         call functional_name_to_id(settings%functional, functional_id, error)
         if (error%has_error()) then
            call record_failure(result, error)
            return
         end if
      end if

      ! ---- basis sets -------------------------------------------------------
      allocate (element_symbols(fragment%n_atoms))
      do iatom = 1, fragment%n_atoms
         element_symbols(iatom) = element_number_to_symbol(fragment%element_numbers(iatom))
      end do

      call load_basis(settings%basis_set, element_symbols, orbital_basis, error, "orbital")
      if (error%has_error()) then
         call record_failure(result, error)
         return
      end if

      call load_basis(settings%aux_basis_set, element_symbols, auxiliary_basis, error, "auxiliary")
      if (error%has_error()) then
         call record_failure(result, error)
         return
      end if

      ! ---- per-rank handle and device scratch -------------------------------
      !
      ! One handle and one set of scratch pools per rank, reused by every
      ! fragment that rank evaluates. `device_rank` spreads ranks across the
      ! node's GPUs and is ignored after the first call: the context is created
      ! once and then shared.
      call get_cuest_context(settings%device_rank, context, error)
      if (error%has_error()) then
         call record_failure(result, error)
         return
      end if

      ! A level shift is not implemented on this backend, and the gap is
      ! documented in scf_convergence.rst rather than being a secret. Refused
      ! rather than accepted and ignored: silently running an unshifted SCF for
      ! a deck that asked for a shift is the failure being removed here, and
      ! implementing GPU level shifting is a feature that wants its own change,
      ! a validated number and that document updated in the same breath.
      if (settings%level_shift /= 0.0_dp) then
         call error%set(ERROR_VALIDATION, "keywords.scf.level_shift is set, and the GPU "// &
                        "backend does not implement level shifting. Refused rather than "// &
                        "run unshifted without saying so. Use the CPU backend, or drop "// &
                        "the keyword.")
         call record_failure(result, error)
         return
      end if

      ! ---- what counts as converged? ----------------------------------------
      !
      ! `keywords.scf.convergence_metric` reached this backend and was never
      ! read; the test was hardcoded in both loops. The rule is built here and
      ! both loops consult it, so the metric names work on the GPU.
      !
      ! **This does not make a threshold portable between backends.** The CPU
      ! measures the commutator as a max element and this one as a Frobenius
      ! norm over the whole matrix, so the same number means different things on
      ! the two; the asymmetry predates this and is documented in
      ! scf_convergence.rst. Naming the metric now works. Carrying a tolerance
      ! across still does not.
      call parse_convergence_metric(settings%convergence_metric, conv%metric, metric_ok)
      if (.not. metric_ok) then
         call error%set(ERROR_VALIDATION, "keywords.scf.convergence_metric is '"// &
                        trim(settings%convergence_metric)//"', which is not a metric.")
         call record_failure(result, error)
         return
      end if
      if (conv%metric == CONV_METRIC_DENSITY) then
         call error%set(ERROR_VALIDATION, "keywords.scf.convergence_metric is 'density', "// &
                        "and this backend never forms a density RMS -- its SCF converges "// &
                        "on the energy and the commutator. Refused rather than answered "// &
                        "with a quantity that is not computed. Use 'standard', 'energy' "// &
                        "or 'commutator', or the CPU backend.")
         call record_failure(result, error)
         return
      end if
      conv%tolerance = settings%energy_tol
      conv%gradient_tolerance = settings%grad_tol

      ! ---- which initial guess? ---------------------------------------------
      !
      ! Same principle as the two refusals above: an unhandled name is refused
      ! rather than answered with GWH, so a deck asking for `sad` cannot get a
      ! GWH run with nothing said, and a misspelling is caught rather than
      ! quietly accepted.
      !
      ! `auto` and `gwh` are GWH deliberately, not by default: `auto` means
      ! "the backend picks" and this backend picks GWH, having measured it.
      select case (trim(adjustl(settings%guess)))
      case ("core")
         guess_type = SCF_GUESS_CORE
      case ("sac")
         guess_type = SCF_GUESS_SAC
      case ("", "auto", "gwh")
         guess_type = SCF_GUESS_GWH
      case default
         call error%set(ERROR_VALIDATION, "keywords.scf.guess is '"// &
                        trim(settings%guess)//"', and the GPU backend implements only "// &
                        "'core', 'sac' and 'gwh' ('auto' resolves to gwh here). "// &
                        "Refused rather than run as GWH without saying so. Use the CPU "// &
                        "backend for 'sad' or 'basis_set_projection'.")
         call record_failure(result, error)
         return
      end select

      ! ---- restricted or unrestricted? --------------------------------------
      !
      ! An odd electron count forces unrestricted whatever the input claims, so
      ! a mis-stated multiplicity is a validation error rather than a silently
      ! halved odd electron count.
      call spin_occupations(fragment%nelec, fragment%multiplicity, n_alpha, n_beta, occupations_ok)
      if (.not. occupations_ok) then
         call error%set(ERROR_VALIDATION, "Electron count and multiplicity are inconsistent")
         call record_failure(result, error)
         return
      end if
      unrestricted = (fragment%multiplicity /= 1) .or. (mod(fragment%nelec, 2) /= 0) &
                     .or. settings%unrestricted

      ! ---- how fine a quadrature? -------------------------------------------
      !
      ! `keywords.dft.grid_level` reached this backend and was never read: the
      ! driver passed `settings%radial_points` and `angular_points` straight
      ! through, and those stay at their 75/302 defaults unless a deck named
      ! counts explicitly. A deck asking for level 6 therefore ran level 3 and
      ! reported success -- a wrong number rather than a slow one, which is why
      ! this one is worth more than the rest of the group put together.
      !
      ! **The GPU grid is uniform and the CPU's is per-period, so this cannot be
      ! a translation.** `build_atom_grids` takes one radial count and one
      ! angular order for every atom, with the element entering only through the
      ! Ahlrichs radius. Resolving the level per period and taking the maximum
      ! over the elements actually present is the honest reading: every atom
      ! then gets a grid at least as fine as the CPU would give it, so the level
      ! means what it says and cannot silently coarsen anything. It will not
      ! reproduce a CPU number to the last digit, because a uniform grid is not
      ! the same quadrature -- that is a property of the backend, not of this.
      !
      ! A non-positive level means the deck named counts instead, which the
      ! adapter signals by setting the level to -1; those win untouched.
      n_radial = settings%radial_points
      n_angular = settings%angular_points
      if (settings%grid_level > 0) then
         n_radial = 0
         n_angular = 0
         do iatom = 1, size(fragment%element_numbers)
            n_radial = max(n_radial, &
                           grid_level_radial(fragment%element_numbers(iatom), settings%grid_level))
            n_angular = max(n_angular, &
                            grid_level_angular(fragment%element_numbers(iatom), settings%grid_level))
         end do
         if (settings%verbose) then
            call logger%info("  XC grid: level "//trim(to_char(settings%grid_level))// &
                             " resolves to "//trim(to_char(n_radial))//" radial x "// &
                             trim(to_char(n_angular))//" angular, uniform over atoms")
         end if
      end if

      ! ---- superposed atomic guess, if asked for ----------------------------
      !
      ! Built before the molecular system so its width is known: the guess
      ! carries the summed atomic occupations, usually more columns than the
      ! molecule has electrons, and the device pools are sized for that up front.
      n_guess_columns = 0
      if (guess_type == SCF_GUESS_SAC) then
         call build_atom_bases(settings, element_symbols, atom_bases, atom_aux_bases, error)
         if (.not. error%has_error()) then
            call build_sac_guess(context, fragment%element_numbers, orbital_basis, &
                                 auxiliary_basis, settings%spherical, functional_id, &
                                 n_radial, n_angular, &
                                 atom_bases, atom_aux_bases, guess_alpha, guess_beta, error)
         end if
         if (error%has_error()) then
            call record_failure(result, error)
            return
         end if
         n_guess_columns = size(guess_alpha, 2) + size(guess_beta, 2)
      end if

      ! ---- build, solve, tear down ------------------------------------------
      if (unrestricted) then
         call system%create(context, fragment%element_numbers, fragment%coordinates, &
                            orbital_basis, auxiliary_basis, settings%spherical, &
                            n_alpha, functional_id, n_radial, &
                            n_angular, error, n_occ_beta=n_beta, &
                            n_guess_columns=n_guess_columns, pcm=settings%pcm)
      else
         call system%create(context, fragment%element_numbers, fragment%coordinates, &
                            orbital_basis, auxiliary_basis, settings%spherical, &
                            fragment%nelec/2, functional_id, n_radial, &
                            n_angular, error, &
                            n_guess_columns=n_guess_columns, pcm=settings%pcm)
      end if

      if (.not. error%has_error()) then
         if (unrestricted) then
            if (guess_type == SCF_GUESS_SAC) then
               call run_uks_scf(system, context, fragment%element_numbers, fragment%coordinates, &
                                fragment%nelec, fragment%multiplicity, settings%max_iter, &
                                settings%energy_tol, settings%density_tol, settings%use_diis, &
                                settings%diis_size, settings%verbose, scf, error, &
                                guess=guess_type, guess_alpha=guess_alpha, guess_beta=guess_beta, &
                                grad_tol=settings%grad_tol, convergence=conv)
            else
               call run_uks_scf(system, context, fragment%element_numbers, fragment%coordinates, &
                                fragment%nelec, fragment%multiplicity, settings%max_iter, &
                                settings%energy_tol, settings%density_tol, settings%use_diis, &
                                settings%diis_size, settings%verbose, scf, error, guess=guess_type, &
                                grad_tol=settings%grad_tol, convergence=conv)
            end if
         else
            if (guess_type == SCF_GUESS_SAC) then
               call run_rhf_scf(system, context, fragment%element_numbers, fragment%coordinates, &
                                fragment%nelec, settings%max_iter, settings%energy_tol, &
                                settings%density_tol, settings%use_diis, settings%diis_size, &
                                settings%verbose, scf, error, guess=guess_type, &
                                guess_alpha=guess_alpha, guess_beta=guess_beta, &
                                grad_tol=settings%grad_tol, convergence=conv)
            else
               call run_rhf_scf(system, context, fragment%element_numbers, fragment%coordinates, &
                                fragment%nelec, settings%max_iter, settings%energy_tol, &
                                settings%density_tol, settings%use_diis, settings%diis_size, &
                                settings%verbose, scf, error, guess=guess_type, &
                                grad_tol=settings%grad_tol, convergence=conv)
            end if
         end if
      end if

      if (need_gradient .and. .not. error%has_error()) then
         call compute_scf_gradient(system, fragment%element_numbers, fragment%coordinates, &
                                   scf, gradient, error)
      end if

      call system%destroy()
      call orbital_basis%destroy()
      call auxiliary_basis%destroy()

      if (error%has_error()) then
         call record_failure(result, error)
         return
      end if

      result%energy%scf = scf%total_energy
      result%has_energy = .true.

      if (scf%converged) then
         result%scf_status = SCF_CONVERGED
      else
         result%scf_status = SCF_NOT_CONVERGED
      end if
      result%scf_iterations = scf%iterations

      ! cuEST reports eigenvalues but not occupations, so they are rebuilt from
      ! the electron count: doubly occupied up to nelec/2 for a closed shell,
      ! singly up to n_alpha when unrestricted.
      if (allocated(scf%orbital_energies)) then
         block
            real(dp), allocatable :: occupations(:)
            integer :: n_orb, n_filled, iorb

            n_orb = size(scf%orbital_energies)
            allocate (occupations(n_orb))
            occupations = 0.0_dp
            if (unrestricted) then
               n_filled = (fragment%nelec + (fragment%multiplicity - 1))/2
               do iorb = 1, min(n_filled, n_orb)
                  occupations(iorb) = 1.0_dp
               end do
            else
               n_filled = fragment%nelec/2
               do iorb = 1, min(n_filled, n_orb)
                  occupations(iorb) = 2.0_dp
               end do
            end if
            call frontier_orbitals(scf%orbital_energies, occupations, &
                                   result%homo, result%lumo, result%has_orbitals)
         end block
      end if

      ! Same policy as xTB: an SCF that ran out of iterations must not stop the
      ! job on one backend and pass silently on the other.
      if (.not. scf%converged .and. .not. settings%allow_crap_scf) then
         call error%set(ERROR_GENERIC, scf_not_converged_message(scf%iterations))
         call record_failure(result, error)
         return
      end if

      if (scf%has_dipole) then
         result%dipole = scf%dipole
         result%has_dipole = .true.
      end if

      ! Atomic charges, from the density this calculation converged to. Done
      ! while `system` is still alive, since it owns the overlap.
      !
      ! The arithmetic is `mqc_population_analysis`, the same code the CPU path
      ! runs; only the AO-to-atom map differs. cuEST lays its AO basis out per
      ! atom in atom order, so a count per atom is the whole of it.
      if (allocated(settings%charges_scheme)) then
         block
            real(dp), allocatable :: q(:), q_spin(:), s_ao(:, :), spin_density(:, :)
            integer, allocatable :: counts(:), owner(:)
            type(error_t) :: analysis_error
            logical :: open_shell

            call analysis_error%clear()
            open_shell = allocated(scf%density_beta)

            select case (trim(settings%charges_scheme))
            case ("mulliken")
               allocate (counts(size(fragment%element_numbers)))
               call atom_ao_counts(orbital_basis,.not. orbital_basis%is_cartesian(), counts)
               call ao_owner_from_counts(counts, owner)
               call system%compute_overlap(s_ao, analysis_error)

               if (.not. analysis_error%has_error()) then
                  ! `scf%density` is already the total on this backend -- the
                  ! unrestricted path stores density_a + density_b there, where
                  ! the CPU path stores alpha alone. So the spin density is
                  ! total - 2*beta, not the difference of the two stored
                  ! matrices.
                  call mulliken_atomic_charges(owner, real(fragment%element_numbers, dp), &
                                               scf%density, s_ao, q, analysis_error)
               end if
               if (open_shell .and. .not. analysis_error%has_error()) then
                  spin_density = scf%density - 2.0_dp*scf%density_beta
                  call mulliken_atomic_spin_populations(owner, size(fragment%element_numbers), &
                                                        spin_density, s_ao, q_spin, &
                                                        analysis_error)
               end if
            case ("chelpg")
               ! The fit needs the electrostatic potential at points off the
               ! atoms, which this backend has no integral for.
               call analysis_error%set(ERROR_GENERIC, "CHELPG charges are not implemented "// &
                                       "on the GPU backend; it builds no electrostatic "// &
                                       "potential integrals. Use 'mulliken' here, or run "// &
                                       "CHELPG on the CPU backend.")
            case ("hirshfeld")
               ! Its free atoms are solved by the CPU backend's spherical-atom
               ! SCF, which this backend does not carry.
               call analysis_error%set(ERROR_GENERIC, "Hirshfeld charges are not "// &
                                       "implemented on the GPU backend. Use 'mulliken' "// &
                                       "here, or run Hirshfeld on the CPU backend.")
            case ("mbis")
               call analysis_error%set(ERROR_GENERIC, "MBIS charges are not implemented "// &
                                       "on the GPU backend. Use 'mulliken' here, or run "// &
                                       "MBIS on the CPU backend.")
            case default
               call analysis_error%set(ERROR_GENERIC, "unknown charge scheme '"// &
                                       trim(settings%charges_scheme)// &
                                       "'; expected 'mulliken', 'chelpg', 'hirshfeld' "// &
                                       "or 'mbis'.")
            end select

            if (analysis_error%has_error()) then
               call logger%warning("  atomic charges could not be computed: "// &
                                   analysis_error%get_message())
            else
               call move_alloc(q, result%atomic_charges)
               if (allocated(q_spin)) call move_alloc(q_spin, result%spin_populations)
               result%charge_scheme = trim(settings%charges_scheme)
               result%has_charges = .true.
            end if
         end block
      end if

      ! Bond orders are refused rather than computed here, and the refusal is
      ! deliberate. The arithmetic is backend-independent -- the same
      ! `mqc_population_analysis` entry the CPU path calls, over this
      ! backend's own AO-to-atom counts -- but the spin convention is not:
      ! `scf%density` is the *total* on this backend where it is alpha on the
      ! CPU one, and Mayer's open-shell form is a sum over spins, so the one
      ! line that splits it is exactly the line that cannot be checked without
      ! a GPU. Saying so beats shipping an unverified factor of two.
      if (settings%nmr_shielding) then
         call logger%warning("  shieldings could not be computed: properties.nmr is "// &
                             "not implemented on the GPU backend. Run it on the CPU "// &
                             "backend.")
      end if
      if (settings%spin_spin_coupling) then
         call logger%warning("  spin-spin couplings could not be computed: properties.spin_spin_coupling is "// &
                             "not implemented on the GPU backend. Run it on the CPU "// &
                             "backend.")
      end if
      if (settings%electric_field_gradient) then
         call logger%warning("  the electric field gradient could not be computed: "// &
                             "properties.electric_field_gradient is not implemented "// &
                             "on the GPU backend. Run it on the CPU backend.")
      end if
      if (settings%polarizability) then
         call logger%warning("  the polarizability could not be computed: properties.polarizability is "// &
                             "not forwarded to cuEST. Run it on the CPU backend.")
      end if
      if (allocated(settings%bond_order_scheme)) then
         call logger%warning("  bond orders could not be computed: "// &
                             "properties.bond_orders is not implemented on the GPU "// &
                             "backend. Run it on the CPU backend, which computes the "// &
                             "same quantity from the same density.")
      end if

      if (need_gradient) then
         call move_alloc(gradient, result%gradient)
         result%has_gradient = .true.
      end if
   end subroutine run_cuest_scf

   subroutine build_atom_bases(settings, element_symbols, atom_bases, atom_aux_bases, error)
      !! One-atom orbital and auxiliary bases, for the free-atom guess runs
      type(cuest_scf_settings_t), intent(in) :: settings
      character(len=*), intent(in) :: element_symbols(:)
      type(molecular_basis_type), allocatable, intent(out) :: atom_bases(:), atom_aux_bases(:)
      type(error_t), intent(inout) :: error

      integer :: iatom, n_atoms

      n_atoms = size(element_symbols)
      allocate (atom_bases(n_atoms), atom_aux_bases(n_atoms))
      do iatom = 1, n_atoms
         call load_basis(settings%basis_set, element_symbols(iatom:iatom), &
                         atom_bases(iatom), error)
         if (error%has_error()) return
         call load_basis(settings%aux_basis_set, element_symbols(iatom:iatom), &
                         atom_aux_bases(iatom), error)
         if (error%has_error()) return
      end do
   end subroutine build_atom_bases

   subroutine load_basis(basis_name, element_symbols, mol_basis, error, role)
      !! Locate and parse a basis set for the atoms of a fragment
      !!
      !! Basis Set Exchange JSON is the only format; `find_basis_file` walks
      !! the search path and reports where it looked if nothing turns up.
      !!
      !! A Cartesian basis is refused: cuEST builds its AO shells pure and
      !! sizes every plan and device buffer from the spherical function count.
      character(len=*), intent(in) :: basis_name
      character(len=*), intent(in) :: element_symbols(:)
      type(molecular_basis_type), intent(out) :: mol_basis
      type(error_t), intent(out) :: error
      character(len=*), intent(in), optional :: role  !! "orbital" or "auxiliary", for diagnostics

      character(len=:), allocatable :: basis_path, what

      if (len_trim(basis_name) == 0) then
         call error%set(ERROR_VALIDATION, "No basis set specified")
         return
      end if

      call find_basis_file(basis_name, basis_path, error)
      if (error%has_error()) return

      call build_molecular_basis_json(basis_path, element_symbols, mol_basis, error)
      if (error%has_error()) return

      if (mol_basis%is_cartesian()) then
         what = "basis set"
         if (present(role)) what = trim(role)//" basis set"
         call error%set(ERROR_VALIDATION, "the "//what//" '"//trim(basis_name)// &
                        "' is Cartesian -- "//trim(basis_path)//" marks shells "// &
                        "'gto_cartesian', which is six d functions rather than five. "// &
                        "cuEST builds spherical shells only, so this basis cannot be "// &
                        "run on the GPU backend; use a spherical set such as cc-pVDZ "// &
                        "or def2-SVP, or run it on the CPU backend, which routes both.")
         return
      end if

      call check_basis_covers_atoms(basis_name, basis_path, element_symbols, mol_basis, error, role)
      if (error%has_error()) return
      call check_basis_has_its_ecp(basis_name, mol_basis, error)
   end subroutine load_basis

   subroutine check_basis_covers_atoms(basis_name, basis_path, element_symbols, mol_basis, error, role)
      !! Fail unless every atom came back with at least one shell
      !!
      !! Each reader has its own notion of an absent element, and a block that
      !! parses to nothing slips through all of them. cuEST would then build a
      !! system whose AO space omits that centre and converge an SCF for a
      !! different molecule.
      character(len=*), intent(in) :: basis_name, basis_path
      character(len=*), intent(in) :: element_symbols(:)
      type(molecular_basis_type), intent(in) :: mol_basis
      type(error_t), intent(inout) :: error
      character(len=*), intent(in), optional :: role

      character(len=:), allocatable :: what
      integer :: iatom

      what = "basis set"
      if (present(role)) what = trim(role)//" basis set"

      if (mol_basis%nelements /= size(element_symbols)) then
         call error%set(ERROR_VALIDATION, "The "//what//" "//trim(basis_name)// &
                        " produced entries for a different number of atoms than the fragment has")
         return
      end if

      do iatom = 1, size(element_symbols)
         if (mol_basis%elements(iatom)%nshells <= 0) then
            call error%set(ERROR_VALIDATION, "No "//what//" defined for element "// &
                           trim(adjustl(element_symbols(iatom)))//" (atom "//int_to_text(iatom)// &
                           ") in "//trim(basis_path)//". Add the element to the basis file or "// &
                           "choose a basis that covers it.")
            return
         end if
      end do
   end subroutine check_basis_covers_atoms

   subroutine record_failure(result, error)
      !! Mark a calculation as failed, carrying the diagnostic with it
      type(calculation_result_t), intent(inout) :: result
      type(error_t), intent(in) :: error

      result%error = error
      result%has_error = .true.
      result%has_energy = .false.
   end subroutine record_failure

end module mqc_cuest_driver
