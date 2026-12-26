!! Identifies the calculation that produced a number
module mqc_fingerprint
   !! A short hash of everything that decides a fragment energy, so a stored
   !! energy can be matched against the calculation asking to reuse it.
   !!
   !! In, because they change the number: coordinates, elements, charge and
   !! multiplicity; the periodic cell, if there is one; the monomer partition, since a term names monomers by index;
   !! the bonds, since they decide where caps go; the method, basis, functional
   !! and the thresholds the SCF converges to; the active space of a
   !! multiconfigurational method and what is done in it; and, when a counterpoise scheme
   !! is in use, which scheme and at what MBE level. Out: log level, output
   !! paths, rank counts, verbosity, GPU binding.
   !!
   !! Reals are hashed as their IEEE bits rather than as text, with negative
   !! zero normalised to positive so that an identical geometry cannot hash
   !! differently depending on how it was built.
   use pic_types, only: dp, int32, int64
   use mqc_physical_fragment, only: system_geometry_t
   use mqc_method_config, only: method_config_t, dft_config_t, pcm_config_t
   use mqc_calc_types, only: CALC_TYPE_HESSIAN
   use mqc_calculation_defaults, only: DEFAULT_DISPLACEMENT, DEFAULT_RESPONSE_TOL, &
                                       HESSIAN_METHOD_ANALYTIC
   use mqc_method_types, only: METHOD_TYPE_GFN1, METHOD_TYPE_GFN2, METHOD_TYPE_MCSCF, METHOD_TYPE_HF, &
                               METHOD_TYPE_DFT, METHOD_TYPE_MP2, METHOD_TYPE_MP2_F12, METHOD_TYPE_CCSD, &
                               METHOD_TYPE_CCSD_F12, METHOD_TYPE_CCSD_T_F12, &
                               METHOD_TYPE_CCSD_T
   use mqc_error, only: error_t
   use mqc_xc_spec, only: xc_spec_t, xc_spec_from_name
   use mqc_combinatorics, only: COUNTERPOISE_NONE
   use mqc_cuest_iface, only: parse_backend_name, method_runs_on_cuest, BACKEND_AUTO, BACKEND_CUEST
   use mqc_cuest_bridge, only: cuest_backend_available
   implicit none
   private

   public :: hasher_t
   public :: calculation_fingerprint
   public :: reference_is_fitted
   public :: FINGERPRINT_LEN

   integer, parameter :: FINGERPRINT_LEN = 16
      !! Hex digits in a fingerprint: 64 bits

   integer(int64), parameter :: FNV_OFFSET = -3750763034362895579_int64
      !! 14695981039346656037 as a signed 64-bit value
   integer(int64), parameter :: FNV_PRIME = 1099511628211_int64

   type :: hasher_t
      !! FNV-1a, accumulated field by field
      !!
      !! Order matters and is part of the identity: the same values fed in a
      !! different order give a different hash, which is what makes two arrays
      !! of the same numbers in different roles distinguishable.
      integer(int64), private :: state = FNV_OFFSET
   contains
      procedure :: byte => hash_byte
      procedure :: int => hash_int
      procedure :: int_array => hash_int_array
      procedure :: real => hash_real
      procedure :: real_array => hash_real_array
      procedure :: text => hash_text
      procedure :: flag => hash_flag
      procedure :: hex => hash_hex
   end type hasher_t

contains

   function calculation_fingerprint(sys_geom, config, calc_type, counterpoise_scheme, mbe_level) result(hex)
      !! The identity of a calculation: what it computes, and on what
      !!
      !! Two runs agreeing here may share energies. Two runs disagreeing may
      !! not, and the difference need not be visible -- swapping a functional
      !! leaves every array shape identical.
      !!
      !! The counterpoise scheme and the MBE level are hashed only when a
      !! scheme is in use.
      ! A term list with ghosts is a different list at every level, and a
      ! checkpoint of one scheme's rows must not satisfy another's. A run
      ! without counterpoise hashes exactly as it did before they were added,
      ! so its stored fingerprints still match.
      type(system_geometry_t), intent(in) :: sys_geom
      type(method_config_t), intent(in) :: config
      integer(int32), intent(in) :: calc_type
      integer, intent(in), optional :: counterpoise_scheme
         !! A `COUNTERPOISE_*` constant from `mqc_combinatorics`. Absent means
         !! `COUNTERPOISE_NONE`.
      integer, intent(in), optional :: mbe_level
         !! The many-body expansion level, `nlevel` of the deck. Hashed only
         !! with a counterpoise scheme; absent counts as 0.
      character(len=FINGERPRINT_LEN) :: hex

      type(hasher_t) :: h
      integer :: scheme, level

      scheme = COUNTERPOISE_NONE
      if (present(counterpoise_scheme)) scheme = counterpoise_scheme
      level = 0
      if (present(mbe_level)) level = mbe_level

      call h%text("mqc-fingerprint-v1")
      call add_system(h, sys_geom)
      call add_method(h, config)
      call h%int(int(calc_type))
      if (calc_type == CALC_TYPE_HESSIAN) call add_hessian(h, config)
      if (scheme /= COUNTERPOISE_NONE) then
         call h%text("counterpoise")
         call h%int(scheme)
         call h%int(level)
      end if
      hex = h%hex()
   end function calculation_fingerprint

   subroutine add_system(h, sys)
      !! Everything about the molecule and how it is cut up
      type(hasher_t), intent(inout) :: h
      type(system_geometry_t), intent(in) :: sys

      integer :: imon, islot

      call h%text("system")
      call h%int(sys%total_atoms)
      call h%int(sys%charge)
      call h%int(sys%multiplicity)
      if (allocated(sys%element_numbers)) call h%int_array(sys%element_numbers)
      if (allocated(sys%coordinates)) call h%real_array(reshape(sys%coordinates, &
                                                                [size(sys%coordinates)]))
      ! Guarded, so a system without one hashes as it did before cells existed.
      if (sys%cell%active) then
         call h%text("cell")
         call h%real_array(reshape(sys%cell%vectors, [9]))
      end if

      ! The partition. A term list names monomers by index, so term (1,2) is a
      ! different dimer under a different grouping of the same atoms.
      call h%text("monomers")
      call h%int(sys%n_monomers)
      if (allocated(sys%fragment_sizes)) then
         call h%int_array(sys%fragment_sizes)
         do imon = 1, sys%n_monomers
            do islot = 1, sys%fragment_sizes(imon)
               call h%int(sys%fragment_atoms(islot, imon))
            end do
         end do
      end if
      if (allocated(sys%fragment_charges)) call h%int_array(sys%fragment_charges)
      if (allocated(sys%fragment_multiplicities)) then
         call h%int_array(sys%fragment_multiplicities)
      end if

      ! Bonds decide where caps go, and a cap is an atom that was not there
      ! before. `is_broken` is derived from the partition hashed above, so it is
      ! not folded in separately.
      call h%text("bonds")
      if (allocated(sys%bonds)) then
         call h%int(size(sys%bonds))
         do imon = 1, size(sys%bonds)
            call h%int(sys%bonds(imon)%atom_i)
            call h%int(sys%bonds(imon)%atom_j)
            call h%int(sys%bonds(imon)%order)
         end do
      else
         call h%int(0)
      end if
      if (sys%cap_scale /= 1.0_dp) then
         call h%text("cap scale")
         call h%real(sys%cap_scale)
      end if
   end subroutine add_system

   subroutine add_method(h, config)
      !! Everything that decides what number a fragment gets
      !!
      !! Only the branch that will actually run is hashed. A deck carrying
      !! stale `dft` settings while running xTB would otherwise fingerprint
      !! differently from the same xTB calculation written cleanly, and the two
      !! compute the same thing. The excited-state block is the exception and
      !! sits outside the branches, because it is a question every method is
      !! asked and no method may answer by ignoring it.
      type(hasher_t), intent(inout) :: h
      type(method_config_t), intent(in) :: config

      type(pcm_config_t) :: usual_pcm

      call h%text("method")
      call h%int(int(config%method_type))

      select case (config%method_type)
      case (METHOD_TYPE_GFN1, METHOD_TYPE_GFN2)
         call h%text("xtb")
         call h%real(config%xtb%accuracy)
         call h%real(config%xtb%electronic_temp)
         call h%text(trim(config%xtb%solvent))
         call h%text(trim(config%xtb%solvation_model))
         call h%flag(config%xtb%use_cds)
         call h%flag(config%xtb%use_shift)
         call h%real(config%xtb%dielectric)
         call h%int(config%xtb%cpcm_nang)
         call h%real(config%xtb%cpcm_rscale)
         ! maxiter is in because it decides whether the SCF converged, and an
         ! energy from a run that stopped early is not the same number.
         call h%int(config%scf%max_iter)

      case default
         ! HF, DFT and anything else built on the SCF.
         call h%text(trim(config%basis_set))
         call h%flag(config%use_spherical)
         ! The angular form the deck asked for, which `use_spherical` above is
         ! not: that one is hardcoded true and is the flag cuEST builds its AO
         ! shells with, so it hashes the same for every run. `scf%cartesian` is
         ! the one that changes the answer -- above p the two forms span
         ! different spaces, so they are different energies.
         call h%flag(config%scf%cartesian)
         call h%text(trim(config%scf%aux_basis_set))
         ! Whether it was asked for, not only what it is: a double hybrid fits
         ! its perturbative term when a deck names an auxiliary basis and not
         ! when one merely defaulted.
         call h%flag(config%scf%aux_basis_named)
         call h%text(trim(config%scf%guess))
         call h%flag(config%scf%unrestricted)
         call h%int(config%scf%max_iter)
         call h%real(config%scf%energy_convergence)
         call h%real(config%scf%density_convergence)
         ! The commutator threshold is half of the convergence test on both
         ! backends, so two runs differing only in it hold different densities.
         ! Zero -- the sentinel for "derive it" -- hashes as a request distinct
         ! from any number a deck could name, since what a backend derives
         ! depends on which backend it is.
         call h%real(config%scf%gradient_convergence)
         if (config%method_type == METHOD_TYPE_DFT) then
            call h%text("dft")
            call h%text(trim(config%dft%functional))
            call h%text(trim(config%dft%grid_type))
            call h%int(config%dft%radial_points)
            call h%int(config%dft%angular_points)
            call add_dft_extras(h, config%dft)
         end if
         ! Tagged and guarded, so an exact reference hashes as it always did.
         if (reference_is_fitted(config, cuest_backend_available())) then
            call h%text("fitted reference")
            call h%flag(config%scf%cosx)
            if (config%scf%cosx) then
               call h%int(config%scf%cosx_grid)
               call h%flag(config%scf%cosx_final_grid)
            end if
         end if
         if (runs_correlation(config)) call add_correlation(h, config)
         if (config%method_type == METHOD_TYPE_MCSCF) call add_mcscf(h, config)
         ! Each is tagged, and hashed only where it is set, so that a deck
         ! without them keeps its fingerprint.
         if (len_trim(config%ecp_set) > 0) then
            call h%text("ecp")
            call h%text(trim(config%ecp_set))
         end if
         if (trim(config%relativistic) /= "none") then
            call h%text("relativistic")
            call h%text(trim(config%relativistic))
         end if
         if (config%scf%linear_dependence > 0.0_dp) then
            call h%text("linear dependence")
            call h%real(config%scf%linear_dependence)
         end if
         if (trim(config%scf%convergence_metric) /= "standard") then
            call h%text("convergence metric")
            call h%text(trim(config%scf%convergence_metric))
         end if
         if (config%neo%active) call add_neo(h, config)
         ! The continuum. Without these a checkpoint written in the gas phase
         ! would satisfy a deck that asked for solvent.
         if (config%pcm%enabled) then
            call h%text("pcm")
            call h%text(trim(config%pcm%method))
            call h%real(config%pcm%dielectric)
            call h%int(config%pcm%angular_points)
            call h%real(config%pcm%radii_scale)
            call h%real(config%pcm%zeta)
            if (trim(config%pcm%correlation) /= "none") then
               call h%text("pcm correlation")
               call h%text(trim(config%pcm%correlation))
            end if
            if (config%pcm%tolerance /= usual_pcm%tolerance) then
               call h%text("pcm tolerance")
               call h%real(config%pcm%tolerance)
            end if
         end if
      end select

      ! The excitations, when any were asked for, outside the select because
      ! every method type is asked the same question. A backend that cannot
      ! answer it refuses -- xTB does, in `mqc_method_xtb` -- and hashing it
      ! only under the branch that can compute it left a hole: a zero-root and
      ! a five-root xTB deck shared a fingerprint, so the wrong checkpoint
      ! would have been reused had the refusal ever been lifted quietly.
      ! Without these a checkpoint holding three roots would satisfy a deck
      ! asking for ten, and a TDA run would satisfy an RPA one -- same
      ! reference, same total energy, different answer to the question the
      ! deck asked. `max_iter`, `max_subspace` and `batch` are deliberately
      ! absent: they say how the same roots are reached, not which roots they
      ! are. Guarded on `enabled`, so a deck that asks for none hashes exactly
      ! as it did before the block existed.
      ! A different wavefunction, so a different energy. Tagged and guarded
      ! as the excited-state block is, so every deck without it hashes as it
      ! did before the keyword existed.
      if (config%scf%restricted_open) call h%text("restricted_open")
      if (config%excited%enabled) then
         call h%text("excited")
         call h%int(config%excited%n_states)
         call h%text(trim(config%excited%method))
         call h%text(trim(config%excited%spin))
         call h%text(trim(config%excited%spin_orbit))
         call h%real(config%excited%tolerance)
      end if
   end subroutine add_method

   subroutine add_hessian(h, config)
      !! How a second derivative is made, where the deck changed it
      type(hasher_t), intent(inout) :: h
      type(method_config_t), intent(in) :: config

      if (config%hessian_method /= HESSIAN_METHOD_ANALYTIC) then
         call h%text("hessian method")
         call h%int(config%hessian_method)
      end if
      if (config%hessian_displacement /= DEFAULT_DISPLACEMENT) then
         call h%text("hessian displacement")
         call h%real(config%hessian_displacement)
      end if
      if (config%hessian_response_tol /= DEFAULT_RESPONSE_TOL) then
         call h%text("hessian response tolerance")
         call h%real(config%hessian_response_tol)
      end if
   end subroutine add_hessian

   subroutine add_dft_extras(h, dft)
      !! The grid level, the cut-offs and the dispersion, where a deck set them
      type(hasher_t), intent(inout) :: h
      type(dft_config_t), intent(in) :: dft

      type(dft_config_t) :: usual

      if (dft%grid_level /= usual%grid_level) then
         call h%text("grid level")
         call h%int(dft%grid_level)
      end if
      if (dft%nlc_grid_level /= usual%nlc_grid_level) then
         call h%text("nlc grid level")
         call h%int(dft%nlc_grid_level)
      end if
      if (dft%screening_tolerance /= usual%screening_tolerance) then
         call h%text("grid screening")
         call h%real(dft%screening_tolerance)
      end if
      ! Zero and below all keep the whole grid.
      if (dft%small_rho_cutoff > 0.0_dp) then
         call h%text("small rho cutoff")
         call h%real(dft%small_rho_cutoff)
      end if
      if (dft%use_dispersion) then
         call h%text("dispersion")
         call h%text(trim(dft%dispersion_type))
      end if
   end subroutine add_dft_extras

   subroutine add_neo(h, config)
      !! Which nuclei have orbitals, in what basis, and how they correlate
      type(hasher_t), intent(inout) :: h
      type(method_config_t), intent(in) :: config

      integer :: i

      call h%text("neo")
      call h%text(trim(config%neo%nuclear_basis))
      call h%text(trim(config%neo%epc))
      call add_optional_ints(h, config%neo%quantum_indices)
      call h%flag(allocated(config%neo%quantum_symbols))
      if (.not. allocated(config%neo%quantum_symbols)) return
      call h%int(size(config%neo%quantum_symbols))
      do i = 1, size(config%neo%quantum_symbols)
         call h%text(trim(config%neo%quantum_symbols(i)))
      end do
   end subroutine add_neo

   subroutine add_mcscf(h, config)
      !! The active space, what is optimised in it and what is added on top
      !!
      !! Always tagged: no fingerprint of a multiconfigurational run from before
      !! this block existed matches one made since.
      ! A checkpoint written then does not say which active space it holds, so
      ! it has to be refused rather than matched to the default one.
      type(hasher_t), intent(inout) :: h
      type(method_config_t), intent(in) :: config

      integer :: i

      associate (mcscf => config%mcscf)
         call h%text("mcscf")
         call h%flag(mcscf%optimize_orbitals)
         call h%int(mcscf%n_active_electrons)
         call h%int(mcscf%n_active_orbitals)
         call h%int(mcscf%n_inactive_orbitals)
         call h%flag(mcscf%full_valence)
         call h%flag(allocated(mcscf%avas_orbitals))
         if (allocated(mcscf%avas_orbitals)) then
            call h%int(size(mcscf%avas_orbitals))
            do i = 1, size(mcscf%avas_orbitals)
               call h%text(trim(mcscf%avas_orbitals(i)))
            end do
            call h%real(mcscf%avas_threshold)
         end if

         call h%text("ormas")
         call add_optional_ints(h, mcscf%ormas_subspaces)
         call add_optional_ints(h, mcscf%ormas_min_electrons)
         call add_optional_ints(h, mcscf%ormas_max_electrons)
         call h%int(mcscf%ormas_lone_pair_holes)
         call add_optional_ints(h, mcscf%ormas_lone_pairs)
         ! Only where it is asked for, so that the checkpoints of every run
         ! that does not are still their own.
         if (mcscf%ormas_atomic_partition) call h%text("atomic lone pairs")
         if (.not. mcscf%ormas_coupled_steps) call h%text("steps at a fixed CI vector")

         call h%text("frozen core")
         call h%flag(mcscf%freeze_core)
         if (mcscf%freeze_core) call h%int(mcscf%n_frozen_core)

         call h%text("states")
         call h%int(mcscf%n_states)
         call h%flag(allocated(mcscf%state_weights))
         if (allocated(mcscf%state_weights)) call h%real_array(mcscf%state_weights)
         call add_optional_ints(h, mcscf%gradient_roots)
         call h%flag(allocated(mcscf%nac_pairs))
         if (allocated(mcscf%nac_pairs)) then
            call h%int_array(reshape(mcscf%nac_pairs, [size(mcscf%nac_pairs)]))
         end if

         call h%text("pt2")
         call h%flag(mcscf%use_pt2)
         if (mcscf%use_pt2) call h%text(trim(mcscf%pt2_type))

         call h%int(mcscf%max_macro_iter)
         call h%real(mcscf%orbital_convergence)
         call h%flag(mcscf%orbital_convergence_set)

         ! The guess itself is hashed for every SCF. That a deck named it is
         ! more here: 'auto' written out is another start than none.
         if (config%scf%guess_set) call h%text("named guess")
      end associate
   end subroutine add_mcscf

   function reference_is_fitted(config, cuest_built) result(fitted)
      !! Whether the SCF is density-fitted, asked for or not
      !!
      !! cuEST has no exact two-electron integrals, so it fits every reference
      !! it is given, whatever `keywords.scf.density_fitting` says.
      ! What reaches it is what `hf_run` and `dft_run` send. A backend named
      ! 'cuest' is refused MP2 and coupled cluster; 'auto' is not, and keeps on
      ! the CPU only what the last select asks about.
      type(method_config_t), intent(in) :: config
      logical, intent(in) :: cuest_built
         !! Whether `auto` can mean cuEST, which it does in a build that has it
      logical :: fitted

      type(error_t) :: error
      integer :: backend

      fitted = config%scf%density_fitting
      if (fitted) return
      call parse_backend_name(config%backend, backend, error)
      ! An unknown name is the reader's to refuse.
      if (error%has_error()) return
      select case (backend)
      case (BACKEND_CUEST)
         fitted = method_runs_on_cuest(int(config%method_type))
      case (BACKEND_AUTO)
         if (.not. cuest_built .or. trim(config%relativistic) /= "none" &
             .or. config%corr%local%enabled) return
         select case (config%method_type)
         case (METHOD_TYPE_HF, METHOD_TYPE_DFT, METHOD_TYPE_MP2, METHOD_TYPE_CCSD, &
               METHOD_TYPE_CCSD_T)
            fitted = .true.
         case default
            ! Explicit correlation and the multiconfigurational methods run on the CPU.
         end select
      case default
         ! The others fit when they are told to.
      end select
   end function reference_is_fitted

   subroutine add_optional_ints(h, values)
      !! An array that need not be there, told from one that is empty
      type(hasher_t), intent(inout) :: h
      integer, allocatable, intent(in) :: values(:)

      call h%flag(allocated(values))
      if (allocated(values)) call h%int_array(values)
   end subroutine add_optional_ints

   function runs_correlation(config) result(correlated)
      !! Whether `keywords.correlation` reaches this calculation's energy
      !!
      !! MP2, coupled cluster, and a double hybrid. A name `xc_spec_from_name`
      !! rejects is no double hybrid here; the backend reports it.
      type(method_config_t), intent(in) :: config
      logical :: correlated

      type(xc_spec_t) :: spec
      type(error_t) :: error

      select case (config%method_type)
      case (METHOD_TYPE_MP2, METHOD_TYPE_MP2_F12, METHOD_TYPE_CCSD, METHOD_TYPE_CCSD_T, &
            METHOD_TYPE_CCSD_F12, METHOD_TYPE_CCSD_T_F12)
         correlated = .true.
      case (METHOD_TYPE_DFT)
         call xc_spec_from_name(config%dft%functional, spec, error)
         correlated = .false.
         if (.not. error%has_error()) correlated = spec%is_double_hybrid()
      case default
         correlated = .false.
      end select
   end function runs_correlation

   subroutine add_correlation(h, config)
      !! The `keywords.correlation` settings that move a correlated energy
      type(hasher_t), intent(inout) :: h
      type(method_config_t), intent(in) :: config

      call h%text("correlation")
      call h%flag(config%corr%freeze_core)
      call h%int(config%corr%n_frozen_core)
      call h%flag(config%corr%use_df)
      call h%flag(config%corr%use_scs)
      if (config%corr%use_scs) then
         call h%real(config%corr%scs_ss)
         call h%real(config%corr%scs_os)
      end if
      if (len_trim(config%corr%aux_basis_set) > 0) then
         call h%text(trim(config%corr%aux_basis_set))
      end if
      ! The name of the accuracy is left out: it is where the thresholds came
      ! from, and two decks with the same thresholds have the same energy.
      if (config%corr%local%enabled) then
         call h%text("local")
         call h%text(trim(config%corr%local%localization))
         call h%real(config%corr%local%pno_threshold)
         call h%real(config%corr%local%domain_threshold)
         call h%real(config%corr%local%fitting_threshold)
         call h%real(config%corr%local%pair_threshold)
         call h%real(config%corr%local%pair_overlap_threshold)
         call h%real(config%corr%local%fock_threshold)
         call h%real(config%corr%local%integral_threshold)
         call h%real(config%corr%local%convergence)
         call h%int(config%corr%local%max_iter)
      end if
      select case (config%method_type)
      case (METHOD_TYPE_MP2_F12, METHOD_TYPE_CCSD_F12, METHOD_TYPE_CCSD_T_F12)
         call h%text("f12")
         call h%real(config%f12%geminal_exponent)
         call h%text(trim(config%f12%cabs_basis))
      case default
         ! Not a setting this method reads.
      end select
      select case (config%method_type)
      case (METHOD_TYPE_CCSD, METHOD_TYPE_CCSD_T, METHOD_TYPE_CCSD_F12, METHOD_TYPE_CCSD_T_F12)
         call h%flag(config%cc%include_triples)
         if (config%method_type == METHOD_TYPE_CCSD_F12 .or. &
             config%method_type == METHOD_TYPE_CCSD_T_F12) call h%text(trim(config%f12%cc_variant))
         call h%int(config%cc%max_iter)
         call h%real(config%cc%amplitude_convergence)
      case default
         ! Not a setting this method reads.
      end select
   end subroutine add_correlation

   ! ==========================================================================
   !  The hasher
   ! ==========================================================================

   subroutine hash_byte(this, value)
      !! Fold one byte in
      class(hasher_t), intent(inout) :: this
      integer(int64), intent(in) :: value

      this%state = ieor(this%state, iand(value, 255_int64))
      this%state = this%state*FNV_PRIME
   end subroutine hash_byte

   subroutine hash_int(this, value)
      class(hasher_t), intent(inout) :: this
      integer, intent(in) :: value

      integer :: i
      integer(int64) :: wide

      wide = int(value, int64)
      do i = 0, 7
         call this%byte(ishft(wide, -8*i))
      end do
   end subroutine hash_int

   subroutine hash_int_array(this, values)
      class(hasher_t), intent(inout) :: this
      integer, intent(in) :: values(:)

      integer :: i

      call this%int(size(values))
      do i = 1, size(values)
         call this%int(values(i))
      end do
   end subroutine hash_int_array

   subroutine hash_real(this, value)
      !! Fold a double in by its bits, not its digits
      class(hasher_t), intent(inout) :: this
      real(dp), intent(in) :: value

      integer :: i
      integer(int64) :: bits
      real(dp) :: normalised

      ! -0.0 and 0.0 are equal everywhere else in this program, so they must
      ! not produce different fingerprints; the assignment below collapses the
      ! two onto +0.0 before the bits are taken.
      normalised = value
      if (normalised == 0.0_dp) normalised = 0.0_dp
      bits = transfer(normalised, bits)
      do i = 0, 7
         call this%byte(ishft(bits, -8*i))
      end do
   end subroutine hash_real

   subroutine hash_real_array(this, values)
      class(hasher_t), intent(inout) :: this
      real(dp), intent(in) :: values(:)

      integer :: i

      call this%int(size(values))
      do i = 1, size(values)
         call this%real(values(i))
      end do
   end subroutine hash_real_array

   subroutine hash_text(this, value)
      class(hasher_t), intent(inout) :: this
      character(len=*), intent(in) :: value

      integer :: i

      call this%int(len(value))
      do i = 1, len(value)
         call this%byte(int(iachar(value(i:i)), int64))
      end do
   end subroutine hash_text

   subroutine hash_flag(this, value)
      class(hasher_t), intent(inout) :: this
      logical, intent(in) :: value

      call this%int(merge(1, 0, value))
   end subroutine hash_flag

   function hash_hex(this) result(hex)
      !! The accumulated hash, as 16 lowercase hex digits
      class(hasher_t), intent(in) :: this
      character(len=FINGERPRINT_LEN) :: hex

      character(len=*), parameter :: DIGITS = "0123456789abcdef"
      integer :: i, nibble

      do i = 1, FINGERPRINT_LEN
         nibble = int(iand(ishft(this%state, -4*(FINGERPRINT_LEN - i)), 15_int64))
         hex(i:i) = DIGITS(nibble + 1:nibble + 1)
      end do
   end function hash_hex

end module mqc_fingerprint
