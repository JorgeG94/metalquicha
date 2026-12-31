!! One fragment into the CPU SCF and back out
module mqc_czt_bridge
   !! Turns a `physical_fragment_t` into a cenzontle molecule, runs RHF over it,
   !! and fills in the result the rest of the program reads.
   !!
   !! The mirror of `mqc_cuest_bridge`, and the same shape: one entry point
   !! taking the settings the method already assembled.
   !!
   !! Caps are ordinary atoms here. A capped fragment arrives with its cap
   !! hydrogens already in `element_numbers` and `coordinates`; the
   !! redistribution of forces back onto the heavy atoms happens elsewhere.
   !!
   !! Interfaces only: the code is in `mqc_czt_bridge_implementation`.
   ! Everything outside the backend that calls it reads this module and all it
   ! uses, so a backend module belongs in the submodule's list unless an
   ! interface below names one of its types.
   use pic_types, only: dp
   use pic_mpi_lib, only: comm_t
   use mqc_physical_fragment, only: physical_fragment_t
   use mqc_result_types, only: calculation_result_t
   use mqc_error, only: error_t
   use mqc_elements, only: core_orbital_count
   use mqc_program_limits, only: N_EFP_TERMS, N_SAPT_TERMS, N_SAPT2_TERMS, N_EFMO_TERMS
   use mqc_cuest_iface, only: cuest_scf_settings_t
   use mqc_scf_types, only: scf_numerics_t
   use mqc_rigid_gradient, only: rigid_gradient_t
   use mqc_czt_integrals, only: czt_molecule_t
   implicit none
   private

   public :: run_czt_hf
   public :: core_orbital_count   !! the terco backend counts its frozen core the same way, and EFMO its fragments'
   public :: run_czt_mcscf
   public :: run_czt_fmo
   public :: run_czt_efmo
   public :: run_czt_makefp
   public :: run_czt_neo
   public :: run_czt_charges
   public :: run_czt_mayer_bond_orders
   public :: run_czt_bonding_analysis   !! the terco backend analyses its own orbitals with it
   public :: run_czt_atomic_charges     !! and partitions its own density with it
   public :: print_polarizability_report   !! and reports its polarizability with it
   public :: run_czt_efp
   public :: run_czt_sapt0
   public :: run_czt_sapt2
   public :: czt_backend_available
   public :: xc_backend_available
   public :: f12_backend_available
   public :: ecp_backend_available
   public :: czt_set_eri_path

   interface
      module subroutine run_czt_hf(settings, fragment, result, want_gradient, want_hessian)
         !! Closed-shell HF for one fragment, on the CPU
         implicit none
         type(cuest_scf_settings_t), intent(in) :: settings
         type(physical_fragment_t), intent(in) :: fragment
         type(calculation_result_t), intent(inout) :: result
         logical, intent(in), optional :: want_gradient
         logical, intent(in), optional :: want_hessian
            !! Ask for the analytic Hessian. **Not a promise that one comes back.**
            !! A request this routine cannot honour leaves `result%has_hessian`
            !! false and sets no error; the caller is expected to fall back to
            !! finite differences.
      end subroutine run_czt_hf

      module subroutine run_czt_mcscf(settings, fragment, result, want_gradient)
         !! CASSCF, or CASCI on the reference orbitals, for one fragment
         implicit none
         type(cuest_scf_settings_t), intent(in) :: settings
         type(physical_fragment_t), intent(in) :: fragment
         type(calculation_result_t), intent(inout) :: result
         logical, intent(in), optional :: want_gradient
            !! The nuclear gradient of the optimised wave function. Only a CASSCF
            !! has one here: a CASCI leaves its orbitals where the SCF put them, so
            !! it is not stationary with respect to them and the terms this omits
            !! are not zero.
      end subroutine run_czt_mcscf

      module subroutine run_czt_fmo(atomic_numbers, element_symbols, coordinates, owner, &
                                    settings, esp, expansion, far_field, resppc, &
                                    level, max_outer, outer_tol, scf_max_iter, &
                                    scf_energy_tol, scf_density_tol, scf_drive, &
                                    bond_breaking, &
                                    cap_scale, energy, error, fragment_charges, monomer_sum, pair_sum, &
                                    response_sum, level_sum, pair_fragments, pair_distance, &
                                    pair_energy, pair_response, pair_connected, comm, &
                                    detached, afo_localization, pair_separated, resdim, &
                                    pieda, pieda_hl, pair_pieda, pair_ees, pair_eex, pair_ect_mix, &
                                    pair_doubly_cut_neighbor, pieda_dispersion, pair_edi, &
                                    edi_in_energy, dispersion, reference_fragment, monomer_energy)
         !! Run FMO2 (or EE-MBE) over a partitioned system
         implicit none
         integer, intent(in) :: atomic_numbers(:)
         character(len=*), intent(in) :: element_symbols(:)
         real(dp), intent(in) :: coordinates(:, :)
         integer, intent(in) :: owner(:)
         type(cuest_scf_settings_t), intent(in) :: settings
            !! What every fragment and n-mer is solved for -- the method, basis
            !! and correlation settings an unfragmented run of this deck would
            !! build. `method_backend_settings` builds it.
         character(len=*), intent(in) :: esp, expansion, far_field
         real(dp), intent(in) :: resppc
         integer, intent(in) :: level
         integer, intent(in) :: max_outer
         real(dp), intent(in) :: outer_tol
         integer, intent(in) :: scf_max_iter
         real(dp), intent(in) :: scf_energy_tol, scf_density_tol
         type(scf_numerics_t), intent(in) :: scf_drive
            !! How each fragment SCF is driven. A `scf_numerics_t` rather than more
            !! scalars: it lives in `mqc_config_types`, not in this backend, so the
            !! layer above can name it without being able to compile the backend.
         character(len=*), intent(in) :: bond_breaking
         real(dp), intent(in) :: cap_scale
         real(dp), intent(out) :: energy
         type(error_t), intent(inout) :: error
         integer, intent(in), optional :: fragment_charges(:)
            !! Each fragment's net charge, indexed as `owner` numbers them. Absent
            !! means every fragment is neutral.
         real(dp), intent(out), optional :: monomer_sum
            !! `sum_I E'_I`, or the embedded monomer energies under EE-MBE
         real(dp), intent(out), optional :: pair_sum
            !! Every term of two or more fragments. Named for the level-two case;
            !! above it this holds the larger terms too.
         real(dp), intent(out), optional :: response_sum
            !! `sum Tr(dD u)` over the n-mers, already inside `pair_sum`
         real(dp), intent(out), optional, allocatable :: level_sum(:)
            !! (level): the sum of the terms with that many members. Slot one is
            !! `monomer_sum`; the rest add up to `pair_sum`.
         integer, intent(out), optional, allocatable :: pair_fragments(:, :)
            !! (2, n_pairs), the two fragments of each two-member term, numbered
            !! from one, lower first
         real(dp), intent(out), optional, allocatable :: pair_distance(:)
            !! (n_pairs), closest interatomic approach in **Angstrom**, real atoms
            !! only
         real(dp), intent(out), optional, allocatable :: pair_energy(:)
            !! (n_pairs), each pair's term of the expansion in Hartree. The pair
            !! interaction energy under the FMO expansion, a correction under
            !! EE-MBE, and neither where `pair_connected` is true.
         real(dp), intent(out), optional, allocatable :: pair_response(:)
            !! (n_pairs), `Tr(dD_IJ u_IJ)`, already inside `pair_energy`
         logical, intent(out), optional, allocatable :: pair_connected(:)
            !! (n_pairs), true where a detached bond joins the two fragments
         type(comm_t), intent(in), optional :: comm
         integer, intent(in), optional :: detached(:)
            !! 1-based detached ends of cut bonds; see `fmo_options_t%detached`
            !! Present means distribute the fragment work over this communicator.
            !! Absent means one rank does all of it.
         character(len=*), intent(in), optional :: afo_localization
            !! "er" or "boys"; see `fmo_options_t%afo_localization`. Absent keeps
            !! that default.
         logical, intent(out), optional, allocatable :: pair_separated(:)
            !! (n_pairs), true where the pair lies beyond `resdim` and its energy
            !! is electrostatics rather than an SCF
         real(dp), intent(in), optional :: resdim
            !! See `fmo_options_t%resdim`. Absent keeps its default, every pair
            !! solved.
         logical, intent(in), optional :: pieda
            !! See `fmo_options_t%pieda`. Absent keeps its default, off.
         character(len=*), intent(in), optional :: pieda_hl
            !! See `fmo_options_t%pieda_hl`. Absent keeps its default, "gamess".
         logical, intent(out), optional, allocatable :: pair_pieda(:)
            !! (n_pairs), whether `pair_ees`/`pair_eex`/`pair_ect_mix` are
            !! meaningful for that pair
         real(dp), intent(out), optional, allocatable :: pair_ees(:)
            !! (n_pairs), electrostatics; meaningless where `pair_pieda` is false
         real(dp), intent(out), optional, allocatable :: pair_eex(:)
            !! (n_pairs), exact exchange of the pair's union state
         real(dp), intent(out), optional, allocatable :: pair_ect_mix(:)
            !! (n_pairs), the residual: charge transfer, mixing and the response
         logical, intent(out), optional, allocatable :: pair_doubly_cut_neighbor(:)
            !! (n_pairs), true where `i` and `j` sit either side of a third
            !! fragment cut at two bonded atoms, so this pair's own term omits a
            !! three-body correction FMO2 does not supply -- see
            !! `warn_adjacent_cuts`
         character(len=*), intent(in), optional :: pieda_dispersion
            !! See `fmo_options_t%pieda_dispersion`. Absent keeps its default,
            !! "none".
         real(dp), intent(out), optional, allocatable :: pair_edi(:)
            !! (n_pairs), `Edi`: the correlation interaction under an MP2-family
            !! method, else the empirical dispersion interaction. Allocated only
            !! when one of them ran; meaningless where `pair_pieda` is false
         logical, intent(out), optional :: edi_in_energy
            !! Whether `pair_edi` is inside `pair_energy`; see
            !! `fmo_result_t%edi_in_energy`
         character(len=*), intent(in), optional :: dispersion
            !! See `fmo_options_t%dispersion`: `keywords.dft.dispersion` added per
            !! fragment and n-mer. Absent keeps its default, "none".
         integer, intent(in), optional :: reference_fragment
            !! See `fmo_options_t%reference_fragment`: numbered from one, and
            !! only the pairs holding it are solved. `energy` is then zero and
            !! `pair_sum` is that fragment's interaction energy. Absent or zero
            !! solves every pair.
         real(dp), intent(out), optional, allocatable :: monomer_energy(:)
            !! (n_fragments), each monomer's term `E'_I` in Hartree, numbered as
            !! `owner` numbers them; the embedded total under EE-MBE
      end subroutine run_czt_fmo

      module subroutine run_czt_efmo(atomic_numbers, element_symbols, coordinates, owner, &
                                     fragment_charges, settings, rcut, level, charge_transfer, &
                                     induction_damping, &
                                     scf_drive, scf_max_iter, scf_energy_tol, scf_density_tol, &
                                     scf_grad_tol, guess, energy, terms, n_qm_pairs, n_efp_pairs, &
                                     n_qm_groups, error, verbose, aux_basis, vdwscl, &
                                     quadrupole_blocks, &
                                     dynamic_tol, dynamic_maxiter, response, &
                                     allow_crap_response, response_batch, &
                                     pair_fragments, pair_distance, pair_qm, pair_energy, &
                                     pair_terms, comm, bond_breaking, &
                                     detached)
         !! One effective fragment molecular orbital energy, with its breakdown
         implicit none
         integer, intent(in) :: atomic_numbers(:)
         character(len=*), intent(in) :: element_symbols(:)
         real(dp), intent(in) :: coordinates(:, :)     !! (3, natm), Bohr
         integer, intent(in) :: owner(:)
         integer, intent(in) :: fragment_charges(:)
         type(cuest_scf_settings_t), intent(in) :: settings
            !! What every monomer and near group is solved for -- the method,
            !! basis and correlation settings an unfragmented run of this deck
            !! would build. `method_backend_settings` builds it.
         real(dp), intent(in) :: rcut
            !! `R_cut` of eq 2, unitless. See `efmo_config_t`.
         integer, intent(in) :: level
            !! `keywords.fragmentation.level`: how far the many-body expansion of
            !! the near groups runs. Two is EFMO as published.
         logical, intent(in) :: charge_transfer
         real(dp), intent(in) :: induction_damping
            !! `a` of the Tang-Toennies-like factor that damps every induction
            !! field, pair and total alike. Zero is undamped.
         type(scf_numerics_t), intent(in) :: scf_drive
            !! How every SCF here is driven -- monomer and dimer alike. A
            !! `scf_numerics_t` rather than more scalars: it lives in
            !! `mqc_config_types`, so the layer above can name it without being
            !! able to compile this backend.
         integer, intent(in) :: scf_max_iter
         real(dp), intent(in) :: scf_energy_tol, scf_density_tol, scf_grad_tol
         character(len=*), intent(in) :: guess
         real(dp), intent(out) :: energy
         real(dp), intent(out) :: terms(N_EFMO_TERMS)
         integer, intent(out) :: n_qm_pairs, n_efp_pairs
         integer, intent(out) :: n_qm_groups
            !! Near groups of two or more fragments -- the SCFs the near half
            !! cost. Equal to `n_qm_pairs` at level two.
         type(error_t), intent(inout) :: error
         logical, intent(in), optional :: verbose
         character(len=*), intent(in), optional :: aux_basis
            !! Fit the MAKEFP response Hessian against this basis instead of
            !! building it exactly. Absent, the build is exact.
         real(dp), intent(in), optional :: vdwscl
            !! This and the ones below are the `keywords.efp` group, forwarded to
            !! every fragment's MAKEFP and not read here.
         logical, intent(in), optional :: quadrupole_blocks
         real(dp), intent(in), optional :: dynamic_tol
         integer, intent(in), optional :: dynamic_maxiter
         integer, intent(in), optional :: response
         logical, intent(in), optional :: allow_crap_response
         integer, intent(in), optional :: response_batch
         integer, intent(out), optional, allocatable :: pair_fragments(:, :)
            !! (2, n_pairs), the two fragments of each pair, **numbered from one**
            !! as the printed table and the MBE output number them. Quantum pairs
            !! first, in the order `efmo_split_pairs` built its lists.
         real(dp), intent(out), optional, allocatable :: pair_distance(:)
            !! `R_IJ`, the vdW-scaled closest approach of eq 2. Unitless.
         logical, intent(out), optional, allocatable :: pair_qm(:)
            !! True where a dimer SCF ran, false where the four effective-fragment
            !! terms were used instead.
         real(dp), intent(out), optional, allocatable :: pair_energy(:)
            !! What this pair contributed to the total, in Hartree, by the same
            !! two expressions the printed table uses: for a quantum pair
            !! `E_IJ^0 - E_I^0 - E_J^0 - E_IJ^pol`, and for a far pair the sum of
            !! its four terms. Assembled here rather than by the caller because
            !! the monomer energies the first expression needs do not leave this
            !! routine.
         real(dp), intent(out), optional, allocatable :: pair_terms(:, :)
            !! (4, n_pairs): electrostatics, dispersion, exchange repulsion and
            !! charge transfer, in that order. **Meaningful only where `pair_qm`
            !! is false**; a quantum pair has no such split and its column is
            !! zero rather than a number that could be mistaken for one.
         type(comm_t), intent(in), optional :: comm
         character(len=*), intent(in), optional :: bond_breaking
            !! `keywords.fragmentation.bond_breaking`: `"afo"` detaches each cut
            !! covalent bond with a frozen orbital, `"none"` (absent) refuses a cut.
            !! Present means spread the monomers and the quantum dimers over this
            !! communicator. Every rank gets the same total back.
         integer, intent(in), optional :: detached(:)
            !! 1-based detached ends of cut bonds
      end subroutine run_czt_efmo

      module subroutine run_czt_makefp(atomic_numbers, element_symbols, coordinates, &
                                       basis_name, name, path, error, charge, verbose, &
                                       aux_basis, guess, energy_tol, density_tol, grad_tol, &
                                       scf_in, max_iter_in, &
                                       vdwscl, dynamic_tol, dynamic_maxiter, response, &
                                       allow_crap_response, response_batch, quadrupole_blocks)
         !! Build an effective fragment potential and write it
         implicit none
         integer, intent(in) :: atomic_numbers(:)
         character(len=*), intent(in) :: element_symbols(:)
         real(dp), intent(in) :: coordinates(:, :)     !! (3, natm), Bohr
         character(len=*), intent(in) :: basis_name
         character(len=*), intent(in) :: name          !! Fragment name for `$FRAGNAME`
         character(len=*), intent(in) :: path
         type(error_t), intent(inout) :: error
         integer, intent(in), optional :: charge   !! Net charge; a fragment may be an ion
         logical, intent(in), optional :: verbose
         character(len=*), intent(in), optional :: aux_basis
            !! Fit the response Hessian against this basis instead of building it
            !! exactly. Absent, the build is exact.
         character(len=*), intent(in), optional :: guess
            !! Initial-guess name from the deck, forwarded to the SCF. Absent leaves
            !! `make_efp_potential` on its "auto" (SAD) default.
         real(dp), intent(in), optional :: energy_tol, density_tol
            !! SCF thresholds, present only when the deck named them. Absent leaves
            !! `make_efp_potential` on the tighter pair a fragment potential needs.
         type(scf_numerics_t), intent(in), optional :: scf_in
            !! The deck's `keywords.scf`: the level shift, accelerator, DIIS
            !! subspace, linear-dependence threshold and incremental Fock building.
         integer, intent(in), optional :: max_iter_in
            !! `keywords.scf.maxiter`, present only when the deck named it.
         real(dp), intent(in), optional :: grad_tol
            !! `keywords.scf.gradient_tolerance`, present only when the deck named
            !! it.
         real(dp), intent(in), optional :: vdwscl
            !! The screening grid's van der Waals scale. This and the ones below
            !! are the `keywords.efp` group: forwarded, not read here.
         logical, intent(in), optional :: quadrupole_blocks
         real(dp), intent(in), optional :: dynamic_tol
            !! Tolerance of the dynamic response solve.
         integer, intent(in), optional :: dynamic_maxiter
            !! Iteration cap on that solve.
         integer, intent(in), optional :: response
            !! Which route that solve takes.
         logical, intent(in), optional :: allow_crap_response
            !! Accept an unconverged response instead of refusing. The potential
            !! is wrong; see `efp_config_t`.
         integer, intent(in), optional :: response_batch
            !! Densities per integral pass. Tuning only; the answer is unchanged.
      end subroutine run_czt_makefp

      module subroutine run_czt_neo(atomic_numbers, element_symbols, coordinates, basis_name, &
                                    nuclear_basis, quantum, charge, energy, error, verbose, &
                                    energy_tol, density_tol, max_iter, functional, grid_level, epc, &
                                    scf_in)
         !! A nuclear-electronic orbital energy for the whole system, HF or DFT
         implicit none
         integer, intent(in) :: atomic_numbers(:)
         character(len=*), intent(in) :: element_symbols(:)
         real(dp), intent(in) :: coordinates(:, :)     !! (3, natm), Bohr
         character(len=*), intent(in) :: basis_name
         character(len=*), intent(in) :: nuclear_basis
         logical, intent(in) :: quantum(:)             !! Which atoms get orbitals
         integer, intent(in) :: charge
         real(dp), intent(out) :: energy
         type(error_t), intent(inout) :: error
         logical, intent(in), optional :: verbose
         real(dp), intent(in), optional :: energy_tol, density_tol
         integer, intent(in), optional :: max_iter
         character(len=*), intent(in), optional :: functional  !! Empty or absent is HF
         integer, intent(in), optional :: grid_level
         character(len=*), intent(in), optional :: epc         !! "17-1", "17-2", or none
         type(scf_numerics_t), intent(in), optional :: scf_in  !! How the electronic SCFs run
      end subroutine run_czt_neo

      module subroutine run_czt_charges(atomic_numbers, element_symbols, coordinates, &
                                        basis_name, scheme, total_charge, charges, error)
         !! Atomic charges from an RHF density, by Mulliken, CHELPG, Hirshfeld or MBIS
         implicit none
         integer, intent(in) :: atomic_numbers(:)
         character(len=*), intent(in) :: element_symbols(:)
         real(dp), intent(in) :: coordinates(:, :)     !! (3, n), Bohr
         character(len=*), intent(in) :: basis_name
         character(len=*), intent(in) :: scheme        !! "mulliken", "chelpg", "hirshfeld" or "mbis"
         integer, intent(in) :: total_charge
         real(dp), allocatable, intent(out) :: charges(:)
         type(error_t), intent(inout) :: error
      end subroutine run_czt_charges

      module subroutine run_czt_mayer_bond_orders(atomic_numbers, element_symbols, coordinates, &
                                                  basis_name, total_charge, orders, valences, &
                                                  error)
         !! Mayer bond orders from an RHF density
         implicit none
         integer, intent(in) :: atomic_numbers(:)
         character(len=*), intent(in) :: element_symbols(:)
         real(dp), intent(in) :: coordinates(:, :)     !! (3, n), Bohr
         character(len=*), intent(in) :: basis_name
         integer, intent(in) :: total_charge
         real(dp), allocatable, intent(out) :: orders(:, :)
         real(dp), allocatable, intent(out) :: valences(:)
         type(error_t), intent(inout) :: error
      end subroutine run_czt_mayer_bond_orders

      module subroutine run_czt_bonding_analysis(settings, mol, fragment, symbols, orbitals, nelec, &
                                                 result, spin_density, open_shell_orbitals)
         !! The quasi-atomic bonding analysis of one converged determinant
         implicit none
         type(cuest_scf_settings_t), intent(in) :: settings
         type(czt_molecule_t), intent(in) :: mol
         type(physical_fragment_t), intent(in) :: fragment
         character(len=*), intent(in) :: symbols(:)
         real(dp), intent(in) :: orbitals(:, :)
         integer, intent(in) :: nelec
         type(calculation_result_t), intent(inout) :: result
         real(dp), intent(in), optional :: spin_density
            !! The largest element of the alpha density less the beta one, from a
            !! reference that has both. Under `model.unrestricted` this decides
            !! whether the solution is the closed shell the analysis reads
            !! `orbitals` as; absent, it is taken not to be.
         logical, intent(in), optional :: open_shell_orbitals
            !! `orbitals` are a restricted open shell's, the doubly occupied ones
            !! first and the `multiplicity - 1` singly occupied ones after them.
            !! Absent, an open shell is refused.
      end subroutine run_czt_bonding_analysis

      module subroutine run_czt_atomic_charges(settings, mol, charge, total_density, result, spin_density)
         !! `properties.charges` for one converged density
         implicit none
         type(cuest_scf_settings_t), intent(in) :: settings
         type(czt_molecule_t), intent(in) :: mol
         integer, intent(in) :: charge                  !! The fragment's total charge
         real(dp), intent(in) :: total_density(:, :)    !! Both spins, (n_ao, n_ao)
         type(calculation_result_t), intent(inout) :: result
         real(dp), intent(in), optional :: spin_density(:, :)   !! Alpha minus beta
      end subroutine run_czt_atomic_charges

      module subroutine print_polarizability_report(alpha)
         !! The static polarizability tensor and its isotropic value, to the log
         implicit none
         real(dp), intent(in) :: alpha(3, 3)
            !! Bohr^3, rows the dipole component and columns the field's
      end subroutine print_polarizability_report

      module subroutine run_czt_efp(potentials, fragment_sizes, fragment_atoms, &
                                    coordinates, terms, error, gradient, atom_gradient)
         !! The EFP2 interaction energy of a set of fragments the deck has placed
         implicit none
         character(len=*), intent(in) :: potentials(:)    !! One path per fragment
         integer, intent(in) :: fragment_sizes(:)
         integer, intent(in) :: fragment_atoms(:, :)      !! (max_size, n_frag), 0-based
         real(dp), intent(in) :: coordinates(:, :)        !! (3, n_atoms), Bohr
         real(dp), intent(out) :: terms(N_EFP_TERMS)
            !! electrostatics, polarization, exchange repulsion, dispersion,
            !! charge transfer, total
         type(error_t), intent(inout) :: error
         type(rigid_gradient_t), intent(out), optional :: gradient
            !! What each fragment feels, turned about its own centre of mass
         real(dp), allocatable, intent(out), optional :: atom_gradient(:, :)
            !! (3, n_atoms) the same spread over the deck's atoms; see
            !! `spread_over_atoms` for what that array is and is not
      end subroutine run_czt_efp

      module subroutine run_czt_sapt0(z_a, sym_a, xyz_a, z_b, sym_b, xyz_b, basis_name, &
                                      charge_a, charge_b, terms, error)
         !! SAPT0 between two monomers, as named physical terms
         implicit none
         integer, intent(in) :: z_a(:), z_b(:)
         character(len=*), intent(in) :: sym_a(:), sym_b(:)
         real(dp), intent(in) :: xyz_a(:, :), xyz_b(:, :)   !! (3, n), Bohr
         character(len=*), intent(in) :: basis_name
         integer, intent(in) :: charge_a, charge_b
            !! The monomers' own charges. Required rather than optional: a caller
            !! that forgets them gets a neutral monomer and a wrong number.
         real(dp), intent(out) :: terms(N_SAPT_TERMS)
            !! Ordered by `SAPT_TERM_NAMES`
         type(error_t), intent(inout) :: error
      end subroutine run_czt_sapt0

      module subroutine run_czt_sapt2(z_a, sym_a, xyz_a, z_b, sym_b, xyz_b, basis_name, &
                                      charge_a, charge_b, terms, error)
         !! SAPT2 between two monomers: every SAPT0 term in the same slots, plus
         !! the four intramonomer-correlation corrections, the scaled
         !! exchange-induction, and its own total
         implicit none
         integer, intent(in) :: z_a(:), z_b(:)
         character(len=*), intent(in) :: sym_a(:), sym_b(:)
         real(dp), intent(in) :: xyz_a(:, :), xyz_b(:, :)   !! (3, n), Bohr
         character(len=*), intent(in) :: basis_name
         integer, intent(in) :: charge_a, charge_b   !! The monomers' own charges
         real(dp), intent(out) :: terms(N_SAPT2_TERMS)
            !! Ordered by `SAPT2_TERM_NAMES`
         type(error_t), intent(inout) :: error
      end subroutine run_czt_sapt2

      pure module function czt_backend_available() result(available)
         !! Whether this build can run an SCF on the CPU
         implicit none
         logical :: available
      end function czt_backend_available

      pure module function xc_backend_available() result(available)
         !! Whether this build can evaluate a functional at all
         ! Not `xc_available`, which `mqc_czt_xc` has: nvfortran takes the two for one
         ! in the submodule and refuses its definition (S-1056).
         implicit none
         logical :: available
      end function xc_backend_available

      module function f12_backend_available() result(available)
         !! Whether libfint was built with the Slater-geminal integrals
         implicit none
         logical :: available
      end function f12_backend_available

      pure module function ecp_backend_available() result(available)
         !! Whether this build can evaluate an effective core potential
         implicit none
         logical :: available
      end function ecp_backend_available

      module subroutine czt_set_eri_path(name, error)
         !! Choose the four-centre integral path for the run; see `set_eri_path`
         implicit none
         character(len=*), intent(in) :: name
         type(error_t), intent(inout) :: error
      end subroutine czt_set_eri_path
   end interface

end module mqc_czt_bridge
